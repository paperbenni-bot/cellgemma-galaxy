#!/usr/bin/env python3
"""Build a CellGemma control profile from a single AnnData cell.

The output JSON is the hand-off between the ``cellgemma_prepare`` and
``cellgemma_predict`` Galaxy tools.  Expression is reindexed to the decoder's
gene order (from ``mean_delta_global.json``), which is also the order used by
``run_inference.py`` for Stage 2.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import sys
import time
from pathlib import Path
from typing import TYPE_CHECKING, NoReturn

import numpy as np
import scipy.sparse as sp
from numpy.typing import NDArray

if TYPE_CHECKING:
    from anndata import AnnData

SCHEMA_VERSION = "cellgemma-control-profile/1"
DEFAULT_MODEL_DIR = "/home/bioarmbox/models/cellgemma/weights"


def fail(message: str) -> NoReturn:
    raise SystemExit(f"cellgemma_prepare: {message}")


def clean_gene(value: object) -> str:
    """Normalise one gene symbol; empty/NaN values become an empty string."""
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "null"}:
        return ""
    return text.upper()


def load_decoder_genes(model_dir: Path, dataset: str) -> list[str]:
    path = model_dir / "decoders" / dataset / "mean_delta_global.json"
    if not path.is_file():
        available = (
            sorted(p.name for p in (model_dir / "decoders").iterdir() if p.is_dir())
            if (model_dir / "decoders").is_dir()
            else []
        )
        fail(
            f"no ExpressionDecoder for dataset {dataset!r} under {path.parent}; "
            f"available: {', '.join(available) or 'none'}"
        )
    with path.open(encoding="utf-8") as handle:
        mean_deltas = json.load(handle)
    genes = [clean_gene(gene) for gene in mean_deltas]
    if not genes or any(not gene for gene in genes):
        fail(f"decoder gene list in {path} contains empty symbols")
    if len(set(genes)) != len(genes):
        fail(
            f"decoder gene list in {path} contains duplicate symbols after uppercasing"
        )
    return genes


def read_adata(path: Path) -> AnnData:
    try:
        import anndata as ad
    except ImportError:
        fail(
            "the 'anndata' package is missing from the Python environment. "
            "Install it in the CellGemma venv, e.g. 'uv pip install "
            "--python /home/bioarmbox/models/cellgemma/.venv/bin/python "
            "anndata h5py'"
        )
    try:
        return ad.read_h5ad(path)
    except Exception as exc:
        fail(f"could not read AnnData file {path}: {exc}")


def expression_row(adata: AnnData, cell_idx: int) -> NDArray[np.float64]:
    if adata.X is None:
        fail("AnnData object has no .X matrix (only layers/raw are not supported)")
    if adata.n_obs == 0 or adata.n_vars == 0:
        fail(f"AnnData matrix is empty (shape {adata.shape})")
    if cell_idx < 0 or cell_idx >= adata.n_obs:
        fail(
            f"cell_idx {cell_idx} is out of range for {adata.n_obs} cells "
            f"(valid: 0..{adata.n_obs - 1})"
        )
    try:
        row = adata.X[cell_idx]
    except Exception as exc:
        fail(f"could not read row {cell_idx} from AnnData .X: {exc}")
    if sp.issparse(row):
        row = sp.csr_matrix(row).toarray()
    values = np.asarray(row, dtype=np.float64).ravel()
    if values.size != adata.n_vars:
        fail(
            f"row {cell_idx} has {values.size} values but AnnData has "
            f"{adata.n_vars} variables; .X must be cells x genes"
        )
    if not np.all(np.isfinite(values)):
        fail(f"row {cell_idx} contains non-finite expression values")
    return values


def gene_symbols(adata: AnnData, gene_column: str) -> tuple[list[str], int]:
    """Return upper-case gene symbols from var_names or a var column."""
    import pandas as pd  # anndata already depends on pandas

    if gene_column in {"index", "var_names", "var_names/index"}:
        raw = list(adata.var_names)
        source = "var_names"
    else:
        if gene_column not in adata.var.columns:
            columns = ", ".join(map(str, adata.var.columns)) or "none"
            fail(
                f"gene column {gene_column!r} is not in AnnData.var "
                f"(columns: {columns}); use 'index' for var_names"
            )
        raw = adata.var[gene_column].tolist()
        source = f"var[{gene_column!r}]"

    genes: list[str] = []
    n_null = 0
    for value in raw:
        if value is None or (not isinstance(value, (list, tuple)) and pd.isna(value)):
            n_null += 1
            genes.append("")
        else:
            genes.append(clean_gene(value))
    if not genes:
        fail("AnnData has no gene symbols")
    if n_null:
        print(
            f"WARNING: {n_null} gene symbols in {source} are null/NaN; "
            "they will be ignored",
            file=sys.stderr,
        )
    return genes, n_null


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create a CellGemma control_profile.json from one AnnData cell."
    )
    parser.add_argument("--input", required=True, type=Path, help="input .h5ad file")
    parser.add_argument(
        "--dataset",
        required=True,
        choices=["tahoe", "k562"],
        help="CellGemma ExpressionDecoder / dataset",
    )
    parser.add_argument(
        "--cell-idx",
        required=True,
        type=int,
        help="0-based row index into AnnData.obs / .X",
    )
    parser.add_argument(
        "--gene-column",
        default="index",
        help="AnnData.var column with gene symbols, or 'index' for var_names "
        "(default: index)",
    )
    parser.add_argument(
        "--output", required=True, type=Path, help="output control_profile.json"
    )
    parser.add_argument(
        "--model-dir",
        type=Path,
        default=Path(DEFAULT_MODEL_DIR),
        help="CellGemma weights directory containing decoders/ "
        f"(default: {DEFAULT_MODEL_DIR})",
    )
    parser.add_argument(
        "--min-match-fraction",
        type=float,
        default=0.8,
        help="minimum fraction of decoder genes that must be present in the "
        "AnnData gene list (default: 0.8; use 0 to allow anything)",
    )
    args = parser.parse_args()

    if not args.input.is_file():
        fail(f"input file does not exist: {args.input}")
    if args.cell_idx < 0:
        fail("--cell-idx must be 0 or greater (it is 0-based)")
    if not 0.0 <= args.min_match_fraction <= 1.0:
        fail("--min-match-fraction must be between 0 and 1")

    decoder_genes = load_decoder_genes(args.model_dir, args.dataset)
    decoder_set = set(decoder_genes)
    adata = read_adata(args.input)
    values = expression_row(adata, args.cell_idx)
    input_genes, n_null = gene_symbols(adata, args.gene_column)

    if len(input_genes) != len(values):
        fail(
            f"number of gene symbols ({len(input_genes)}) does not match "
            f"expression length ({len(values)})"
        )

    # Aggregate duplicate symbols by summing their expression.  This is a
    # pragmatic choice; the generated profiles report all duplicates.
    aggregated: dict[str, float] = {}
    duplicates: set[str] = set()
    for gene, value in zip(input_genes, values, strict=True):
        if not gene:
            continue
        if gene in aggregated:
            duplicates.add(gene)
            aggregated[gene] += float(value)
        else:
            aggregated[gene] = float(value)

    expression: NDArray[np.float64] = np.zeros(len(decoder_genes), dtype=np.float64)
    for index, gene in enumerate(decoder_genes):
        expression[index] = aggregated.get(gene, 0.0)

    missing = [gene for gene in decoder_genes if gene not in aggregated]
    extra = sorted(gene for gene in aggregated if gene not in decoder_set)
    matched = len(decoder_genes) - len(missing)
    match_fraction = matched / len(decoder_genes) if decoder_genes else 0.0
    if match_fraction < args.min_match_fraction:
        fail(
            f"only {matched}/{len(decoder_genes)} decoder genes "
            f"({match_fraction:.1%}) were found in the AnnData gene symbols; "
            f"minimum is {args.min_match_fraction:.0%}. First missing: "
            f"{', '.join(missing[:10])}. Check --gene-column "
            f"(currently {args.gene_column!r})."
        )

    n_negative = int(np.count_nonzero(expression < 0.0))
    if n_negative:
        print(
            f"WARNING: clipping {n_negative} negative expression values to 0; "
            "CellGemma expects non-negative control expression",
            file=sys.stderr,
        )
        expression = np.maximum(expression, 0.0)

    cell_id: str | None = None
    with contextlib.suppress(Exception):
        cell_id = str(adata.obs_names[args.cell_idx])

    result = {
        "schema_version": SCHEMA_VERSION,
        "dataset": args.dataset,
        "cell_idx": int(args.cell_idx),
        "cell_id": cell_id,
        "gene_names": decoder_genes,
        "expression": [round(float(value), 6) for value in expression],
        "n_genes": len(decoder_genes),
        "gene_column": args.gene_column,
        "source": {
            "file": args.input.name,
            "n_obs": int(adata.n_obs),
            "n_vars": int(adata.n_vars),
            "x_shape": [int(adata.n_obs), int(adata.n_vars)],
        },
        "gene_mapping": {
            "n_decoder_genes": len(decoder_genes),
            "n_input_gene_symbols": len(input_genes),
            "n_input_nonempty_symbols": len(aggregated),
            "n_null_symbols": n_null,
            "n_matched": matched,
            "n_missing_decoder_genes": len(missing),
            "n_extra_input_genes": len(extra),
            "match_fraction": round(match_fraction, 6),
            "min_match_fraction": args.min_match_fraction,
            "missing_decoder_genes_sample": missing[:20],
            "extra_input_genes_sample": extra[:20],
            "duplicate_input_genes": sorted(duplicates)[:20],
            "n_negative_values_clipped": n_negative,
        },
        "expression_stats": {
            "min": round(float(np.min(expression)), 6),
            "max": round(float(np.max(expression)), 6),
            "mean": round(float(np.mean(expression)), 6),
            "n_nonzero": int(np.count_nonzero(expression)),
        },
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(
        f"Wrote {args.output}: dataset={args.dataset}, cell_idx={args.cell_idx}, "
        f"genes={len(decoder_genes)}, matched={matched} ({match_fraction:.1%}), "
        f"nonzero={result['expression_stats']['n_nonzero']}"
    )


if __name__ == "__main__":
    main()
