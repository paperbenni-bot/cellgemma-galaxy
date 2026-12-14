#!/usr/bin/env python3
"""Create small h5ad fixtures from CellGemma's bundled control samples.

Run with the CellGemma venv:
    /home/bioarmbox/models/cellgemma/.venv/bin/python tests/make_test_anndata.py

Creates:
  tests/data/tahoe_cell0.h5ad  - dense (1 x 19,720), A549 cell 0
  tests/data/k562_cell0.h5ad   - sparse CSR (1 x 18,238), K562 cell 0
  test-data/                   - copies for Galaxy's <test> data resolver
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

CONTROLS = Path("/home/bioarmbox/models/cellgemma/weights/controls_sample.json")
REPO = Path(__file__).resolve().parent.parent


def write_fixture(dataset: str, cell_idx: int, destination: Path, sparse: bool) -> None:
    with CONTROLS.open(encoding="utf-8") as handle:
        controls = json.load(handle)[dataset]
    genes = [str(gene).upper() for gene in controls["genes"]]
    cell = controls["cells"][cell_idx]
    expression = np.asarray(cell["expression"], dtype=np.float32).reshape(1, -1)
    matrix = sp.csr_matrix(expression) if sparse else expression
    adata = ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=[str(cell.get("cell_id", f"cell_{cell_idx}"))]),
        var=pd.DataFrame(
            {"gene_symbols": genes},
            index=pd.Index(genes, name="gene_symbols"),
        ),
    )
    adata.uns["cellgemma_fixture"] = {
        "dataset": dataset,
        "cell_idx": cell_idx,
        "source": "weights/controls_sample.json",
        "cell_line": controls.get("cell_line"),
        "cell_line_id": controls.get("cell_line_id"),
    }
    destination.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(destination)
    print(f"wrote {destination} shape={adata.shape} sparse={sparse}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=REPO / "tests" / "data")
    parser.add_argument("--galaxy-test-data", type=Path, default=REPO / "test-data")
    args = parser.parse_args()

    tahoe = args.output_dir / "tahoe_cell0.h5ad"
    k562 = args.output_dir / "k562_cell0.h5ad"
    write_fixture("tahoe", 0, tahoe, sparse=False)
    write_fixture("k562", 0, k562, sparse=True)

    args.galaxy_test_data.mkdir(parents=True, exist_ok=True)
    for source in (tahoe, k562):
        shutil.copy2(source, args.galaxy_test_data / source.name)
    print(f"copied fixtures to {args.galaxy_test_data}")


if __name__ == "__main__":
    main()
