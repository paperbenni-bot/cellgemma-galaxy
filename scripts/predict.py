#!/usr/bin/env python3
"""Run CellGemma Stage 1 (Bifrost/llama.cpp) and Stage 2 (ExpressionDecoder).

This is the command-line implementation behind the ``cellgemma_predict`` Galaxy
tool.  It intentionally reuses the functions in the existing local
``run_inference.py`` module (prompt construction, token parsing, decoder and
top-change logic) so the Galaxy path matches the API/CLI path.

Local-only prototype: the model paths, Bifrost URL and Python package set are
machine-specific.  See the repository README.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import NoReturn

import numpy as np

SCHEMA_VERSION = "cellgemma-prediction/1"
DEFAULT_MODEL_DIR = "/home/bioarmbox/models/cellgemma/weights"
DEFAULT_CODE_DIR = "/home/bioarmbox/models/cellgemma"
DEFAULT_GATEWAY = "http://127.0.0.1:8081/v1/completions"
DEFAULT_MODEL = "cellgemma/cellgemma-e4b"
DEFAULT_API_KEY = "local"


def fail(message: str) -> NoReturn:
    raise SystemExit(f"cellgemma_predict: {message}")


def clean_gene(value: object) -> str:
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    return str(value).strip().upper()


def load_run_inference(code_dir: Path, model_dir: Path):
    script = code_dir / "run_inference.py"
    if not script.is_file():
        fail(
            f"run_inference.py not found in {code_dir}; pass --code-dir "
            f"(expected {script})"
        )
    sys.path.insert(0, str(code_dir))
    try:
        import run_inference as ri
    except Exception as exc:
        fail(f"could not import run_inference from {code_dir}: {exc}")
    ri.MODEL_DIR = model_dir
    return ri


def load_profile(path: Path) -> dict:
    try:
        with path.open(encoding="utf-8") as handle:
            profile = json.load(handle)
    except Exception as exc:
        fail(f"could not read control profile {path}: {exc}")
    for key in ("dataset", "cell_idx", "gene_names", "expression"):
        if key not in profile:
            fail(f"control profile {path} is missing required key {key!r}")
    genes = [clean_gene(gene) for gene in profile["gene_names"]]
    values = np.asarray(profile["expression"], dtype=np.float64)
    if len(genes) != values.size:
        fail(
            f"control profile has {len(genes)} gene names but "
            f"{values.size} expression values"
        )
    if len(set(genes)) != len(genes):
        fail("control profile gene_names contains duplicates after uppercasing")
    if not np.all(np.isfinite(values)):
        fail("control profile expression contains non-finite values")
    return {"raw": profile, "genes": genes, "expression": values}


def canonicalize_smiles(smiles: str) -> str:
    try:
        from rdkit import Chem
    except ImportError:
        return smiles
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        fail(f"invalid SMILES string: {smiles!r}")
    return Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)


def build_drug_perturbation(args) -> tuple[str, str, dict]:
    if not args.drug_name or not args.smiles:
        fail("drug perturbation requires --drug-name and --smiles")
    smiles = canonicalize_smiles(args.smiles.strip())
    if args.concentration <= 0:
        fail("--concentration must be greater than 0")
    text = (
        f"Drug name: {args.drug_name.strip()}\n"
        f"Drug SMILES: {smiles}\n"
        f"Concentration: {args.concentration} uM"
    )
    label = f"{args.drug_name.strip()} {args.concentration} uM"
    details = {
        "drug_name": args.drug_name.strip(),
        "smiles_input": args.smiles.strip(),
        "smiles_canonical": smiles,
        "concentration_um": args.concentration,
    }
    return text, label, details


def knockdown_prompt_text(ri, target: str) -> str:
    kg = ri.load_local_json("kg_sentences.json")
    if target not in kg:
        fail(
            f"target gene {target!r} is not present in kg_sentences.json "
            f"({len(kg)} genes); use a gene with a knowledge-graph sentence"
        )
    return f"Gene knockdown: {kg[target].strip()}"


def parse_stats(text: str, gene_to_idx: dict[str, int]) -> dict:
    """Audit raw +/-GENE tokens (duplicates, sign conflicts, unknown genes)."""
    raw_tokens = 0
    duplicates = 0
    conflicts = 0
    unknown = 0
    seen: dict[str, str] = {}
    for token in text.split():
        if len(token) < 2 or token[0] not in "+-":
            continue
        gene = clean_gene(token[1:])
        if gene not in gene_to_idx:
            unknown += 1
            continue
        raw_tokens += 1
        if gene in seen:
            duplicates += 1
            if seen[gene] != token[0]:
                conflicts += 1
        else:
            seen[gene] = token[0]
    return {
        "raw_gene_tokens": raw_tokens,
        "unique_gene_tokens": len(seen),
        "duplicate_gene_tokens": duplicates,
        "conflicting_sign_tokens": conflicts,
        "unknown_gene_tokens": unknown,
    }


def call_bifrost(
    gateway: str,
    api_key: str,
    model: str,
    prompt: str,
    max_new_tokens: int,
    temperature: float,
    top_p: float,
    top_k: int,
    timeout: float,
) -> tuple[dict, float]:
    body = {
        "model": model,
        "prompt": prompt,
        "max_tokens": max_new_tokens,
        "temperature": temperature,
        "top_p": top_p,
        "top_k": top_k,
        "stop": ["<turn|>", "<eos>"],
        "stream": False,
    }
    request = urllib.request.Request(
        gateway,
        data=json.dumps(body).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {api_key}",
        },
        method="POST",
    )
    # Bifrost is local; bypass any HTTP proxy inherited from the environment.
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    started = time.time()
    try:
        with opener.open(request, timeout=timeout) as response:
            payload = response.read()
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")[:3000]
        fail(f"Bifrost/llama.cpp returned HTTP {exc.code}: {detail}")
    except Exception as exc:
        fail(f"Bifrost/llama.cpp request to {gateway} failed: {exc}")
    wall = time.time() - started
    try:
        result = json.loads(payload)
    except Exception as exc:
        fail(
            f"Bifrost returned non-JSON response ({exc}): "
            f"{payload.decode('utf-8', errors='replace')[:1000]}"
        )
    if not result.get("choices"):
        fail(f"Bifrost response has no choices: {json.dumps(result)[:2000]}")
    return result, wall


def ranked(items: list[dict]) -> list[dict]:
    return [dict(item, rank=index + 1) for index, item in enumerate(items)]


def write_tsv(path: Path, up: list[dict], down: list[dict]) -> None:
    lines = ["gene\tdirection\tlog_fold_change\trank"]
    for direction, items in (("up", up), ("down", down)):
        for rank, item in enumerate(items, start=1):
            lines.append(
                f"{item['gene']}\t{direction}\t{item['log_fold_change']:.4f}\t{rank}"
            )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run CellGemma inference from an AnnData-derived control profile."
    )
    parser.add_argument("--control-profile", required=True, type=Path)
    parser.add_argument("--dataset", required=True, choices=["tahoe", "k562"])
    parser.add_argument("--kind", required=True, choices=["drug", "knockdown"])
    parser.add_argument("--drug-name")
    parser.add_argument("--smiles")
    parser.add_argument(
        "--concentration",
        type=float,
        default=0.5,
        help="drug concentration in uM (default: 0.5)",
    )
    parser.add_argument("--target-gene")
    parser.add_argument("--max-new-tokens", type=int, default=512)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--top-p", type=float, default=0.95)
    parser.add_argument("--top-k", type=int, default=64)
    parser.add_argument("--top-n", type=int, default=25)
    parser.add_argument("--result-json", required=True, type=Path)
    parser.add_argument("--top-genes-tsv", required=True, type=Path)
    parser.add_argument("--response-txt", required=True, type=Path)
    parser.add_argument(
        "--gateway", default=os.environ.get("BIFROST_URL", DEFAULT_GATEWAY)
    )
    parser.add_argument(
        "--model", default=os.environ.get("CELLGEMMA_MODEL", DEFAULT_MODEL)
    )
    parser.add_argument(
        "--api-key", default=os.environ.get("BIFROST_API_KEY", DEFAULT_API_KEY)
    )
    parser.add_argument(
        "--model-dir",
        type=Path,
        default=Path(os.environ.get("CELLGEMMA_DIR", DEFAULT_MODEL_DIR)),
        help=f"CellGemma weights directory (default: {DEFAULT_MODEL_DIR})",
    )
    parser.add_argument(
        "--code-dir",
        type=Path,
        default=Path(os.environ.get("CELLGEMMA_CODE_DIR", DEFAULT_CODE_DIR)),
        help=f"directory containing run_inference.py (default: {DEFAULT_CODE_DIR})",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=3600.0,
        help="Bifrost request timeout in seconds (default: 3600)",
    )
    args = parser.parse_args()

    if args.max_new_tokens < 1:
        fail("--max-new-tokens must be at least 1")
    if args.top_n < 1:
        fail("--top-n must be at least 1")
    if not 0.0 <= args.temperature <= 2.0:
        fail("--temperature must be between 0 and 2")
    if not 0.0 < args.top_p <= 1.0:
        fail("--top-p must be in (0, 1]")

    profile = load_profile(args.control_profile)
    profile_dataset = str(profile["raw"]["dataset"])
    if profile_dataset != args.dataset:
        fail(
            f"control profile was prepared for dataset {profile_dataset!r} "
            f"but --dataset is {args.dataset!r}; prepare a matching profile"
        )

    ri = load_run_inference(args.code_dir, args.model_dir)

    if args.kind == "drug":
        perturbation_text, label, details = build_drug_perturbation(args)
    else:
        target = clean_gene(args.target_gene or "")
        if not target:
            fail("knockdown perturbation requires --target-gene")
        perturbation_text = knockdown_prompt_text(ri, target)
        label = f"{target} knockdown"
        details = {"target_gene": target}

    decoder, mean_deltas = ri.load_decoder(args.dataset)
    mean_deltas = {
        clean_gene(gene): float(value) for gene, value in mean_deltas.items()
    }
    decoder_genes = list(mean_deltas)
    if len(decoder_genes) != len(set(decoder_genes)):
        fail("decoder gene list contains duplicates after uppercasing")

    # Reindex the profile to the decoder's canonical gene order.  The prepare
    # tool already does this, but accepting any order makes the tool easier to
    # use with hand-written profiles.
    profile_map = dict(zip(profile["genes"], profile["expression"], strict=True))
    missing = [gene for gene in decoder_genes if gene not in profile_map]
    if missing:
        fail(
            f"control profile is missing {len(missing)} decoder genes; first: "
            f"{', '.join(missing[:10])}. Re-run cellgemma_prepare."
        )
    ctrl_expr = np.asarray(
        [profile_map[gene] for gene in decoder_genes], dtype=np.float32
    )
    if np.any(ctrl_expr < 0):
        fail("control profile contains negative expression values; re-run prepare")
    mean_vec = np.asarray(
        [mean_deltas[gene] for gene in decoder_genes], dtype=np.float32
    )
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)

    prompt = ri.build_prompt(perturbation_text, decoder_genes, ctrl_expr, baseline)
    # llama.cpp adds <bos>; this wrapper matches api_server.py's proven path.
    wrapped_prompt = f"<|turn>user\n{prompt}<turn|>\n<|turn>model\n"

    print(
        f"Calling {args.gateway} model={args.model} dataset={args.dataset} "
        f"cell_idx={profile['raw']['cell_idx']} perturbation={label!r} "
        f"max_new_tokens={args.max_new_tokens}",
        flush=True,
    )
    bifrost_result, wall = call_bifrost(
        args.gateway,
        args.api_key,
        args.model,
        wrapped_prompt,
        args.max_new_tokens,
        args.temperature,
        args.top_p,
        args.top_k,
        args.timeout,
    )
    try:
        text = bifrost_result["choices"][0]["text"]
    except (KeyError, IndexError, TypeError):
        fail(f"unexpected Bifrost response shape: {json.dumps(bifrost_result)[:2000]}")
    if not isinstance(text, str):
        fail(f"Bifrost completion text is not a string: {text!r}")
    usage = bifrost_result.get("usage") or {}
    completion_tokens = usage.get("completion_tokens")

    _predicted_expr, lfc, up, down = ri.reconstruct_expression(
        text, decoder_genes, ctrl_expr, baseline, decoder
    )
    up_top, down_top = ri.top_changes(lfc, decoder_genes, ctrl_expr, n=args.top_n)
    up_top, down_top = ranked(up_top), ranked(down_top)
    stats = parse_stats(text, {gene: i for i, gene in enumerate(decoder_genes)})

    args.result_json.parent.mkdir(parents=True, exist_ok=True)
    args.top_genes_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.response_txt.parent.mkdir(parents=True, exist_ok=True)
    args.response_txt.write_text(text, encoding="utf-8")
    write_tsv(args.top_genes_tsv, up_top, down_top)

    tokens_per_second = (
        round(completion_tokens / wall, 3) if completion_tokens and wall > 0 else None
    )
    result = {
        "schema_version": SCHEMA_VERSION,
        "model": args.model,
        "gateway": args.gateway,
        "dataset": args.dataset,
        "cell_idx": int(profile["raw"]["cell_idx"]),
        "cell_id": profile["raw"].get("cell_id"),
        "perturbation": label,
        "perturbation_kind": args.kind,
        "perturbation_details": details,
        "max_new_tokens": args.max_new_tokens,
        "temperature": args.temperature,
        "top_p": args.top_p,
        "top_k": args.top_k,
        "top_n": args.top_n,
        "n_genes": len(decoder_genes),
        "n_nonzero_control": int(np.count_nonzero(ctrl_expr)),
        "prompt_chars": len(prompt),
        "wrapped_prompt_chars": len(wrapped_prompt),
        "prompt_sha256": hashlib.sha256(prompt.encode("utf-8")).hexdigest(),
        "usage": usage,
        "wall_seconds": round(wall, 2),
        "generated_tokens": completion_tokens,
        "tokens_per_second": tokens_per_second,
        "parsed_up_count": len(up),
        "parsed_down_count": len(down),
        "parse_stats": stats,
        "response_chars": len(text),
        "top_up": up_top,
        "top_down": down_top,
        "control_profile": {
            "dataset": profile_dataset,
            "cell_idx": profile["raw"]["cell_idx"],
            "n_genes": len(profile["genes"]),
            "source_file": (profile["raw"].get("source") or {}).get("file"),
            "gene_mapping": profile["raw"].get("gene_mapping"),
        },
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    args.result_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print(
        f"Bifrost wall={wall:.1f}s completion_tokens={completion_tokens} "
        f"parsed up={len(up)} down={len(down)} "
        f"(duplicates={stats['duplicate_gene_tokens']}, "
        f"conflicts={stats['conflicting_sign_tokens']}, "
        f"unknown={stats['unknown_gene_tokens']})",
        flush=True,
    )
    print(
        "Top up: "
        + ", ".join(
            f"{item['gene']} ({item['log_fold_change']:+.3f})" for item in up_top[:8]
        ),
        flush=True,
    )
    print(
        "Top down: "
        + ", ".join(
            f"{item['gene']} ({item['log_fold_change']:+.3f})" for item in down_top[:8]
        ),
        flush=True,
    )
    print(f"Wrote {args.result_json}, {args.top_genes_tsv}, {args.response_txt}")


if __name__ == "__main__":
    main()
