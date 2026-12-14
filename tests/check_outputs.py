#!/usr/bin/env python3
"""Assertions for CellGemma Galaxy wrapper outputs (used by the test script)."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import NoReturn

import numpy as np


def fail(message: str) -> NoReturn:
    raise SystemExit(f"check_outputs: {message}")


def check_profile(args) -> None:
    profile = json.loads(args.profile.read_text())
    required = {
        "schema_version",
        "dataset",
        "cell_idx",
        "cell_id",
        "gene_names",
        "expression",
        "n_genes",
        "gene_mapping",
        "expression_stats",
    }
    missing = required - set(profile)
    if missing:
        fail(f"profile missing keys: {sorted(missing)}")
    if profile["dataset"] != args.dataset:
        fail(f"profile dataset {profile['dataset']!r} != {args.dataset!r}")
    if profile["cell_idx"] != args.cell_idx:
        fail(f"profile cell_idx {profile['cell_idx']} != {args.cell_idx}")
    genes = profile["gene_names"]
    values = np.asarray(profile["expression"], dtype=float)
    if len(genes) != args.expected_genes:
        fail(f"expected {args.expected_genes} genes, got {len(genes)}")
    if values.size != len(genes):
        fail("gene_names and expression lengths differ")
    if len(set(genes)) != len(genes):
        fail("duplicate gene names in profile")
    if any(gene != gene.upper() for gene in genes):
        fail("gene names are not uppercase")
    if not np.all(np.isfinite(values)):
        fail("non-finite expression values")
    if np.any(values < 0):
        fail("negative expression values in profile")
    mapping = profile["gene_mapping"]
    if mapping["n_missing_decoder_genes"] != 0:
        fail(f"unexpected missing decoder genes: {mapping['n_missing_decoder_genes']}")
    if mapping["match_fraction"] != 1.0:
        fail(f"expected 100% match, got {mapping['match_fraction']}")
    stats = profile["expression_stats"]
    if stats["n_nonzero"] <= 0:
        fail("profile has no nonzero expression")

    controls = json.loads(args.controls.read_text())[args.dataset]
    source = controls["cells"][args.cell_idx]["expression"]
    truth = np.asarray(source, dtype=float)
    expected_genes = [str(gene).upper() for gene in controls["genes"]]
    if genes != expected_genes:
        fail("profile gene order does not match controls_sample.json")
    max_diff = float(np.max(np.abs(values - truth)))
    if max_diff > 1e-6:
        fail(f"profile expression differs from controls_sample.json by {max_diff}")
    print(
        f"profile ok: dataset={args.dataset} genes={len(genes)} "
        f"nonzero={stats['n_nonzero']} max_diff_vs_controls={max_diff:g}"
    )


def check_prediction(args) -> None:
    result = json.loads(args.prediction.read_text())
    required = {
        "schema_version",
        "model",
        "dataset",
        "cell_idx",
        "perturbation",
        "usage",
        "wall_seconds",
        "parsed_up_count",
        "parsed_down_count",
        "top_up",
        "top_down",
        "parse_stats",
        "n_genes",
    }
    missing = required - set(result)
    if missing:
        fail(f"prediction missing keys: {sorted(missing)}")
    if result["dataset"] != args.dataset:
        fail("prediction dataset mismatch")
    if result["n_genes"] != args.expected_genes:
        fail(f"prediction n_genes {result['n_genes']} != {args.expected_genes}")
    if result["parsed_up_count"] <= 0 or result["parsed_down_count"] <= 0:
        fail(
            f"expected parsed up/down genes, got "
            f"{result['parsed_up_count']}/{result['parsed_down_count']}"
        )
    if (result["usage"] or {}).get("completion_tokens") != result["generated_tokens"]:
        fail("generated_tokens does not match usage.completion_tokens")
    if not result["wall_seconds"] > 0:
        fail("wall_seconds is not positive")
    for key in ("top_up", "top_down"):
        items = result[key]
        if not items:
            fail(f"{key} is empty")
        if len(items) > result["top_n"]:
            fail(f"{key} has more than top_n entries")
        for rank, item in enumerate(items, start=1):
            if item.get("rank") != rank:
                fail(f"{key} rank mismatch at position {rank}: {item}")
            if not math.isfinite(item["log_fold_change"]):
                fail(f"{key} has non-finite log fold change: {item}")
    if (
        result["top_up"][0]["log_fold_change"]
        < result["top_down"][0]["log_fold_change"]
    ):
        fail("top_up is not above top_down")

    response = args.response.read_text()
    if not response.strip():
        fail("response.txt is empty")
    if result["response_chars"] != len(response):
        fail("result.response_chars does not match response.txt length")

    with args.tsv.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected_rows = len(result["top_up"]) + len(result["top_down"])
    if len(rows) != expected_rows:
        fail(f"TSV has {len(rows)} rows, expected {expected_rows}")
    if list(rows[0]) != ["gene", "direction", "log_fold_change", "rank"]:
        fail(f"unexpected TSV columns: {list(rows[0])}")
    for direction, key in (("up", "top_up"), ("down", "top_down")):
        block = [row for row in rows if row["direction"] == direction]
        if len(block) != len(result[key]):
            fail(f"TSV {direction} block length mismatch")
        for index, (row, item) in enumerate(
            zip(block, result[key], strict=True), start=1
        ):
            if row["gene"] != item["gene"]:
                fail(f"TSV {direction} gene mismatch at {index}")
            if int(row["rank"]) != index:
                fail(f"TSV {direction} rank mismatch at {index}")
            if abs(float(row["log_fold_change"]) - item["log_fold_change"]) > 1e-4:
                fail(f"TSV {direction} LFC mismatch at {index}")
        if direction == "up" and any(
            float(row["log_fold_change"]) < float(rows[-1]["log_fold_change"])
            for row in block
        ):
            fail("up block is not sorted above down block")
    stats = result["parse_stats"]
    if stats["raw_gene_tokens"] < stats["unique_gene_tokens"]:
        fail("raw gene tokens smaller than unique tokens")
    print(
        f"prediction ok: {result['perturbation']} "
        f"up={result['parsed_up_count']} down={result['parsed_down_count']} "
        f"tokens={result['generated_tokens']} wall={result['wall_seconds']}s "
        f"top={result['top_up'][0]['gene']}/{result['top_down'][0]['gene']}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)

    profile = sub.add_parser("profile")
    profile.add_argument("--profile", type=Path, required=True)
    profile.add_argument("--dataset", required=True)
    profile.add_argument("--cell-idx", type=int, required=True)
    profile.add_argument("--expected-genes", type=int, required=True)
    profile.add_argument(
        "--controls",
        type=Path,
        required=True,
        help="controls_sample.json for exact comparison",
    )
    profile.set_defaults(func=check_profile)

    prediction = sub.add_parser("prediction")
    prediction.add_argument("--prediction", type=Path, required=True)
    prediction.add_argument("--tsv", type=Path, required=True)
    prediction.add_argument("--response", type=Path, required=True)
    prediction.add_argument("--dataset", required=True)
    prediction.add_argument("--expected-genes", type=int, required=True)
    prediction.set_defaults(func=check_prediction)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
