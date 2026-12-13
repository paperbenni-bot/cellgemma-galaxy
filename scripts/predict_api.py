#!/usr/bin/env python3
"""Quick CellGemma smoke test through the existing Stage-2 ``/predict`` API.

Unlike ``predict.py`` this does not consume a prepared AnnData control profile:
the API uses its built-in ``controls_sample.json`` cells.  It exists to verify
the serving stack (Bifrost + Stage-2 API) from Galaxy without duplicating the
full local decoder path.
"""
from __future__ import annotations

import argparse
import json
import os
import time
import urllib.error
import urllib.request
from pathlib import Path

SCHEMA_VERSION = "cellgemma-prediction-api/1"
DEFAULT_API_URL = "http://127.0.0.1:8091/predict"


def fail(message: str) -> "None":
    raise SystemExit(f"cellgemma_predict_api: {message}")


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


def call_api(url: str, payload: dict, timeout: float) -> tuple[dict, float]:
    request = urllib.request.Request(
        url,
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    started = time.time()
    try:
        with opener.open(request, timeout=timeout) as response:
            body = response.read()
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")[:3000]
        fail(f"CellGemma API returned HTTP {exc.code}: {detail}")
    except Exception as exc:  # noqa: BLE001
        fail(f"CellGemma API request to {url} failed: {exc}")
    wall = time.time() - started
    try:
        return json.loads(body), wall
    except Exception as exc:  # noqa: BLE001
        fail(
            f"CellGemma API returned non-JSON ({exc}): "
            f"{body.decode('utf-8', errors='replace')[:1000]}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Call the existing CellGemma /predict API and write Galaxy outputs."
    )
    parser.add_argument("--dataset", required=True, choices=["tahoe", "k562"])
    parser.add_argument("--cell-idx", type=int, default=0)
    parser.add_argument("--kind", required=True, choices=["drug", "knockdown"])
    parser.add_argument("--drug-name")
    parser.add_argument("--smiles")
    parser.add_argument("--concentration", type=float, default=0.5)
    parser.add_argument("--target-gene")
    parser.add_argument("--max-new-tokens", type=int, default=512)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--top-n", type=int, default=25)
    parser.add_argument("--result-json", required=True, type=Path)
    parser.add_argument("--top-genes-tsv", required=True, type=Path)
    parser.add_argument("--response-txt", required=True, type=Path)
    parser.add_argument(
        "--api-url", default=os.environ.get("CELLGEMMA_API_URL", DEFAULT_API_URL)
    )
    parser.add_argument("--timeout", type=float, default=3600.0)
    args = parser.parse_args()

    if args.cell_idx < 0:
        fail("--cell-idx must be 0 or greater")
    if args.max_new_tokens < 1:
        fail("--max-new-tokens must be at least 1")
    if args.top_n < 1:
        fail("--top-n must be at least 1")

    if args.kind == "drug":
        if not args.drug_name or not args.smiles:
            fail("drug perturbation requires --drug-name and --smiles")
        perturbation = {
            "kind": "drug",
            "drug_name": args.drug_name.strip(),
            "smiles": args.smiles.strip(),
            "concentration_um": args.concentration,
        }
    else:
        if not args.target_gene:
            fail("knockdown perturbation requires --target-gene")
        perturbation = {
            "kind": "knockdown",
            "target_gene": args.target_gene.strip().upper(),
        }

    payload = {
        "dataset": args.dataset,
        "cell_idx": args.cell_idx,
        "perturbation": perturbation,
        "max_new_tokens": args.max_new_tokens,
        "temperature": args.temperature,
        "top_n": args.top_n,
        "include_vectors": False,
    }
    response, client_wall = call_api(args.api_url, payload, args.timeout)
    text = response.get("response_text")
    if not isinstance(text, str):
        fail(f"API response has no response_text: {json.dumps(response)[:2000]}")
    up = ranked(response.get("top_up") or [])
    down = ranked(response.get("top_down") or [])

    args.result_json.parent.mkdir(parents=True, exist_ok=True)
    args.top_genes_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.response_txt.parent.mkdir(parents=True, exist_ok=True)
    args.response_txt.write_text(text, encoding="utf-8")
    write_tsv(args.top_genes_tsv, up, down)

    result = {
        "schema_version": SCHEMA_VERSION,
        "backend": args.api_url,
        "model": response.get("model"),
        "dataset": response.get("dataset", args.dataset),
        "cell_idx": response.get("cell_idx", args.cell_idx),
        "perturbation": response.get("perturbation"),
        "perturbation_kind": args.kind,
        "perturbation_details": perturbation,
        "max_new_tokens": args.max_new_tokens,
        "temperature": args.temperature,
        "top_n": args.top_n,
        "n_genes": response.get("n_genes"),
        "usage": response.get("usage"),
        "wall_seconds": response.get("wall_seconds"),
        "client_wall_seconds": round(client_wall, 2),
        "tokens_per_second": response.get("tokens_per_second"),
        "generated_tokens": (response.get("usage") or {}).get("completion_tokens"),
        "parsed_up_count": response.get("parsed_up_count"),
        "parsed_down_count": response.get("parsed_down_count"),
        "response_chars": len(text),
        "top_up": up,
        "top_down": down,
        "api_saved_to": response.get("saved_to"),
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    args.result_json.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    print(
        f"API wall={result['wall_seconds']}s client_wall={client_wall:.1f}s "
        f"parsed up={result['parsed_up_count']} down={result['parsed_down_count']}"
    )
    print(
        "Top up: " + ", ".join(
            f"{item['gene']} ({item['log_fold_change']:+.3f})"
            for item in up[:8]
        )
    )
    print(
        "Top down: " + ", ".join(
            f"{item['gene']} ({item['log_fold_change']:+.3f})"
            for item in down[:8]
        )
    )
    print(f"Wrote {args.result_json}, {args.top_genes_tsv}, {args.response_txt}")


if __name__ == "__main__":
    main()
