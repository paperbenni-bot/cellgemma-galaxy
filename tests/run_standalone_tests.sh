#!/usr/bin/env bash
# Standalone end-to-end tests for the CellGemma Galaxy wrappers.
#
# Requires the local model services (llama.cpp :8090, Bifrost :8081) and the
# CellGemma venv.  Runs one drug and one knockdown prediction at 128 tokens.
#
#   ./tests/run_standalone_tests.sh
#   CELLGEMMA_TEST_TOKENS=256 ./tests/run_standalone_tests.sh
#   CELLGEMMA_TEST_API=1 ./tests/run_standalone_tests.sh   # also test /predict API
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${CELLGEMMA_PYTHON:-/home/bioarmbox/models/cellgemma/.venv/bin/python}"
MODEL_DIR="${CELLGEMMA_MODEL_DIR:-/home/bioarmbox/models/cellgemma/weights}"
CODE_DIR="${CELLGEMMA_CODE_DIR:-/home/bioarmbox/models/cellgemma}"
CONTROLS="${CELLGEMMA_CONTROLS:-$MODEL_DIR/controls_sample.json}"
OUT="${CELLGEMMA_TEST_OUT:-/tmp/opencode/cellgemma-galaxy-test}"
TOKENS="${CELLGEMMA_TEST_TOKENS:-128}"

DRUG_NAME="Panobinostat"
DRUG_SMILES='Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1'

mkdir -p "$OUT"
cd "$REPO"

echo "== Generating h5ad fixtures"
"$PY" tests/make_test_anndata.py >/dev/null

echo "== prepare_control: tahoe cell 0 (dense, var_names)"
"$PY" scripts/prepare_control.py \
    --input tests/data/tahoe_cell0.h5ad \
    --dataset tahoe --cell-idx 0 --gene-column index \
    --output "$OUT/tahoe_cell0.control_profile.json" \
    --model-dir "$MODEL_DIR"
"$PY" tests/check_outputs.py profile \
    --profile "$OUT/tahoe_cell0.control_profile.json" \
    --dataset tahoe --cell-idx 0 --expected-genes 19720 \
    --controls "$CONTROLS"

echo "== prepare_control: k562 cell 0 (sparse, gene_symbols column)"
"$PY" scripts/prepare_control.py \
    --input tests/data/k562_cell0.h5ad \
    --dataset k562 --cell-idx 0 --gene-column gene_symbols \
    --output "$OUT/k562_cell0.control_profile.json" \
    --model-dir "$MODEL_DIR"
"$PY" tests/check_outputs.py profile \
    --profile "$OUT/k562_cell0.control_profile.json" \
    --dataset k562 --cell-idx 0 --expected-genes 18238 \
    --controls "$CONTROLS"

echo "== prepare_control: scrambled gene order / lowercase gene_symbols"
"$PY" - "$OUT/tahoe_cell0.control_profile.json" "$OUT/scrambled.h5ad" <<'PY'
import json, sys
import anndata as ad
import numpy as np
import pandas as pd

profile = json.load(open(sys.argv[1]))
genes = profile["gene_names"]
expression = np.asarray(profile["expression"], dtype=np.float32)
order = np.arange(len(genes))[::-1]
adata = ad.AnnData(
    X=expression[order].reshape(1, -1),
    obs=pd.DataFrame(index=["scrambled"]),
    var=pd.DataFrame(
        {"gene_symbols": [genes[i].lower() for i in order]},
        index=[f"ENSG{i:05d}" for i in range(len(genes))],
    ),
)
adata.write_h5ad(sys.argv[2])
PY
"$PY" scripts/prepare_control.py \
    --input "$OUT/scrambled.h5ad" \
    --dataset tahoe --cell-idx 0 --gene-column gene_symbols \
    --output "$OUT/scrambled.control_profile.json" \
    --model-dir "$MODEL_DIR"
"$PY" tests/check_outputs.py profile \
    --profile "$OUT/scrambled.control_profile.json" \
    --dataset tahoe --cell-idx 0 --expected-genes 19720 \
    --controls "$CONTROLS"

echo "== predict: tahoe drug, ${TOKENS} new tokens"
"$PY" scripts/predict.py \
    --control-profile "$OUT/tahoe_cell0.control_profile.json" \
    --dataset tahoe --kind drug \
    --drug-name "$DRUG_NAME" --smiles "$DRUG_SMILES" --concentration 0.5 \
    --max-new-tokens "$TOKENS" --top-n 25 \
    --result-json "$OUT/tahoe_drug_result.json" \
    --top-genes-tsv "$OUT/tahoe_drug_top_genes.tsv" \
    --response-txt "$OUT/tahoe_drug_response.txt" \
    --model-dir "$MODEL_DIR" --code-dir "$CODE_DIR"
"$PY" tests/check_outputs.py prediction \
    --prediction "$OUT/tahoe_drug_result.json" \
    --tsv "$OUT/tahoe_drug_top_genes.tsv" \
    --response "$OUT/tahoe_drug_response.txt" \
    --dataset tahoe --expected-genes 19720

echo "== predict: k562 MYC knockdown, ${TOKENS} new tokens"
"$PY" scripts/predict.py \
    --control-profile "$OUT/k562_cell0.control_profile.json" \
    --dataset k562 --kind knockdown --target-gene MYC \
    --max-new-tokens "$TOKENS" --top-n 25 \
    --result-json "$OUT/k562_myc_kd_result.json" \
    --top-genes-tsv "$OUT/k562_myc_kd_top_genes.tsv" \
    --response-txt "$OUT/k562_myc_kd_response.txt" \
    --model-dir "$MODEL_DIR" --code-dir "$CODE_DIR"
"$PY" tests/check_outputs.py prediction \
    --prediction "$OUT/k562_myc_kd_result.json" \
    --tsv "$OUT/k562_myc_kd_top_genes.tsv" \
    --response "$OUT/k562_myc_kd_response.txt" \
    --dataset k562 --expected-genes 18238

if [[ "${CELLGEMMA_TEST_API:-0}" == "1" ]]; then
    echo "== predict_api: tahoe drug smoke test"
    "$PY" scripts/predict_api.py \
        --dataset tahoe --cell-idx 0 --kind drug \
        --drug-name "$DRUG_NAME" --smiles "$DRUG_SMILES" --concentration 0.5 \
        --max-new-tokens "$TOKENS" --top-n 10 \
        --result-json "$OUT/api_tahoe_drug_result.json" \
        --top-genes-tsv "$OUT/api_tahoe_drug_top_genes.tsv" \
        --response-txt "$OUT/api_tahoe_drug_response.txt"
    "$PY" - "$OUT/api_tahoe_drug_result.json" <<'PY'
import json, sys
result = json.load(open(sys.argv[1]))
assert result["parsed_up_count"] > 0 and result["parsed_down_count"] > 0
assert result["top_up"] and result["top_down"]
print("API smoke ok:", result["top_up"][0]["gene"], result["top_down"][0]["gene"])
PY
fi

echo "== Negative controls (must fail before/without model generation)"
if "$PY" scripts/prepare_control.py \
        --input tests/data/tahoe_cell0.h5ad \
        --dataset tahoe --cell-idx 1 --gene-column index \
        --output "$OUT/should_not_exist.json" --model-dir "$MODEL_DIR" \
        >"$OUT/err_cell_idx.log" 2>&1; then
    echo "ERROR: out-of-range cell_idx unexpectedly succeeded" >&2
    exit 1
fi
grep -q "out of range" "$OUT/err_cell_idx.log"

if "$PY" scripts/prepare_control.py \
        --input tests/data/tahoe_cell0.h5ad \
        --dataset tahoe --cell-idx 0 --gene-column not_a_column \
        --output "$OUT/should_not_exist.json" --model-dir "$MODEL_DIR" \
        >"$OUT/err_gene_column.log" 2>&1; then
    echo "ERROR: missing gene column unexpectedly succeeded" >&2
    exit 1
fi
grep -q "is not in AnnData.var" "$OUT/err_gene_column.log"

if "$PY" scripts/predict.py \
        --control-profile "$OUT/tahoe_cell0.control_profile.json" \
        --dataset k562 --kind drug --drug-name "$DRUG_NAME" \
        --smiles "$DRUG_SMILES" --max-new-tokens 1 \
        --result-json "$OUT/should_not_exist.json" \
        --top-genes-tsv "$OUT/should_not_exist.tsv" \
        --response-txt "$OUT/should_not_exist.txt" \
        --model-dir "$MODEL_DIR" --code-dir "$CODE_DIR" \
        >"$OUT/err_dataset.log" 2>&1; then
    echo "ERROR: dataset mismatch unexpectedly succeeded" >&2
    exit 1
fi
grep -q "prepared for dataset" "$OUT/err_dataset.log"

if "$PY" scripts/predict.py \
        --control-profile "$OUT/k562_cell0.control_profile.json" \
        --dataset k562 --kind knockdown --target-gene NOT_A_REAL_GENE_XYZ \
        --max-new-tokens 1 \
        --result-json "$OUT/should_not_exist.json" \
        --top-genes-tsv "$OUT/should_not_exist.tsv" \
        --response-txt "$OUT/should_not_exist.txt" \
        --model-dir "$MODEL_DIR" --code-dir "$CODE_DIR" \
        >"$OUT/err_target.log" 2>&1; then
    echo "ERROR: unknown knockdown target unexpectedly succeeded" >&2
    exit 1
fi
grep -q "not present in kg_sentences.json" "$OUT/err_target.log"

echo "PASS: standalone CellGemma Galaxy wrapper tests completed"
echo "Outputs: $OUT"
