# CellGemma Galaxy tools

Galaxy 26.1 tool wrappers for
[CellGemma](https://gemma.ai/models/cellgemma/) on this Orin host. The
prototype is installed in a local Galaxy instance and has been validated on two
real histories: a drug response and a clean MYC knockdown.

The suite turns a **control cell from an AnnData `.h5ad` file plus a
perturbation** into **ranked predicted genes** using the full CellGemma
two-stage pipeline:

```text
.h5ad control cell
      │
      ▼
cellgemma_prepare ──> control_profile.json
      │
      ▼
cellgemma_predict ──> Bifrost :8081 ──> llama.cpp :8090
      │                                   cellgemma/cellgemma-e4b Q8_0
      │                                   (Stage 1: +GENE / -GENE tokens)
      ▼
ExpressionDecoder (PyTorch, Stage 2)
      │
      ├── result.json
      ├── top_genes.tsv
      └── response.txt
```

This is a **working local prototype**, not a ToolShed-ready package. It pins
host paths, uses the shared CellGemma virtualenv, and calls a live single-slot
model service. Local Galaxy integration and a history-level end-to-end test are
done; see [Galaxy end-to-end validation](#galaxy-end-to-end-validation).
Containerisation, a Data Manager, broader decoder coverage, mock tests and the
Pulsar/public-Galaxy phase remain. See [Limitations](#limitations) and
[Next steps](#next-steps).

## Repository layout

```text
cellgemma_prepare.xml          Galaxy tool: AnnData -> control profile
cellgemma_predict.xml          Galaxy tool: profile + perturbation -> results
cellgemma_predict_api.xml      Optional smoke-test tool using /predict API
scripts/prepare_control.py     prepare implementation
scripts/predict.py             predict implementation (uses run_inference.py)
scripts/predict_api.py         /predict API client implementation
galaxy/tool_conf_snippet.xml   section to merge into Galaxy tool_conf.xml
workflows/cellgemma_anndata_drug.ga
                               Galaxy workflow: input -> prepare -> predict
tests/data/tahoe_cell0.h5ad    dense 1 x 19,720 AnnData fixture (A549 cell 0)
tests/data/k562_cell0.h5ad     sparse 1 x 18,238 AnnData fixture (K562 cell 0)
test-data/                     copies used by Galaxy's tool-test resolver
tests/make_test_anndata.py     regenerate fixtures from controls_sample.json
tests/check_outputs.py         output assertions used by the test script
tests/run_standalone_tests.sh  end-to-end standalone test suite
```

## Prerequisites

The following services must already be running (they are owned by the host
installation, not this repository):

| Service | Address | Purpose |
| - | - | - |
| llama.cpp | `http://127.0.0.1:8090` | Q8_0 `cellgemma-e4b` |
| Bifrost | `http://127.0.0.1:8081/v1/completions` | gateway, Bearer `local` |
| Stage-2 API | `http://127.0.0.1:8091/predict` | optional API smoke tool |

Check:

```bash
curl -s http://127.0.0.1:8090/health
curl -s http://127.0.0.1:8091/health
```

The wrappers use:

| Path | Value |
| - | - |
| Python | `/home/bioarmbox/models/cellgemma/.venv/bin/python` |
| `run_inference.py` | `/home/bioarmbox/models/cellgemma/run_inference.py` |
| weights / decoders | `/home/bioarmbox/models/cellgemma/weights` |
| controls + KG | `weights/controls_sample.json`, `weights/kg_sentences.json` |

`anndata` and `h5py` were added to the shared CellGemma venv for this
prototype (without changing numpy/torch):

```bash
uv pip install --python /home/bioarmbox/models/cellgemma/.venv/bin/python anndata h5py
# installed: anndata 0.13.5, h5py 3.16.0, pandas 3.1.2, scipy 1.18.1
```

The wrappers also accept `CELLGEMMA_DIR`, `CELLGEMMA_CODE_DIR`, `BIFROST_URL`,
`CELLGEMMA_MODEL`, `BIFROST_API_KEY`, and `CELLGEMMA_API_URL` environment
variables, but the Galaxy XML intentionally pins the local values.

## Quick start (standalone)

Generate/re-generate the fixtures (already committed):

```bash
cd /home/bioarmbox/stuff/cellgemma-galaxy
/home/bioarmbox/models/cellgemma/.venv/bin/python tests/make_test_anndata.py
```

Prepare one control cell:

```bash
/home/bioarmbox/models/cellgemma/.venv/bin/python scripts/prepare_control.py \
    --input tests/data/tahoe_cell0.h5ad \
    --dataset tahoe --cell-idx 0 --gene-column index \
    --output /tmp/opencode/cellgemma-galaxy-test/tahoe_cell0.control_profile.json \
    --model-dir /home/bioarmbox/models/cellgemma/weights
```

Predict a drug response (128 tokens = fast smoke test):

```bash
/home/bioarmbox/models/cellgemma/.venv/bin/python scripts/predict.py \
    --control-profile /tmp/opencode/cellgemma-galaxy-test/tahoe_cell0.control_profile.json \
    --dataset tahoe --kind drug \
    --drug-name Panobinostat \
    --smiles 'Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1' \
    --concentration 0.5 --max-new-tokens 128 --top-n 25 \
    --result-json /tmp/opencode/cellgemma-galaxy-test/tahoe_drug_result.json \
    --top-genes-tsv /tmp/opencode/cellgemma-galaxy-test/tahoe_drug_top_genes.tsv \
    --response-txt /tmp/opencode/cellgemma-galaxy-test/tahoe_drug_response.txt \
    --model-dir /home/bioarmbox/models/cellgemma/weights \
    --code-dir /home/bioarmbox/models/cellgemma
```

Run the full standalone test suite (one drug + one knockdown, plus negative
controls):

```bash
./tests/run_standalone_tests.sh
# also exercise the /predict API smoke tool:
CELLGEMMA_TEST_API=1 ./tests/run_standalone_tests.sh
```

## Galaxy integration

The tools are installed and working in the local **Galaxy 26.1** instance at
`http://127.0.0.1:8082` for validation. They are not distributed through the
Galaxy ToolShed. The Galaxy checkout itself is owned by another agent; this
repository supplies the XML wrappers, scripts, toolbox snippet and exported
workflow.

`galaxy/tool_conf_snippet.xml` is the section that was merged into the local
Galaxy `config/tool_conf.xml` (or an included tool config):

```xml
<section id="cellgemma" name="CellGemma">
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_prepare.xml"/>
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_predict.xml"/>
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_predict_api.xml"/>
</section>
```

The three XML files parse with Galaxy 26.1's tool parser/linter with zero errors
(only expected warnings about missing citations and, for `predict`, no live
Galaxy `<test>`).

After merging the section, restart/reload Galaxy according to the local setup.
Requirements:

* Galaxy must recognise the `h5ad` datatype (it ships with an `Anndata`
  datatype in recent Galaxy releases). Upload `tahoe_cell0.h5ad` and confirm
  its format is `h5ad`; if auto-detection fails, set the datatype manually.
* The Galaxy process must be able to reach `127.0.0.1:8081`/`:8091`, read the
  CellGemma venv and weights, and execute the wrapper scripts.
* The bundled Galaxy test for `cellgemma_prepare` expects
  `test-data/tahoe_cell0.h5ad`. `tests/make_test_anndata.py` keeps that copy in
  sync with `tests/data/`.
* `cellgemma_predict` has no automated Galaxy `<test>` because it would hit the
  live single-slot model service. Use the standalone test script instead.

### Importing the workflow

`workflows/cellgemma_anndata_drug.ga` is a three-step workflow exported from the
local instance:

1. **Input Dataset** - upload any compatible `.h5ad`.
2. **CellGemma: prepare control profile** - `tahoe`, cell 0, `index` gene
   column.
3. **CellGemma: predict perturbation** - Panobinostat 0.5 uM, SMILES filled
   in, 128 tokens, top 25.

Import it through **Workflow > Import** in Galaxy, then adjust the cell index
or perturbation in the tool form. The exported step state contains local
`chromInfo` paths from this Galaxy installation; Galaxy rewrites or ignores
those on a different server. The workflow covers the drug case; for a
knockdown, switch the `perturbation` conditional to **Gene knockdown** and set
the target gene.

A typical Galaxy history:

1. Upload `tests/data/tahoe_cell0.h5ad` (or any compatible `.h5ad`).
2. Run **CellGemma: prepare control profile**.
3. Run **CellGemma: predict perturbation** on the resulting JSON.
4. Inspect/download `result.json`, `top_genes.tsv`, and `response.txt`.

## Galaxy end-to-end validation

Two real histories were completed in the local Galaxy 26.1 instance on
2026-12-14. Both were submitted through Galaxy's tool API into normal histories
and used Galaxy's local job runner; no standalone wrapper calls were involved.
Settings were `max_new_tokens=128`,
temperature 0.7, top-p 0.95, top-k 64, `top_n=25`.

| Dataset | Perturbation | Tokens | Wall | Tok/s | Parsed up/down | Top up (first 3) | Top down (first 3) |
| - | - | -: | -: | -: | -: | - | - |
| tahoe (A549) | Panobinostat 0.5 uM (drug) | 128 | 8.60 s | 14.875 | 32 / 32 | HSP90AA1, MYH9, CALR | FNDC3B, SERPINE1, MT-CO3 |
| k562 | MYC knockdown | 128 | 8.86 s | 14.445 | 32 / 32 | BTG1, TXNIP, DDIT3 | PTMA, HSPE1, NOLC1 |

Notes:

* Drug history: `CellGemma — Galaxy end-to-end test`, history ID
  `0a248a1f62a0cc04`. Top changes included HSP90AA1 +0.1851, MYH9 +0.1780,
  CALR +0.1561, FNDC3B -0.2251, SERPINE1 -0.2182 and MT-CO3 -0.2026.
* MYC knockdown history: `CellGemma — Galaxy MYC knockdown (clean)`, history
  ID `3f5830403180d620`, predict job `c9468fdb6dc5c5f1`. The job command line
  confirmed `--kind 'knockdown' --target-gene 'MYC'`. It used 4,484 prompt
  tokens (4,483 cached) and produced 32 up / 32 down with no duplicate,
  conflicting or unknown gene tokens. Top changes: BTG1 +0.2928, TXNIP +0.2441,
  DDIT3 +0.2071 up; PTMA -0.2598, HSPE1 -0.2364, NOLC1 -0.2270 down.
* Values are taken from the `result.json` and `top_genes.tsv` written by those
  histories. Results are stochastic at temperature 0.7; reruns will vary.
* Both runs completed Stage 2 with the dataset-specific ExpressionDecoder and
  wrote all three outputs (`result.json`, `top_genes.tsv`, `response.txt`).

## Tool details

### `cellgemma_prepare`

| Input | Meaning |
| - | - |
| `input` | `.h5ad` AnnData; `.X` must be cells x genes |
| `dataset` | `tahoe` (A549) or `k562` (K562) |
| `cell_idx` | 0-based row in `.obs` / `.X` |
| `gene_column` | `index` for `var_names`, or a `var` column such as `gene_symbols` |

Processing:

* Reads the selected row (dense, CSR, or CSC `.X`).
* Uppercases gene symbols; duplicate symbols are summed and reported.
* Reindexes expression to the decoder's `mean_delta_global.json` gene order.
* Missing decoder genes are filled with 0; the tool fails below 80% match.
  Mismatch diagnostics name the first missing/extra genes.
* Clips negative values to 0 (reported; CellGemma expects non-negative input).
* Does **not** normalise raw counts. Input should already be normalised like
  CellGemma's `controls_sample.json` (log-scale, non-negative).

Output `control_profile.json` contains the dataset, cell index/id, uppercase
decoder-ordered genes, expression vector, gene-mapping audit, and expression
statistics. For the test fixtures it matches `controls_sample.json` exactly
(max absolute difference 0).

### `cellgemma_predict`

| Input | Meaning |
| - | - |
| `control_profile` | Output of `cellgemma_prepare` (dataset must match) |
| `dataset` | `tahoe` or `k562` |
| `perturbation.kind` | `drug` or `knockdown` |
| drug fields | name, SMILES (RDKit-canonicalised), concentration in uM |
| knockdown field | target gene; must exist in `kg_sentences.json` |
| `max_new_tokens` | Stage-1 generation budget; 128-256 smoke, 1024-8192 real |
| `temperature` | sampling temperature (default 0.7) |
| `top_n` | number of up/down genes in JSON/TSV |

Processing:

* Loads the dataset ExpressionDecoder and `mean_delta_global.json`.
* Builds the prompt with `run_inference.build_prompt` from the AnnData-derived
  control vector, then wraps it exactly like the working Stage-2 API:
  `<|turn>user\n…<turn|>\n<|turn>model\n` (llama.cpp adds BOS).
* POSTs to Bifrost `/v1/completions` with model
  `cellgemma/cellgemma-e4b`, `max_tokens`, temperature/top-p/top-k, and stop
  sequences `<turn|>`/`<eos>`.
* Parses `+GENE`/`-GENE` tokens with
  `run_inference.parse_output_sentence`: first occurrence wins, duplicates and
  sign conflicts are dropped, unknown genes are ignored. Audit counts are in
  `result.json` (`parse_stats`).
* Runs `run_inference.reconstruct_expression` (ExpressionDecoder) and
  `top_changes` (only genes expressed in the control are ranked).

Outputs:

* `result.json` - model, gateway, dataset, perturbation, usage, wall time,
  tokens/s, parsed up/down counts, dedup statistics, top lists with ranks,
  prompt hash, control-profile provenance.
* `top_genes.tsv` - `gene`, `direction`, `log_fold_change`, `rank`
  (rank is per direction).
* `response.txt` - raw Stage-1 completion as returned by Bifrost.

### `cellgemma_predict_api` (optional smoke test)

Calls `POST http://127.0.0.1:8091/predict` and writes the same three output
types. It uses the API's bundled `controls_sample.json` controls, so it does
**not** consume an AnnData-derived profile. Use it only to check the serving
stack; the real pipeline is `prepare` -> `predict`.

## Test results (2026-12-14, Orin)

Commands: `CELLGEMMA_TEST_API=1 ./tests/run_standalone_tests.sh` with
`max_new_tokens=128`, temperature 0.7.

| Case | Wall | Tokens/s | Parsed up/down | Top up (first 3) | Top down (first 3) |
| - | -: | -: | -: | - | - |
| tahoe, Panobinostat 0.5 uM | 8.54 s | 14.99 | 32 / 31 | MYH9 +0.244, HSP90AA1 +0.196, HSP90AB1 +0.170 | FNDC3B -0.230, MT-CO3 -0.203, NDRG1 -0.183 |
| k562, MYC knockdown | 11.31 s | 11.32 | 32 / 32 | TXNIP +0.302, BTG1 +0.293, DDIT3 +0.207 | PTMA -0.260, HSPE1 -0.236, HSPD1 -0.220 |
| API smoke, tahoe drug | 10.80 s | 11.85 | 32 / 32 | HSP90AA1 +0.200, PPP1R15A +0.144, MYH9 +0.142 | SERPINE1 -0.240, FNDC3B -0.237, MT-CO3 -0.203 |

Observations:

* Prepared profiles match the bundled controls exactly (100% gene match,
  7,723 nonzero genes for tahoe cell 0, 6,219 for k562 cell 0). A scrambled,
  lowercase-gene-symbol fixture also round-trips to the same profile.
* The tahoe drug run emitted `-PTPRJ` twice. `parse_stats` recorded
  `raw_gene_tokens=64`, `unique_gene_tokens=63`, `duplicate_gene_tokens=1`;
  the output kept the first occurrence and reported 32 up / 31 down. This
  demonstrates the first-occurrence-wins dedup path on a real completion.
* Drug results are biologically plausible: Panobinostat (HDAC inhibitor)
  raises HSP90AA1/HSP90AB1/HSPA5 and represses SERPINE1/FNDC3B; both local
  `predict.py` and the `/predict` API agree on the leading genes despite
  sampling.
* Negative controls (out-of-range cell, missing gene column, dataset mismatch,
  unknown knockdown target) fail with clear messages before model generation.
* Total standalone suite runtime: about 65 s with the API smoke test enabled.

Results are stochastic (temperature 0.7); exact genes/ranks vary between runs.
Increase `max_new_tokens` for a fuller ranking.

## Galaxy integration gotchas

### SMILES sanitization

Galaxy's default text-parameter sanitizer rewrites `[` and `]` to
`__ob__` / `__cb__` before substituting the value into the tool command. That
corrupts SMILES such as `Cc1[nH]c2ccccc2c1...` and makes RDKit fail. The
`smiles` parameter in both `cellgemma_predict.xml` and
`cellgemma_predict_api.xml` therefore has:

```xml
<sanitizer sanitize="false"/>
<validator type="regex" message="SMILES contains unsupported characters">^[A-Za-z0-9@+\-\[\]\(\)\\/#=%.*:]+$</validator>
```

If you copy or adapt these tools, keep both elements. Disabling the sanitizer
alone would remove Galaxy's shell-safety layer; the regex keeps the value within
a conservative SMILES character set, and the command still single-quotes the
value.

### Conditional input encoding in the legacy tool API

When calling `cellgemma_predict` through Galaxy's legacy tool API instead of the
UI, conditional parameters must use Galaxy's flattened key names:

```json
{
  "perturbation|kind": "knockdown",
  "perturbation|target_gene": "MYC"
}
```

The drug branch uses `perturbation|drug_name`, `perturbation|smiles` and
`perturbation|concentration`. Sending a nested object such as
`{"perturbation": {"kind": "knockdown", "target_gene": "MYC"}}` does not raise
an error; Galaxy falls back to the default `drug` branch and silently ignores
the knockdown values. This is a test-harness/API-encoding gotcha, not a model
bug. The Galaxy UI and exported workflows encode the conditional correctly.

## Limitations

* **Local-only paths and venv.** Tool XML hardcodes
  `/home/bioarmbox/models/cellgemma/...`; there are no containers or Galaxy
  requirements. The wrappers are installed and validated in the local Galaxy
  26.1 instance, but moving to another host requires editing the XML/wrappers.
* **No queueing.** llama.cpp/Bifrost is single-slot. Galaxy can submit
  concurrent jobs; they will serialise at the server but should not be run in
  parallel deliberately.
* **Normalisation is assumed.** The prepare tool does not convert raw counts to
  log-normalised expression. Inputs must match the scale of
  `controls_sample.json`.
* **Only tahoe and k562** are exposed in Galaxy, although 13 decoders exist.
  The standalone scripts also accept only these two.
* **No Data Manager yet.** Model weights, ExpressionDecoders, control profiles
  and knowledge-graph data are pre-provisioned on this host instead of being
  managed through Galaxy data tables or a Data Manager.
* **Gene matching is symbol-based** (uppercase). Ensembl-ID-only AnnData files
  will fail the 80% match check; a symbol-mapping tool/table is future work.
  Duplicate symbols are summed; missing decoder genes become zero.
* **No full expression vectors in outputs.** `result.json` reports top genes
  and counts, not the 19,720-element predicted expression/LFC vectors, to keep
  Galaxy datasets small. The vectors are available inside the wrapper and can
  be added as an HDF5/TSV output later.
* **Stochastic, model-dependent.** Low token budgets truncate the ranking.
  This is a research prototype, not a validated clinical predictor.
* **Stage-1 prompt wrapper is copied from the working API.** Changes to
  llama.cpp/Bifrost chat-template handling must be mirrored here and in
  `api_server.py`.
* **Galaxy tool test coverage.** Only `cellgemma_prepare` has an XML `<test>`;
  `predict` still requires the live service. The standalone script covers the
  wrappers, JSON/TSV consistency and negative paths, but there is no mock
  Bifrost or recorded-response Galaxy test yet.
* **Pulsar/public Galaxy are not part of this prototype.** Everything runs on
  the local Galaxy instance with the local job runner.

## Next steps

Local Galaxy integration and the history-level end-to-end test are done. The
remaining work is:

1. **Containerisation and packaging.** Package the wrappers as a
   Bioconda/ToolShed tool with a container that includes anndata, torch,
   safetensors, numpy and (optionally) RDKit; replace absolute paths with
   Galaxy requirements/`$__tool_directory__` and environment variables.
2. **Galaxy Data Manager.** Manage model weights, ExpressionDecoders, control
   profiles, knowledge-graph data and versioned reference assets instead of
   host paths, and add a symbol-synonym/Ensembl mapping table.
3. **All decoders.** Expose all 13 dataset decoders plus a
   normalisation/preprocessing tool for raw counts, with explicit metadata about
   the expected expression scale.
4. **Mock tests.** Add a Galaxy `<test>` with a mock Bifrost server or recorded
   Stage-1 response so `cellgemma_predict` can run in CI without the GPU
   service, and cover the flattened conditional input encoding.
5. **Pulsar/public Galaxy.** Move from the local runner to the public-Galaxy
   phase: Pulsar in message-queue mode, containerised execution, GPU
   destination routing, resource declarations, and the necessary university and
   operator approvals.
6. Add optional outputs for full predicted expression/LFC vectors (HDF5, TSV or
   compressed JSON), a knockdown workflow export, and a plotting/volcano tool.
7. Add retry/timeout/queue handling around Bifrost and record server/model
   provenance (llama.cpp version, model hash) in `result.json`.

## License / provenance

The Galaxy XML and wrapper scripts are prototype integration code. CellGemma
model weights and the upstream inference logic live under
`/home/bioarmbox/models/cellgemma` and retain their original terms. This
repository does not redistribute model weights.
