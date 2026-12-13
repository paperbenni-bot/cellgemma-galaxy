# CellGemma Galaxy tools

Local-only Galaxy integration for
[CellGemma](https://gemma.ai/models/cellgemma/) on this Orin host.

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
model service. See [Limitations](#limitations) and [Next steps](#next-steps).

## Repository layout

```text
cellgemma_prepare.xml          Galaxy tool: AnnData -> control profile
cellgemma_predict.xml          Galaxy tool: profile + perturbation -> results
cellgemma_predict_api.xml      Optional smoke-test tool using /predict API
scripts/prepare_control.py     prepare implementation
scripts/predict.py             predict implementation (uses run_inference.py)
scripts/predict_api.py         /predict API client implementation
galaxy/tool_conf_snippet.xml   section to merge into Galaxy tool_conf.xml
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

The tools are **not** installed into Galaxy by this repository; another agent
owns the Galaxy checkout at `/home/bioarmbox/stuff/galaxy`. To add them, merge
the section from `galaxy/tool_conf_snippet.xml` into the `<toolbox>` element of
that Galaxy's `config/tool_conf.xml` (or an included tool config):

```xml
<section id="cellgemma" name="CellGemma">
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_prepare.xml"/>
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_predict.xml"/>
    <tool file="/home/bioarmbox/stuff/cellgemma-galaxy/cellgemma_predict_api.xml"/>
</section>
```

The three XML files parse with Galaxy 26.1's tool parser/linter with zero errors
(only expected warnings about missing citations and, for `predict`, no live
Galaxy `<test>`). The local Galaxy instance is owned by another agent; these
tools were not inserted into its `tool_conf.xml` by this repository.

Then restart/reload Galaxy according to the local setup. Requirements:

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

A typical Galaxy history:

1. Upload `tests/data/tahoe_cell0.h5ad` (or any compatible `.h5ad`).
2. Run **CellGemma: prepare control profile**.
3. Run **CellGemma: predict perturbation** on the resulting JSON.
4. Inspect/download `result.json`, `top_genes.tsv`, and `response.txt`.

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

## Galaxy integration gotcha: SMILES sanitization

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

## Limitations

* **Local-only paths and venv.** Tool XML hardcodes
  `/home/bioarmbox/models/cellgemma/...`; there are no containers or Galaxy
  requirements. Moving this to another host requires editing the XML/wrappers.
* **No queueing.** llama.cpp/Bifrost is single-slot. Galaxy can submit
  concurrent jobs; they will serialise at the server but should not be run in
  parallel deliberately.
* **Normalisation is assumed.** The prepare tool does not convert raw counts to
  log-normalised expression. Inputs must match the scale of
  `controls_sample.json`.
* **Only tahoe and k562** are exposed in Galaxy, although 13 decoders exist.
  The standalone scripts also accept only these two.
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
  `predict` requires the live service. The standalone script covers the
  wrappers, JSON/TSV consistency, and negative paths.

## Next steps

1. Package the wrappers as a Bioconda/ToolShed tool with a container that
   includes anndata, torch, safetensors, numpy, and (optionally) RDKit; replace
   absolute paths with Galaxy requirements/`$__tool_directory__` and env vars.
2. Add a Galaxy data manager or small mapping table for gene-symbol synonyms
   and Ensembl IDs, instead of failing below 80%.
3. Add optional outputs for full predicted expression/LFC vectors (HDF5,
   `.tsv`, or compressed JSON) and a plotting/volcano tool.
4. Add a Galaxy test with a mock Bifrost server (or recorded Stage-1 response)
   so `cellgemma_predict` can be tested in CI without the GPU service.
5. Expose all 13 decoders and a normalisation/preprocessing tool for raw
   counts, with explicit metadata about the expected expression scale.
6. Add retry/timeout/queue handling around Bifrost and record server/model
   provenance (llama.cpp version, model hash) in `result.json`.
7. Wire the tools into the local Galaxy instance and run a history-level
   end-to-end test (upload -> prepare -> predict -> inspect outputs).

## License / provenance

The Galaxy XML and wrapper scripts are prototype integration code. CellGemma
model weights and the upstream inference logic live under
`/home/bioarmbox/models/cellgemma` and retain their original terms. This
repository does not redistribute model weights.
