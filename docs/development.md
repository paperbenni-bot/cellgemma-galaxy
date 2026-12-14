# Development environment

The Python tooling for this repository is managed with
[`uv`](https://docs.astral.sh/uv/). Use `uv` for every development command;
do not use `pip`, `conda`, or a hand-made virtualenv.

## Setup

```bash
uv sync
```

`uv sync` creates `.venv/` from `uv.lock` and installs the project
dependencies plus the `dev` dependency group (ruff, ty, and RDKit).

## Quality checks

Run these before committing any Python change:

```bash
uv sync
uv run ruff check
uv run ruff format --check
uv run ty check
```

The same commands run in CI (`.github/workflows/python-quality.yml`) with
`uv sync --frozen`, so `uv.lock` must be committed whenever dependencies
change.

`just check` runs the sync, lint, format-check, and type-check sequence
locally. Other shortcuts:

```bash
just sync     # uv sync
just lint     # uv run ruff check
just type     # uv run ty check
just format   # uv run ruff format --check
just test     # live standalone integration suite
```

The recipes are defined in the repository root `justfile`.

## Configuration

* `pyproject.toml` contains the project metadata, dependency groups, and the
  ruff/ty configuration.
* `typings/run_inference.pyi` is a portable, minimal stub for CellGemma's
  external `run_inference.py`. The real module lives outside this repository
  and imports torch/transformers/safetensors, which are deliberately **not**
  development dependencies. `[tool.ty.environment] extra-paths` points ty at
  the repo-relative `typings/` directory.
* RDKit is optional at runtime: `scripts/predict.py` falls back to the input
  SMILES if it cannot be imported. A uv-installable Linux aarch64 wheel exists
  (verified with `rdkit==2026.9.3` on CPython 3.12), so it is listed as an
  optional project dependency and included in the `dev` group for type
  checking. The lazy-import fallback remains in place for runtime environments
  without RDKit.
* `scipy` is declared because `tests/make_test_anndata.py` imports
  `scipy.sparse` directly; `anndata` would install it transitively as well.

## Galaxy runtime is an intentional exception

The Galaxy XML wrappers deliberately run with the CellGemma runtime virtualenv:

```text
/home/bioarmbox/models/cellgemma/.venv/bin/python
```

They also use local model/decoder paths under
`/home/bioarmbox/models/cellgemma`, including the external
`run_inference.py`. Those paths are local-only and are **not** part of the uv
development environment. Do not move the runtime into the project `.venv` and
do not add torch to the development dependencies; the Galaxy wrapper is a
local prototype, not a portable package. See `README.md` for the runtime
prerequisites and the standalone test script.

The development environment exists only for linting, type checking, and
fixture/test-helper work. Running the end-to-end pipeline still requires the
CellGemma venv and the live Bifrost/llama.cpp services.
