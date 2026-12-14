# Repository rules for automation agents

## Python quality gate

Before committing **any** Python change, run and fix:

```bash
uv sync
uv run ruff check
uv run ruff format --check
uv run ty check
```

Or run `just check`, which wraps the same sequence. `ruff check`,
`ruff format --check`, and `ty check` must all pass with no errors. Do not bypass
findings by weakening the configuration or adding blanket `# noqa` /
`# ty: ignore` suppressions. A narrow `# ty: ignore[...]` is acceptable only
when a third-party stub makes precision impossible, and it must be justified
in the review/commit message.

Use `uv` exclusively for the development environment. Do not use `pip`,
`conda`, or manual virtualenv creation. Update `uv.lock` with `uv lock` /
`uv sync` whenever dependencies change, and commit the lockfile.

## Galaxy runtime exception

The Galaxy tool XML and wrappers intentionally execute through the CellGemma
runtime virtualenv:

```text
/home/bioarmbox/models/cellgemma/.venv/bin/python
```

The hardcoded CellGemma model, decoder and `run_inference.py` paths are a
documented local integration exception. Do not replace the runtime with the
project `.venv`, do not move model files, and do not add torch to the
development dependencies. Development dependencies exist only for linting,
type checking, and fixture helpers.

## External module types

`typings/run_inference.pyi` is the portable stub for the out-of-repo
`run_inference` module. Keep it repo-relative and limited to the API the
scripts actually use. Configure it through `[tool.ty.environment] extra-paths`
in `pyproject.toml`; do not hardcode machine paths.

RDKit is optional at runtime. Keep the lazy import/fallback in the scripts and
use the uv-installed wheel in the development environment for type checking.

## Scope

Do not edit `README.md` for development-tooling changes; document them in
`docs/development.md` instead.
