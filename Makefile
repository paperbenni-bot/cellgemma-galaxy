.PHONY: sync lint type check

sync:
	uv sync

lint:
	uv run ruff check

type:
	uv run ty check

check: sync lint type
