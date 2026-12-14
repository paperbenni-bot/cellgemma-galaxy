# Development tasks for the CellGemma Galaxy tools.

set shell := ["bash", "-uc"]

# List available recipes.
default:
    @just --list

# Create/update the uv development environment.
sync:
    uv sync

# Lint Python with ruff.
lint:
    uv run ruff check

# Type-check Python with ty.
type:
    uv run ty check

# Check formatting without modifying files.
format:
    uv run ruff format --check

# Run the standalone integration suite (requires live CellGemma/Bifrost).
test:
    CELLGEMMA_TEST_API=1 ./tests/run_standalone_tests.sh

# Run the full local quality gate.
check: sync lint format type
