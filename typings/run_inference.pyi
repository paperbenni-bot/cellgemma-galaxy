"""Minimal type stub for CellGemma's external ``run_inference`` module.

The real module lives outside this repository (normally
``/home/bioarmbox/models/cellgemma/run_inference.py``) and imports torch,
transformers and safetensors.  Only the API used by ``scripts/predict.py`` is
declared here, so ``ty`` can check the Galaxy wrapper without pulling the
heavyweight model runtime into the development environment.
"""

from pathlib import Path
from typing import Literal, TypedDict, overload

import numpy as np
import numpy.typing as npt

MODEL_DIR: Path

class ExpressionDecoder:
    """Opaque handle to the Stage-2 torch decoder."""

    def __call__(
        self,
        features: npt.NDArray[np.float32],
        control_expression: npt.NDArray[np.float32],
    ) -> npt.NDArray[np.float32]: ...

class GeneChange(TypedDict):
    gene: str
    log_fold_change: float

@overload
def load_local_json(filename: Literal["kg_sentences.json"]) -> dict[str, str]: ...
@overload
def load_local_json(filename: str) -> dict[str, object]: ...
def load_decoder(name: str) -> tuple[ExpressionDecoder, dict[str, float]]: ...
def build_prompt(
    perturbation_text: str,
    gene_names: list[str],
    ctrl_expr: npt.NDArray[np.float32],
    baseline: npt.NDArray[np.float32],
) -> str: ...
def reconstruct_expression(
    response_text: str,
    gene_names: list[str],
    ctrl_expr: npt.NDArray[np.float32],
    baseline: npt.NDArray[np.float32],
    decoder: ExpressionDecoder,
) -> tuple[
    npt.NDArray[np.float32],
    npt.NDArray[np.float32],
    list[str],
    list[str],
]: ...
def top_changes(
    lfc: npt.NDArray[np.float32],
    genes: list[str],
    control: npt.NDArray[np.float32],
    n: int = 15,
) -> tuple[list[GeneChange], list[GeneChange]]: ...
