"""Shared provenance helpers for workflow entry points (thin re-export of genepi)."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genepi.tsvio import checkpoint as _checkpoint, sha256_file as digest  # noqa: E402,F401


def existing_file(value: str) -> Path:
    path = Path(value)
    if not path.is_file(): raise argparse.ArgumentTypeError(f"file not found: {value}")
    return path


def checkpoint(stage: str, output: Path, inputs: list[Path], parameters: dict) -> None:
    _checkpoint(stage, output, inputs, parameters)
