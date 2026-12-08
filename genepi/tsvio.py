"""TSV I/O, numeric parsing and provenance checkpoints."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Iterator, Mapping

MISSING = frozenset({"", "na", "nan", ".", "none", "null"})


def fnum(value) -> float | None:
    """Parse a finite float; missing/invalid/non-finite values return None."""
    if value is None:
        return None
    text = str(value).strip()
    if text.lower() in MISSING:
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def _open(path: Path, mode: str):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t", encoding="utf-8", newline="")
    return path.open(mode, encoding="utf-8", newline="")


def read_tsv(path: Path) -> Iterator[dict[str, str]]:
    """Stream rows of a (optionally gzip) tab-separated file as dicts."""
    with _open(path, "r") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path: Path, rows: Iterable[Mapping], fields: list[str]) -> None:
    """Write rows to a (optionally gzip) TSV; extra keys are ignored."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with _open(path, "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def checkpoint(stage: str, output: Path, inputs: list[Path], parameters: dict,
               status: str = "validated", **details) -> dict:
    """Write a JSON provenance record (input hashes, parameters, UTC time)."""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "stage": stage,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "inputs": [{"path": str(p), "sha256": sha256_file(p)} for p in inputs],
        "parameters": parameters,
        "status": status,
    }
    payload.update(details)
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload
