"""Bounded HTTP streaming used by public-source audits.

Replaces the ``Meter`` class that was copied into many inline workflows: every
transfer records its sha256 and byte count and fails closed on caps, timeouts,
unexpected redirects, or a short transfer.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import time
import urllib.request
from dataclasses import dataclass, field
from typing import Callable, Iterator

USER_AGENT = "genepi-public-data/0.1"


class CapExceeded(ValueError):
    """Raised when a transfer exceeds its byte or time budget."""


class MeteredReader(io.RawIOBase):
    """Wrap a binary stream, hashing and counting bytes under hard limits."""

    def __init__(self, raw, limit: int, deadline: float | None = None,
                 clock: Callable[[], float] = time.monotonic):
        self.raw, self.limit, self.deadline, self.clock = raw, limit, deadline, clock
        self.n = 0
        self.hasher = hashlib.sha256()

    def readable(self) -> bool:
        return True

    def readinto(self, buffer) -> int:
        if self.deadline is not None and self.clock() > self.deadline:
            raise CapExceeded("stream deadline exceeded")
        chunk = self.raw.read(min(len(buffer), 1 << 20))
        self.n += len(chunk)
        self.hasher.update(chunk)
        if self.n > self.limit:
            raise CapExceeded(f"byte cap exceeded ({self.limit})")
        buffer[:len(chunk)] = chunk
        return len(chunk)

    @property
    def sha256(self) -> str:
        return self.hasher.hexdigest()


@dataclass
class TransferRecord:
    url: str
    http_status: int | None = None
    content_length: int | None = None
    compressed_bytes: int = 0
    sha256: str = ""
    expanded_bytes: int = 0
    extra: dict = field(default_factory=dict)


def open_bounded(url: str, limit: int, timeout: float = 40, deadline_s: float | None = None,
                 opener=urllib.request.urlopen, allow_redirect: bool = False):
    """Open ``url`` and return (response, MeteredReader, TransferRecord)."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT,
                                                   "Accept-Encoding": "identity"})
    response = opener(request, timeout=timeout)
    record = TransferRecord(url=url, http_status=getattr(response, "status", None))
    if not allow_redirect and hasattr(response, "geturl") and response.geturl() != url:
        response.close()
        raise ValueError("unexpected redirect")
    declared = response.headers.get("Content-Length") if hasattr(response, "headers") else None
    if declared:
        record.content_length = int(declared)
        if record.content_length > limit:
            response.close()
            raise CapExceeded("declared size exceeds cap")
    deadline = time.monotonic() + deadline_s if deadline_s else None
    return response, MeteredReader(response, limit, deadline), record


def iter_gzip_lines(meter: MeteredReader, record: TransferRecord, expanded_limit: int,
                    max_line: int = 2 << 20) -> Iterator[str]:
    """Yield decoded lines from a gzip stream under an expanded-size cap."""
    with gzip.GzipFile(fileobj=io.BufferedReader(meter)) as gz:
        while True:
            line = gz.readline(max_line)
            if not line:
                break
            record.expanded_bytes += len(line)
            if len(line) >= max_line or record.expanded_bytes > expanded_limit:
                raise CapExceeded("expanded cap exceeded")
            yield line.decode("utf-8")


def finish(meter: MeteredReader, record: TransferRecord) -> TransferRecord:
    """Finalize hash/byte counts and verify the transfer was complete."""
    record.compressed_bytes, record.sha256 = meter.n, meter.sha256
    if record.content_length is not None and meter.n != record.content_length:
        raise ValueError("incomplete transfer")
    return record
