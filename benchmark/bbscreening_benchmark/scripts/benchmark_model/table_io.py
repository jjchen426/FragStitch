"""Read scientific tables retained as plain text or lossless gzip."""
from __future__ import annotations

import csv
from datetime import datetime
import gzip
from pathlib import Path
from zoneinfo import ZoneInfo


_TEXT_SUFFIXES = {".csv", ".tsv", ".json", ".jsonl", ".ndjson"}


def data_path(path: str | Path) -> Path:
    """Use an existing original, or its gzip replacement after archival."""
    path = Path(path)
    if path.suffix.lower() in _TEXT_SUFFIXES and not path.is_file():
        compressed = path.with_name(path.name + ".gz")
        if compressed.is_file():
            return compressed
    return path


def open_text(path: str | Path, *, encoding="utf-8", newline=None):
    """Open a table for streaming text reads without materializing an original."""
    path = data_path(path)
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding=encoding, newline=newline)
    return path.open("r", encoding=encoding, newline=newline)


def read_text(path: str | Path, *, encoding="utf-8") -> str:
    with open_text(path, encoding=encoding) as handle:
        return handle.read()


def timestamp(timezone=None, *, timespec="seconds"):
    """ISO timestamp to seconds in the requested zone or the host's local zone."""
    now = datetime.now(ZoneInfo(timezone)) if timezone else datetime.now().astimezone()
    return now.isoformat(timespec=timespec)


def read_csv(path):
    with open_text(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fields=None, *, lineterminator="\n"):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]), lineterminator=lineterminator)
        writer.writeheader()
        writer.writerows(rows)
