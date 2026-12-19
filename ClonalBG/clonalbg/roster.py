"""Unified sample-group roster reader supporting 2-column and 3-column TSVs."""

from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class RosterEntry:
    sample: str
    group: str
    role: str


def open_text(path: Path):
    opener = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def read_roster(path: Path) -> list[RosterEntry]:
    """Read `sample_id, group_id` or `sample, mother_group, role` into RosterEntry records."""
    entries: list[RosterEntry] = []
    seen: set[str] = set()
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}: duplicate column names in sample roster")

        if "sample" in fields:
            sample_col = "sample"
        elif "sample_id" in fields:
            sample_col = "sample_id"
        else:
            raise ValueError(f"{path}: expected 'sample_id' or 'sample' column")

        if "mother_group" in fields:
            group_col = "mother_group"
        elif "group_id" in fields:
            group_col = "group_id"
        else:
            raise ValueError(f"{path}: expected 'group_id' or 'mother_group' column")

        role_col = "role" if "role" in fields else None
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of fields")
            name = (row[sample_col] or "").strip()
            group = (row[group_col] or "").strip()
            role = (row[role_col] or "").strip() if role_col else "derived"
            if not name or name == "." or name in seen:
                raise ValueError(f"{path}:{reader.line_num}: invalid or duplicate sample {name!r}")
            if role not in {"derived", "control"}:
                raise ValueError(f"{path}:{reader.line_num}: role must be 'derived' or 'control', got {role!r}")
            if role == "derived" and group in {"", ".", "NA"}:
                raise ValueError(f"{path}:{reader.line_num}: missing group_id for derived sample {name!r}")
            seen.add(name)
            entries.append(RosterEntry(sample=name, group=group if role == "derived" else ".", role=role))
    if not any(e.role == "derived" for e in entries):
        raise ValueError(f"{path}: no derived samples found in roster")
    return entries


def derived_groups(path: Path) -> dict[str, str]:
    """Return mapping {sample_id: group_id} for all derived samples."""
    return {e.sample: e.group for e in read_roster(path) if e.role == "derived"}
