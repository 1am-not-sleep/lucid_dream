from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable

from .models import DesignRecord

REQUIRED_COLUMNS = ["id", "chainA", "chainB", "cysA", "cysB"]


def _parse_scalar(raw: str):
    value = raw.strip()
    if value == "":
        return ""
    if value.lower() in {"true", "false"}:
        return value.lower() == "true"
    try:
        if "." in value:
            return float(value)
        return int(value)
    except ValueError:
        return value


def _minimal_yaml_load(text: str) -> dict:
    root: dict = {}
    stack: list[tuple[int, dict]] = [(-1, root)]

    for raw_line in text.splitlines():
        line = raw_line.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        key, _, value = line.strip().partition(":")
        value = value.strip()

        while stack and indent <= stack[-1][0]:
            stack.pop()
        current = stack[-1][1]

        if value == "":
            child: dict = {}
            current[key] = child
            stack.append((indent, child))
        else:
            current[key] = _parse_scalar(value)
    return root


def load_config(config_path: str | Path) -> dict:
    text = Path(config_path).read_text(encoding="utf-8")
    try:
        import yaml  # type: ignore

        return yaml.safe_load(text)
    except ModuleNotFoundError:
        return _minimal_yaml_load(text)


def read_designs(input_csv: str | Path) -> list[DesignRecord]:
    with Path(input_csv).open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("Input CSV is empty or malformed.")
        missing = [c for c in REQUIRED_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"Missing required columns: {missing}")

        designs: list[DesignRecord] = []
        for row in reader:
            designs.append(
                DesignRecord(
                    id=row["id"],
                    chainA=row["chainA"],
                    chainB=row["chainB"],
                    cysA=int(row["cysA"]),
                    cysB=int(row["cysB"]),
                    optional_linker=row.get("optional_linker", ""),
                    optional_notes=row.get("optional_notes", ""),
                )
            )
    return designs


def write_csv(output_path: str | Path, fieldnames: list[str], rows: Iterable[dict]) -> None:
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
