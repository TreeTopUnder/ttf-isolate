#!/usr/bin/env python3
"""Add a sample column to a hAMRonization TSV (from input_file_name when needed)."""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if not args.input.exists() or args.input.stat().st_size == 0:
        with args.output.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "input_file_name"])
        return 0

    with args.input.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    if "sample" not in fieldnames:
        fieldnames = ["sample"] + fieldnames
    elif fieldnames[0] != "sample":
        fieldnames = ["sample"] + [name for name in fieldnames if name != "sample"]

    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            sample = (row.get("sample") or "").strip()
            if not sample:
                sample = (row.get("input_file_name") or "").strip()
            row["sample"] = sample
            writer.writerow(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
