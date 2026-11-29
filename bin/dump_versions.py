#!/usr/bin/env python3
"""Turn Nextflow topic version tuples into software_versions.yml."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topic", type=Path, required=True)
    parser.add_argument("--workflow-name", required=True)
    parser.add_argument("--workflow-version", required=True)
    parser.add_argument("--nextflow-version", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)

    grouped: dict[str, dict[str, str]] = {}
    if args.topic.exists() and args.topic.stat().st_size:
        for line in args.topic.read_text().splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            process, tool, version = parts[0].strip(), parts[1].strip(), parts[2].strip()
            grouped.setdefault(process, {})[tool] = version

    grouped.setdefault("Workflow", {})
    grouped["Workflow"][args.workflow_name] = args.workflow_version
    grouped["Workflow"]["nextflow"] = args.nextflow_version

    lines: list[str] = []
    for process in sorted(grouped):
        lines.append(f"{process}:")
        for tool, version in sorted(grouped[process].items()):
            lines.append(f"    {tool}: {version}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
