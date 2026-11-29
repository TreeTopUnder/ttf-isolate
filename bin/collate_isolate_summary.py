#!/usr/bin/env python3
"""Collate per-tool isolate metrics into results/isolate_summary.tsv."""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

SUMMARY_COLUMNS = [
    "sample",
    "species",
    "species_fraction",
    "contamination_flag",
    "n_contigs",
    "total_length",
    "n50",
    "gc",
    "checkm2_completeness",
    "checkm2_contamination",
    "mlst_scheme",
    "st",
    "alleles",
    "serotype",
    "cgmlst_completeness",
]

NA = "NA"
PRIMARY_TOOLS = ("lissero", "sistr", "seqsero2", "ectyper", "kleborate")


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as handle:
        sample = handle.read(2048)
        handle.seek(0)
        dialect = csv.excel_tab
        if "\t" not in sample and "," in sample:
            dialect = csv.excel
        reader = csv.DictReader(handle, dialect=dialect)
        if reader.fieldnames is None:
            return []
        rows = []
        for row in reader:
            rows.append({(k or "").strip(): (v or "").strip() for k, v in row.items()})
        return rows


def first_existing(row: dict[str, str], keys: list[str]) -> str:
    lowered = {k.lower(): v for k, v in row.items()}
    for key in keys:
        if key.lower() in lowered and lowered[key.lower()] != "":
            return lowered[key.lower()]
    return ""


def parse_quast(path: Path) -> dict[str, str]:
    """QUAST report.tsv is metric rows x assembly columns, or already transposed."""
    if not path.exists() or path.stat().st_size == 0:
        return {}
    text = path.read_text()
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return {}
    header = lines[0].split("\t")
    metrics: dict[str, str] = {}
    # Standard QUAST report.tsv: first column is metric name.
    if header[0].lower() in {"assembly", ""} or "contig" in header[0].lower() or header[0].startswith("#"):
        for line in lines[1:]:
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            metrics[parts[0].strip()] = parts[1].strip()
    else:
        # Transposed: header is metrics, one data row.
        if len(lines) >= 2:
            values = lines[1].split("\t")
            for key, value in zip(header, values):
                metrics[key.strip()] = value.strip()

    def grab(*names: str) -> str:
        for name in names:
            if name in metrics:
                return metrics[name]
            for key, value in metrics.items():
                if key.lower() == name.lower():
                    return value
        return ""

    return {
        "n_contigs": grab("# contigs", "# contigs (>= 0 bp)", "n_contigs"),
        "total_length": grab("Total length", "Total length (>= 0 bp)", "total_length"),
        "n50": grab("N50", "n50"),
        "gc": grab("GC (%)", "GC", "gc"),
    }


def parse_mlst(path: Path, sample: str) -> dict[str, str]:
    rows = read_tsv(path)
    if not rows:
        # mlst TSV often has no header: FILE SCHEME ST ALLELE...
        text = path.read_text().strip() if path.exists() else ""
        if not text:
            return {"mlst_scheme": "", "st": "", "alleles": ""}
        parts = text.splitlines()[0].split("\t")
        if len(parts) >= 3:
            alleles = []
            for item in parts[3:]:
                alleles.append(item)
            return {
                "mlst_scheme": parts[1],
                "st": parts[2],
                "alleles": ";".join(alleles),
            }
        return {"mlst_scheme": "", "st": "", "alleles": ""}
    row = rows[0]
    scheme = first_existing(row, ["mlst_scheme", "scheme", "SCHEME"])
    st = first_existing(row, ["st", "ST"])
    alleles = first_existing(row, ["alleles", "ALLELES"])
    if not alleles:
        skip = {"sample", "file", "filename", "scheme", "mlst_scheme", "st", "st"}
        extras = []
        for key, value in row.items():
            if key.lower() in skip or key.lower().startswith("file"):
                continue
            if value:
                extras.append(f"{key}:{value}" if key else value)
        alleles = ";".join(extras)
    if not scheme and not st:
        # Headerless parsed as DictReader using first row as header — fall back.
        text = path.read_text().strip()
        parts = text.splitlines()[0].split("\t")
        if len(parts) >= 3 and parts[0].endswith((".fa", ".fasta", ".fna", ".tsv")) or True:
            if re.search(r"\.f(n)?a(sta)?$", parts[0]) or parts[0] == sample or sample in parts[0]:
                return {
                    "mlst_scheme": parts[1] if len(parts) > 1 else "",
                    "st": parts[2] if len(parts) > 2 else "",
                    "alleles": ";".join(parts[3:]),
                }
    return {"mlst_scheme": scheme, "st": st, "alleles": alleles}


def parse_checkm2(path: Path) -> dict[str, dict[str, str]]:
    rows = read_tsv(path)
    by_sample: dict[str, dict[str, str]] = {}
    for row in rows:
        name = first_existing(row, ["Name", "name", "Bin Id", "sample"])
        if not name:
            continue
        sample = Path(name).stem
        by_sample[sample] = {
            "checkm2_completeness": first_existing(row, ["Completeness", "completeness"]),
            "checkm2_contamination": first_existing(row, ["Contamination", "contamination"]),
        }
    return by_sample


def index_by_sample(paths: list[Path], key: str = "sample") -> dict[str, Path]:
    indexed: dict[str, Path] = {}
    for path in paths:
        if not path or str(path) in {"", ".", "null"}:
            continue
        stem = path.name
        sample = stem
        for suffix in (
            ".species.tsv",
            ".quast.tsv",
            ".tsv",
            ".txt",
        ):
            if sample.endswith(suffix):
                sample = sample[: -len(suffix)]
                break
        indexed[sample] = path
        rows = read_tsv(path)
        if rows and key in rows[0]:
            indexed[rows[0][key]] = path
    return indexed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", nargs="*", default=[], type=Path)
    parser.add_argument("--quast", nargs="*", default=[], type=Path)
    parser.add_argument("--checkm2", type=Path, default=None)
    parser.add_argument("--mlst", nargs="*", default=[], type=Path)
    parser.add_argument("--serotype", type=Path, default=None)
    parser.add_argument("--cgmlst-summary", type=Path, default=None)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)

    species_files = [p for p in args.species if p.exists()]
    quast_files = [p for p in args.quast if p.exists()]
    mlst_files = [p for p in args.mlst if p.exists()]
    species_index = index_by_sample(species_files)
    quast_index = {p.name.replace(".tsv", ""): p for p in quast_files}
    # QUAST prefix is sample id
    for path in quast_files:
        quast_index[path.stem] = path
    mlst_index = {p.stem: p for p in mlst_files}
    checkm2 = parse_checkm2(args.checkm2) if args.checkm2 and args.checkm2.is_file() else {}

    serotype_by_sample: dict[str, list[dict[str, str]]] = {}
    if args.serotype and args.serotype.exists():
        for srow in read_tsv(args.serotype):
            sample_id = srow.get("sample") or ""
            if sample_id:
                serotype_by_sample.setdefault(sample_id, []).append(srow)
    cgmlst_by_sample: dict[str, str] = {}
    if args.cgmlst_summary and args.cgmlst_summary.exists():
        for crow in read_tsv(args.cgmlst_summary):
            sample_id = crow.get("sample") or ""
            completeness = crow.get("cgmlst_completeness") or ""
            if sample_id and sample_id not in cgmlst_by_sample:
                cgmlst_by_sample[sample_id] = completeness

    samples = sorted(
        set(species_index) | set(quast_index) | set(mlst_index) | set(checkm2) | set(serotype_by_sample) | set(cgmlst_by_sample)
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample in samples:
            row = {col: "" for col in SUMMARY_COLUMNS}
            row["sample"] = sample
            row["serotype"] = NA
            row["cgmlst_completeness"] = NA
            row["checkm2_completeness"] = NA
            row["checkm2_contamination"] = NA
            species_path = species_index.get(sample)
            if species_path:
                species_rows = read_tsv(species_path)
                if species_rows:
                    srow = species_rows[0]
                    row["sample"] = srow.get("sample") or sample
                    row["species"] = srow.get("species") or ""
                    row["species_fraction"] = srow.get("species_fraction") or ""
                    row["contamination_flag"] = srow.get("contamination_flag") or ""
                    if not row.get("mlst_scheme"):
                        row["mlst_scheme"] = srow.get("mlst_scheme") or ""
            quast_path = quast_index.get(sample)
            if quast_path:
                row.update({k: v for k, v in parse_quast(quast_path).items() if v})
            if sample in checkm2:
                for key, value in checkm2[sample].items():
                    if value:
                        row[key] = value
            mlst_path = mlst_index.get(sample)
            if mlst_path:
                mlst = parse_mlst(mlst_path, sample)
                if mlst.get("mlst_scheme"):
                    row["mlst_scheme"] = mlst["mlst_scheme"]
                row["st"] = mlst.get("st") or ""
                row["alleles"] = mlst.get("alleles") or ""
            tool_rows = serotype_by_sample.get(sample, [])
            chosen = ""
            if tool_rows:
                ranked = sorted(
                    tool_rows,
                    key=lambda item: PRIMARY_TOOLS.index(item.get("tool") or "") if (item.get("tool") or "") in PRIMARY_TOOLS else 99,
                )
                for item in ranked:
                    value = (item.get("serotype") or "").strip()
                    if value and value != NA:
                        chosen = value
                        break
            row["serotype"] = chosen or NA
            if sample in cgmlst_by_sample and cgmlst_by_sample[sample]:
                row["cgmlst_completeness"] = cgmlst_by_sample[sample]
            writer.writerow(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
