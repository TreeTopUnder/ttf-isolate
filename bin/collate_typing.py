#!/usr/bin/env python3
"""Collate serotype and cgMLST tool outputs into tidy long-format TSVs."""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

NA = "NA"

SEROTYPE_COLUMNS = [
    "sample",
    "species",
    "tool",
    "serotype",
    "antigen_profile",
    "qc",
    "virulence",
    "notes",
]
ALLELE_COLUMNS = ["sample", "scheme", "locus", "allele"]
CGMLST_SUMMARY_COLUMNS = [
    "sample",
    "scheme",
    "n_loci",
    "n_exact",
    "n_inferred",
    "n_missing",
    "cgmlst_completeness",
]
PRIMARY_TOOLS = ("lissero", "sistr", "seqsero2", "ectyper", "kleborate")
CGMLST_CODES_MISSING = (
    "LNF",
    "PLOT3",
    "PLOT5",
    "NIPH",
    "NIPHEM",
    "ALM",
    "ASM",
    "PAMA",
    "LOTSC",
    "NIMA",
    "NIMAS",
    "PLOT",
)
SAMPLE_SUFFIXES = (
    ".species.tsv",
    "_results_alleles.tsv",
    "_results_statistics.tsv",
    "_result.tsv",
    ".results.txt",
    ".species.txt",
    ".tsv",
    ".tab",
    ".txt",
    ".fa",
    ".fasta",
    ".fna",
    ".gz",
)


def na(value: str | None) -> str:
    text = (value or "").strip()
    return text if text else NA


def read_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.exists() or path.stat().st_size == 0:
        return [], []
    text = path.read_text(errors="replace")
    if not text.strip():
        return [], []
    dialect = csv.excel_tab
    sample = text[:2048]
    if "\t" not in sample and "," in sample:
        dialect = csv.excel
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, dialect=dialect)
        if not reader.fieldnames:
            return [], []
        headers = [(name or "").strip() for name in reader.fieldnames]
        rows = []
        for raw in reader:
            row = {}
            for key, value in raw.items():
                row[(key or "").strip()] = (value or "").strip()
            rows.append(row)
        return headers, rows


def col(row: dict[str, str], *names: str) -> str:
    lowered = {k.lower(): v for k, v in row.items()}
    for name in names:
        if name.lower() in lowered and lowered[name.lower()] != "":
            return lowered[name.lower()]
    return ""


def sample_from_name(path: Path) -> str:
    name = path.name
    changed = True
    while changed:
        changed = False
        for suffix in SAMPLE_SUFFIXES:
            if name.endswith(suffix) and name != suffix.lstrip("."):
                name = name[: -len(suffix)]
                changed = True
                break
    return name


def is_placeholder(path: Path) -> bool:
    name = path.name.lower()
    return name in {".keep", "keep", "null", "empty"} or name.startswith(".")


def serotype_row(
    sample: str,
    species: str,
    tool: str,
    serotype: str = "",
    antigen: str = "",
    qc: str = "",
    virulence: str = "",
    notes: str = "",
) -> dict[str, str]:
    return {
        "sample": sample,
        "species": na(species),
        "tool": na(tool),
        "serotype": na(serotype),
        "antigen_profile": na(antigen),
        "qc": na(qc),
        "virulence": na(virulence),
        "notes": na(notes),
    }


def parse_lissero(path: Path, sample: str, species: str) -> list[dict[str, str]]:
    headers, rows = read_table(path)
    if not rows:
        return [serotype_row(sample, species, "lissero")]
    row = rows[0]
    notes = col(row, "COMMENT", "comment")
    return [
        serotype_row(
            sample,
            species,
            "lissero",
            serotype=col(row, "SEROTYPE", "serotype", "SEROGROUP"),
            antigen="",
            qc="",
            virulence="",
            notes=notes,
        )
    ]


def parse_sistr(path: Path, sample: str, species: str) -> list[dict[str, str]]:
    _headers, rows = read_table(path)
    if not rows:
        return [serotype_row(sample, species, "sistr")]
    row = rows[0]
    antigen = col(row, "serogroup", "o-antigen", "O-antigen")
    h1 = col(row, "h1", "H1")
    h2 = col(row, "h2", "H2")
    if h1 or h2:
        antigen = ":".join(part for part in (antigen, h1, h2) if part) or antigen
    return [
        serotype_row(
            sample,
            species,
            "sistr",
            serotype=col(row, "serovar", "serovar_antigen", "serovar_cgmlst"),
            antigen=antigen,
            qc=col(row, "qc_status", "qc"),
            notes=col(row, "qc_messages"),
        )
    ]


def parse_seqsero2(path: Path, sample: str, species: str) -> list[dict[str, str]]:
    _headers, rows = read_table(path)
    if not rows:
        return [serotype_row(sample, species, "seqsero2")]
    row = rows[0]
    return [
        serotype_row(
            sample,
            species,
            "seqsero2",
            serotype=col(row, "Predicted serotype", "predicted serotype", "serotype"),
            antigen=col(row, "Predicted antigenic profile", "predicted antigenic profile"),
            qc=col(row, "Note", "qc", "QC"),
            notes=col(row, "Output directory", "Comment"),
        )
    ]


def parse_ectyper(path: Path, sample: str, species: str) -> list[dict[str, str]]:
    _headers, rows = read_table(path)
    if not rows:
        return [serotype_row(sample, species, "ectyper")]
    row = rows[0]
    o_type = col(row, "O-type", "O_type", "Otype")
    h_type = col(row, "H-type", "H_type", "Htype")
    antigen = ":".join(part for part in (o_type, h_type) if part)
    return [
        serotype_row(
            sample,
            species,
            "ectyper",
            serotype=col(row, "Serotype", "serotype"),
            antigen=antigen,
            qc=col(row, "QC", "qc"),
            notes=col(row, "Warnings", "warnings"),
        )
    ]


def parse_kleborate(path: Path, sample: str, species: str) -> list[dict[str, str]]:
    _headers, rows = read_table(path)
    if not rows:
        return [serotype_row(sample, species, "kleborate")]
    row = rows[0]
    k_locus = col(row, "K_locus", "K locus", "k_locus")
    o_locus = col(row, "O_locus", "O locus", "o_locus")
    serotype = "/".join(part for part in (k_locus, o_locus) if part)
    notes_parts = []
    for key in ("K_locus_confidence", "O_locus_confidence", "ST", "species"):
        value = col(row, key)
        if value:
            notes_parts.append(f"{key}={value}")
    return [
        serotype_row(
            sample,
            species,
            "kleborate",
            serotype=serotype,
            antigen=serotype,
            qc=col(row, "K_locus_confidence", "O_locus_confidence"),
            virulence=col(row, "virulence_score", "Virulence_score"),
            notes=";".join(notes_parts),
        )
    ]


def sniff_tsv_tool(headers: list[str]) -> str:
    lowered = {h.lower() for h in headers}
    if "prs" in lowered or "lmo0737" in lowered or "orf2110" in lowered:
        return "lissero"
    if "o-type" in lowered or "h-type" in lowered or "o_type" in lowered:
        return "ectyper"
    if any("predicted serotype" in h.lower() for h in headers):
        return "seqsero2"
    if "serovar" in lowered or "cgmlst_st" in lowered:
        return "sistr"
    if "k_locus" in lowered or "o_locus" in lowered:
        return "kleborate"
    if "serotype" in lowered:
        return "lissero"
    return ""


def classify_optional(path: Path) -> str:
    name = path.name
    lower = name.lower()
    if is_placeholder(path):
        return ""
    if lower.endswith("_results_alleles.tsv"):
        return "cgmlst_alleles"
    if lower.endswith("_results_statistics.tsv"):
        return "cgmlst_stats"
    if lower.endswith("_result.tsv"):
        return "seqsero2"
    if lower.endswith(".results.txt"):
        return "kleborate"
    if lower.endswith(".tab"):
        return "sistr"
    if lower.endswith(".tsv"):
        headers, _rows = read_table(path)
        return sniff_tsv_tool(headers) or "unknown_tsv"
    return ""


def scheme_from_filename(path: Path, kind: str) -> str:
    name = path.name
    if kind == "cgmlst_alleles" and name.endswith("_results_alleles.tsv"):
        return name[: -len("_results_alleles.tsv")]
    if kind == "cgmlst_stats" and name.endswith("_results_statistics.tsv"):
        return name[: -len("_results_statistics.tsv")]
    return NA


def genome_to_sample(value: str) -> str:
    name = Path(value).name
    for suffix in (".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def is_inferred(allele: str) -> bool:
    return allele.upper().startswith("INF")


def is_exact(allele: str) -> bool:
    return bool(re.fullmatch(r"[0-9]+", allele or ""))


def is_missing(allele: str) -> bool:
    if not allele or allele == NA:
        return True
    upper = allele.upper()
    if is_exact(allele) or is_inferred(allele):
        return False
    return upper.split("-")[0] in CGMLST_CODES_MISSING or upper in CGMLST_CODES_MISSING


def parse_cgmlst_alleles(path: Path, scheme: str) -> list[dict[str, str]]:
    headers, rows = read_table(path)
    if not headers or not rows:
        return []
    loci = [h for h in headers if h and h.lower() not in {"file", "genome", "sample"}]
    out = []
    for row in rows:
        sample = genome_to_sample(col(row, "FILE", "file", "Genome", "sample") or sample_from_name(path))
        for locus in loci:
            out.append(
                {
                    "sample": sample,
                    "scheme": scheme or NA,
                    "locus": locus,
                    "allele": na(row.get(locus, "")),
                }
            )
    return out


def parse_cgmlst_stats(path: Path, scheme: str) -> list[dict[str, str]]:
    headers, rows = read_table(path)
    if not rows:
        return []
    out = []
    for row in rows:
        sample = genome_to_sample(col(row, "FILE", "file", "Genome", "sample") or sample_from_name(path))
        exact = col(row, "EXC", "exact")
        inferred = col(row, "INF", "inferred")
        try:
            n_exact = int(float(exact)) if exact else 0
        except ValueError:
            n_exact = 0
        try:
            n_inferred = int(float(inferred)) if inferred else 0
        except ValueError:
            n_inferred = 0
        classified = 0
        for key, value in row.items():
            if key.lower() in {"file", "genome", "sample"}:
                continue
            try:
                classified += int(float(value))
            except (TypeError, ValueError):
                continue
        n_loci = classified
        n_missing = max(n_loci - n_exact - n_inferred, 0)
        completeness = f"{(n_exact + n_inferred) / n_loci:.6f}" if n_loci else NA
        out.append(
            {
                "sample": sample,
                "scheme": scheme or NA,
                "n_loci": str(n_loci) if n_loci else NA,
                "n_exact": str(n_exact) if n_loci else NA,
                "n_inferred": str(n_inferred) if n_loci else NA,
                "n_missing": str(n_missing) if n_loci else NA,
                "cgmlst_completeness": completeness,
            }
        )
    return out


def summary_from_alleles(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_sample: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in rows:
        by_sample.setdefault((row["sample"], row["scheme"]), []).append(row)
    out = []
    for (sample, scheme), alleles in sorted(by_sample.items()):
        n_loci = len(alleles)
        n_exact = sum(1 for row in alleles if is_exact(row["allele"]))
        n_inferred = sum(1 for row in alleles if is_inferred(row["allele"]))
        n_missing = sum(1 for row in alleles if is_missing(row["allele"]))
        completeness = f"{(n_exact + n_inferred) / n_loci:.6f}" if n_loci else NA
        out.append(
            {
                "sample": sample,
                "scheme": scheme,
                "n_loci": str(n_loci) if n_loci else NA,
                "n_exact": str(n_exact),
                "n_inferred": str(n_inferred),
                "n_missing": str(n_missing),
                "cgmlst_completeness": completeness,
            }
        )
    return out


def load_species(paths: list[Path]) -> dict[str, dict[str, str]]:
    samples: dict[str, dict[str, str]] = {}
    for path in paths:
        if not path.exists() or is_placeholder(path):
            continue
        _headers, rows = read_table(path)
        if rows:
            row = rows[0]
            sample = row.get("sample") or sample_from_name(path)
            samples[sample] = {
                "sample": sample,
                "species": row.get("species") or "",
                "serotyper": row.get("serotyper") or "",
                "cgmlst_scheme": row.get("cgmlst_scheme") or "",
            }
        else:
            sample = sample_from_name(path)
            samples[sample] = {"sample": sample, "species": "", "serotyper": "", "cgmlst_scheme": ""}
    return samples


def write_tsv(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: row.get(col, NA) for col in columns})


def existing(paths: list[Path]) -> list[Path]:
    out = []
    for path in paths:
        if path and path.exists() and path.is_file() and not is_placeholder(path):
            out.append(path)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", nargs="*", default=[], type=Path)
    parser.add_argument("--optional", nargs="*", default=[], type=Path)
    parser.add_argument("--serotype-output", required=True, type=Path)
    parser.add_argument("--alleles-output", required=True, type=Path)
    parser.add_argument("--cgmlst-summary-output", required=True, type=Path)
    args = parser.parse_args(argv)

    species_files = existing(args.species)
    samples = load_species(species_files)
    serotype_rows: list[dict[str, str]] = []
    allele_rows: list[dict[str, str]] = []
    stats_rows: list[dict[str, str]] = []

    for path in existing(args.optional):
        kind = classify_optional(path)
        sample_guess = sample_from_name(path)
        species = samples.get(sample_guess, {}).get("species", "")
        if kind == "lissero":
            serotype_rows.extend(parse_lissero(path, sample_guess, species))
        elif kind == "sistr":
            serotype_rows.extend(parse_sistr(path, sample_guess, species))
        elif kind == "seqsero2":
            serotype_rows.extend(parse_seqsero2(path, sample_guess, species))
        elif kind == "ectyper":
            serotype_rows.extend(parse_ectyper(path, sample_guess, species))
        elif kind == "kleborate":
            serotype_rows.extend(parse_kleborate(path, sample_guess, species))
        elif kind == "cgmlst_alleles":
            allele_rows.extend(parse_cgmlst_alleles(path, scheme_from_filename(path, kind)))
        elif kind == "cgmlst_stats":
            stats_rows.extend(parse_cgmlst_stats(path, scheme_from_filename(path, kind)))

    seen_sample_tools = {(row["sample"], row["tool"]) for row in serotype_rows}
    for sample, info in samples.items():
        if not any(s == sample for s, _tool in seen_sample_tools):
            serotype_rows.append(serotype_row(sample, info.get("species", ""), NA))

    serotype_rows.sort(key=lambda row: (row["sample"], PRIMARY_TOOLS.index(row["tool"]) if row["tool"] in PRIMARY_TOOLS else 99, row["tool"]))

    if stats_rows:
        summary_rows = stats_rows
    else:
        summary_rows = summary_from_alleles(allele_rows)
    summary_index = {(row["sample"], row["scheme"]): row for row in summary_rows}
    for sample, info in samples.items():
        scheme = info.get("cgmlst_scheme") or NA
        key = (sample, scheme) if scheme and scheme != NA else None
        if key and key in summary_index:
            continue
        if any(row["sample"] == sample and row["scheme"] != NA for row in summary_rows):
            continue
        summary_rows.append(
            {
                "sample": sample,
                "scheme": scheme if scheme else NA,
                "n_loci": NA,
                "n_exact": NA,
                "n_inferred": NA,
                "n_missing": NA,
                "cgmlst_completeness": NA,
            }
        )
    summary_rows.sort(key=lambda row: (row["sample"], row["scheme"]))
    allele_rows.sort(key=lambda row: (row["sample"], row["scheme"], row["locus"]))

    write_tsv(args.serotype_output, SEROTYPE_COLUMNS, serotype_rows)
    write_tsv(args.alleles_output, ALLELE_COLUMNS, allele_rows)
    write_tsv(args.cgmlst_summary_output, CGMLST_SUMMARY_COLUMNS, summary_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
