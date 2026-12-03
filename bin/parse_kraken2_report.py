#!/usr/bin/env python3
"""Parse a Kraken2 report into a species call and contamination flag."""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

RANK_SPECIES = "S"

MAP_FIELDS = (
    "amrfinder_organism",
    "mlst_scheme",
    "serotyper",
    "cgmlst_scheme",
)
# Typing tools are species-exact; AMRFinder/mlst may fall back to genus.
GENUS_FALLBACK_FIELDS = ("amrfinder_organism", "mlst_scheme")
EMPTY_ROW = {field: "" for field in MAP_FIELDS}

# AMRFinderPlus 4.2.7 / database 2026-10-29.1 `amrfinder --list_organisms`
# (taxgroup.tsv). Keep in sync with assets/amrfinder_organisms.txt.
AMRFINDER_ORGANISMS = frozenset(
    {
        "Acinetobacter_baumannii",
        "Bordetella_pertussis",
        "Burkholderia_cepacia",
        "Burkholderia_mallei",
        "Burkholderia_pseudomallei",
        "Campylobacter",
        "Citrobacter_freundii",
        "Clostridioides_difficile",
        "Corynebacterium_diphtheriae",
        "Enterobacter_asburiae",
        "Enterobacter_cloacae",
        "Enterococcus_faecalis",
        "Enterococcus_faecium",
        "Escherichia",
        "Haemophilus_influenzae",
        "Helicobacter_pylori",
        "Klebsiella_oxytoca",
        "Klebsiella_pneumoniae",
        "Neisseria_gonorrhoeae",
        "Neisseria_meningitidis",
        "Pseudomonas_aeruginosa",
        "Salmonella",
        "Serratia_marcescens",
        "Staphylococcus_aureus",
        "Staphylococcus_epidermidis",
        "Staphylococcus_pseudintermedius",
        "Streptococcus_agalactiae",
        "Streptococcus_pneumoniae",
        "Streptococcus_pyogenes",
        "Vibrio_cholerae",
        "Vibrio_parahaemolyticus",
        "Vibrio_vulnificus",
    }
)


def load_amrfinder_organisms(path: Path) -> frozenset[str]:
    """Load `--organism` names from a comment-tolerant one-name-per-line file."""
    organisms: set[str] = set()
    if not path or not path.exists():
        return frozenset()
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        organisms.add(line)
    return frozenset(organisms)


def supported_amrfinder_organism(name: str) -> str:
    """Return name if AMRFinderPlus accepts it as --organism, else empty."""
    value = (name or "").strip()
    return value if value in AMRFINDER_ORGANISMS else ""


def norm_species(name: str) -> str:
    value = re.sub(r"\s+", " ", (name or "").strip())
    return value


def load_species_map(path: Path) -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    if not path or not path.exists():
        return mapping
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            key = norm_species(row.get("species") or "").lower()
            if not key or key.startswith("#"):
                continue
            mapped = {field: (row.get(field) or "").strip() for field in MAP_FIELDS}
            mapped["amrfinder_organism"] = supported_amrfinder_organism(mapped["amrfinder_organism"])
            mapping[key] = mapped
    return mapping


def parse_report(path: Path) -> tuple[str, float, float]:
    """Return (top_species, top_fraction, secondary_fraction).

    Fractions are Kraken2 report percentages / 100. Unclassified (U) is ignored
    when ranking classified species; the top species fraction is the S-rank
    percentage of all reads (Kraken2 column 1).
    """
    species_rows: list[tuple[float, str]] = []
    if not path.exists() or path.stat().st_size == 0:
        return "", 0.0, 0.0
    with path.open() as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                parts = line.split()
            if len(parts) < 6:
                continue
            try:
                pct = float(parts[0])
            except ValueError:
                continue
            rank = parts[3].strip()
            name = parts[-1].strip()
            if rank == RANK_SPECIES:
                species_rows.append((pct / 100.0, name))
    species_rows.sort(key=lambda item: item[0], reverse=True)
    if not species_rows:
        return "", 0.0, 0.0
    top_frac, top_name = species_rows[0]
    second = species_rows[1][0] if len(species_rows) > 1 else 0.0
    return top_name, top_frac, second


def lookup(mapping: dict[str, dict[str, str]], species: str) -> dict[str, str]:
    key = norm_species(species).lower()
    if key in mapping:
        result = dict(mapping[key])
    else:
        result = dict(EMPTY_ROW)
        genus = key.split(" ")[0] if key else ""
        if genus:
            for mapped, row in mapping.items():
                if mapped.split(" ")[0] == genus:
                    for field in GENUS_FALLBACK_FIELDS:
                        result[field] = row.get(field) or ""
                    break
    result["amrfinder_organism"] = supported_amrfinder_organism(result.get("amrfinder_organism", ""))
    return result


def contamination_flag(
    top_fraction: float,
    secondary_fraction: float,
    min_species_fraction: float,
    max_secondary_fraction: float,
    user_species: str,
    kraken_species: str,
) -> str:
    if top_fraction < min_species_fraction:
        return "true"
    if secondary_fraction > max_secondary_fraction:
        return "true"
    if user_species and kraken_species:
        if norm_species(user_species).lower() != norm_species(kraken_species).lower():
            return "true"
    return "false"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--user-species", default="")
    parser.add_argument("--species-map", type=Path, required=True)
    parser.add_argument("--min-species-fraction", type=float, default=0.90)
    parser.add_argument("--max-secondary-fraction", type=float, default=0.10)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)

    kraken_species, top_frac, second_frac = parse_report(args.report)
    user_species = norm_species(args.user_species)
    species = user_species or kraken_species
    mapping = load_species_map(args.species_map)
    mapped = lookup(mapping, species)
    flag = contamination_flag(
        top_frac,
        second_frac,
        args.min_species_fraction,
        args.max_secondary_fraction,
        user_species,
        kraken_species,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "sample",
                "species",
                "species_source",
                "kraken_species",
                "species_fraction",
                "secondary_fraction",
                "contamination_flag",
                "amrfinder_organism",
                "mlst_scheme",
                "serotyper",
                "cgmlst_scheme",
            ]
        )
        writer.writerow(
            [
                args.sample,
                species,
                "user" if user_species else "kraken2",
                kraken_species,
                f"{top_frac:.6f}" if kraken_species else "",
                f"{second_frac:.6f}" if kraken_species else "",
                flag,
                mapped["amrfinder_organism"],
                mapped["mlst_scheme"],
                mapped["serotyper"],
                mapped["cgmlst_scheme"],
            ]
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
