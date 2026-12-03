#!/usr/bin/env python3
"""Unit tests for ttf-isolate helper scripts and JSON schemas."""
from __future__ import annotations

import csv
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
sys.path.insert(0, str(BIN))
from parse_kraken2_report import (  # noqa: E402
    AMRFINDER_ORGANISMS,
    load_amrfinder_organisms,
    load_species_map,
    lookup,
    supported_amrfinder_organism,
)


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


class ParseKraken2Tests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-kraken-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)
        self.species_map = ROOT / "assets" / "species_map.tsv"

    def _run(self, report: str, sample: str = "ERR022075", user_species: str = "") -> dict[str, str]:
        report_path = write(self.tmpdir / "report.txt", report)
        out = self.tmpdir / f"{sample}.species.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "parse_kraken2_report.py"),
                "--report",
                str(report_path),
                "--sample",
                sample,
                "--user-species",
                user_species,
                "--species-map",
                str(self.species_map),
                "--min-species-fraction",
                "0.90",
                "--max-secondary-fraction",
                "0.10",
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        return rows[0]

    def test_top_listeria_maps_scheme_without_amrfinder_organism(self) -> None:
        report = (
            "  1.00\t10\t10\tU\t0\tunclassified\n"
            " 95.00\t950\t0\tS\t1639\tListeria monocytogenes\n"
            "  2.00\t20\t0\tS\t28901\tSalmonella enterica\n"
        )
        row = self._run(report)
        self.assertEqual(row["species"], "Listeria monocytogenes")
        self.assertEqual(row["species_source"], "kraken2")
        self.assertEqual(row["species_fraction"], "0.950000")
        self.assertEqual(row["contamination_flag"], "false")
        self.assertEqual(row["amrfinder_organism"], "")
        self.assertEqual(row["mlst_scheme"], "lmonocytogenes")
        self.assertEqual(row["serotyper"], "lissero")
        self.assertEqual(row["cgmlst_scheme"], "cgMLST1748")

    def test_low_fraction_and_secondary_flag_contamination(self) -> None:
        mixed = (
            " 60.00\t600\t0\tS\t1639\tListeria monocytogenes\n"
            " 30.00\t300\t0\tS\t28901\tSalmonella enterica\n"
        )
        row = self._run(mixed, sample="mix")
        self.assertEqual(row["contamination_flag"], "true")
        self.assertEqual(row["species"], "Listeria monocytogenes")

    def test_user_species_mismatch_flags_contamination(self) -> None:
        report = " 98.00\t980\t0\tS\t28901\tSalmonella enterica\n"
        row = self._run(report, user_species="Listeria monocytogenes")
        self.assertEqual(row["species"], "Listeria monocytogenes")
        self.assertEqual(row["species_source"], "user")
        self.assertEqual(row["kraken_species"], "Salmonella enterica")
        self.assertEqual(row["contamination_flag"], "true")
        self.assertEqual(row["amrfinder_organism"], "")

    def test_empty_report_uses_user_species(self) -> None:
        row = self._run("", user_species="Salmonella enterica")
        self.assertEqual(row["species"], "Salmonella enterica")
        self.assertEqual(row["species_source"], "user")
        self.assertEqual(row["species_fraction"], "")
        self.assertEqual(row["amrfinder_organism"], "Salmonella")
        self.assertEqual(row["mlst_scheme"], "senterica")
        self.assertEqual(row["serotyper"], "sistr,seqsero2")
        self.assertEqual(row["cgmlst_scheme"], "enterobase_senterica")
        self.assertEqual(row["contamination_flag"], "true")

    def test_unknown_klebsiella_does_not_inherit_kleborate(self) -> None:
        report = " 98.00\t980\t0\tS\t570\tKlebsiella variicola\n"
        row = self._run(report, sample="kv")
        self.assertEqual(row["species"], "Klebsiella variicola")
        self.assertEqual(row["serotyper"], "")
        self.assertEqual(row["cgmlst_scheme"], "")
        self.assertTrue(row["amrfinder_organism"])


class CollateSummaryTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-collate-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)

    def test_joins_species_quast_checkm2_mlst(self) -> None:
        species = write(
            self.tmpdir / "species" / "ERR022075.species.tsv",
            "sample\tspecies\tspecies_fraction\tcontamination_flag\tmlst_scheme\n"
            "ERR022075\tListeria monocytogenes\t0.950000\tfalse\tlmonocytogenes\n",
        )
        quast = write(
            self.tmpdir / "quast" / "ERR022075.tsv",
            "Assembly\tERR022075\n"
            "# contigs\t12\n"
            "Total length\t2900000\n"
            "N50\t500000\n"
            "GC (%)\t38.00\n",
        )
        checkm2 = write(
            self.tmpdir / "all_isolates_checkm2_report.tsv",
            "Name\tCompleteness\tContamination\n"
            "ERR022075\t99.1\t0.4\n",
        )
        mlst = write(
            self.tmpdir / "mlst" / "ERR022075.tsv",
            "ERR022075.fa\tlmonocytogenes\t1\tabcZ(1)\tbglA(1)\n",
        )
        out = self.tmpdir / "isolate_summary.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "collate_isolate_summary.py"),
                "--species",
                str(species),
                "--quast",
                str(quast),
                "--checkm2",
                str(checkm2),
                "--mlst",
                str(mlst),
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["sample"], "ERR022075")
        self.assertEqual(row["species"], "Listeria monocytogenes")
        self.assertEqual(row["n_contigs"], "12")
        self.assertEqual(row["total_length"], "2900000")
        self.assertEqual(row["n50"], "500000")
        self.assertEqual(row["gc"], "38.00")
        self.assertEqual(row["checkm2_completeness"], "99.1")
        self.assertEqual(row["checkm2_contamination"], "0.4")
        self.assertEqual(row["mlst_scheme"], "lmonocytogenes")
        self.assertEqual(row["st"], "1")
        self.assertIn("abcZ(1)", row["alleles"])
        self.assertEqual(row["serotype"], "NA")
        self.assertEqual(row["cgmlst_completeness"], "NA")

    def test_joins_serotype_and_cgmlst_without_checkm2(self) -> None:
        species = write(
            self.tmpdir / "species" / "ERR022075.species.tsv",
            "sample\tspecies\tspecies_fraction\tcontamination_flag\tmlst_scheme\n"
            "ERR022075\tListeria monocytogenes\t0.950000\tfalse\tlmonocytogenes\n",
        )
        serotype = write(
            self.tmpdir / "serotype.tsv",
            "sample\tspecies\ttool\tserotype\tantigen_profile\tqc\tvirulence\tnotes\n"
            "ERR022075\tListeria monocytogenes\tlissero\tIIa\tNA\tNA\tNA\tNA\n",
        )
        cgmlst = write(
            self.tmpdir / "cgmlst_summary.tsv",
            "sample\tscheme\tn_loci\tn_exact\tn_inferred\tn_missing\tcgmlst_completeness\n"
            "ERR022075\tcgMLST1748\t1748\t1700\t20\t28\t0.983982\n",
        )
        out = self.tmpdir / "isolate_summary.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "collate_isolate_summary.py"),
                "--species",
                str(species),
                "--serotype",
                str(serotype),
                "--cgmlst-summary",
                str(cgmlst),
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["serotype"], "IIa")
        self.assertEqual(row["cgmlst_completeness"], "0.983982")
        self.assertEqual(row["checkm2_completeness"], "NA")
        self.assertEqual(row["checkm2_contamination"], "NA")


class CollateTypingTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-typing-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)

    def test_lissero_and_na_passthrough(self) -> None:
        species_lm = write(
            self.tmpdir / "ERR022075.species.tsv",
            "sample\tspecies\tserotyper\tcgmlst_scheme\n"
            "ERR022075\tListeria monocytogenes\tlissero\tcgMLST1748\n",
        )
        species_sa = write(
            self.tmpdir / "SRR1966441.species.tsv",
            "sample\tspecies\tserotyper\tcgmlst_scheme\n"
            "SRR1966441\tStaphylococcus aureus\t\t\n",
        )
        lissero = write(
            self.tmpdir / "ERR022075.tsv",
            "ID\tSEROTYPE\tPRS\tCOMMENT\nERR022075.fa\tIIa\t+\t\n",
        )
        alleles = write(
            self.tmpdir / "cgMLST1748_results_alleles.tsv",
            "FILE\tlmo0001\tlmo0002\nERR022075.fa\t1\tLNF\n",
        )
        stats = write(
            self.tmpdir / "cgMLST1748_results_statistics.tsv",
            "FILE\tEXC\tINF\tLNF\nERR022075.fa\t1\t0\t1\n",
        )
        serotype_out = self.tmpdir / "serotype.tsv"
        alleles_out = self.tmpdir / "cgmlst_alleles.tsv"
        summary_out = self.tmpdir / "cgmlst_summary.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "collate_typing.py"),
                "--species",
                str(species_lm),
                str(species_sa),
                "--optional",
                str(lissero),
                str(alleles),
                str(stats),
                "--serotype-output",
                str(serotype_out),
                "--alleles-output",
                str(alleles_out),
                "--cgmlst-summary-output",
                str(summary_out),
            ]
        )
        with serotype_out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        by_sample = {row["sample"]: row for row in rows}
        self.assertEqual(by_sample["ERR022075"]["tool"], "lissero")
        self.assertEqual(by_sample["ERR022075"]["serotype"], "IIa")
        self.assertEqual(by_sample["SRR1966441"]["tool"], "NA")
        self.assertEqual(by_sample["SRR1966441"]["serotype"], "NA")
        with alleles_out.open() as handle:
            allele_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(allele_rows), 2)
        self.assertEqual(allele_rows[0]["scheme"], "cgMLST1748")
        with summary_out.open() as handle:
            summaries = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(summaries["ERR022075"]["cgmlst_completeness"], "0.500000")
        self.assertEqual(summaries["SRR1966441"]["cgmlst_completeness"], "NA")

    def test_mapped_cgmlst_without_allelecall_writes_na(self) -> None:
        species = write(
            self.tmpdir / "ERR022075.species.tsv",
            "sample\tspecies\tserotyper\tcgmlst_scheme\n"
            "ERR022075\tListeria monocytogenes\tlissero\tcgMLST1748\n",
        )
        serotype_out = self.tmpdir / "serotype.tsv"
        alleles_out = self.tmpdir / "cgmlst_alleles.tsv"
        summary_out = self.tmpdir / "cgmlst_summary.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "collate_typing.py"),
                "--species",
                str(species),
                "--serotype-output",
                str(serotype_out),
                "--alleles-output",
                str(alleles_out),
                "--cgmlst-summary-output",
                str(summary_out),
            ]
        )
        with summary_out.open() as handle:
            summaries = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(summaries), 1)
        self.assertEqual(summaries[0]["sample"], "ERR022075")
        self.assertEqual(summaries[0]["scheme"], "cgMLST1748")
        self.assertEqual(summaries[0]["n_loci"], "NA")
        self.assertEqual(summaries[0]["cgmlst_completeness"], "NA")
        with alleles_out.open() as handle:
            allele_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(allele_rows, [])

    def test_skipped_checkm2_writes_na_columns(self) -> None:
        species = write(
            self.tmpdir / "species" / "ERR022075.species.tsv",
            "sample\tspecies\tspecies_fraction\tcontamination_flag\tmlst_scheme\n"
            "ERR022075\tListeria monocytogenes\t0.950000\tfalse\tlmonocytogenes\n",
        )
        quast = write(
            self.tmpdir / "quast" / "ERR022075.tsv",
            "Assembly\tERR022075\n"
            "# contigs\t12\n"
            "Total length\t2900000\n"
            "N50\t500000\n"
            "GC (%)\t38.00\n",
        )
        mlst = write(
            self.tmpdir / "mlst" / "ERR022075.tsv",
            "ERR022075.fa\tlmonocytogenes\t1\tabcZ(1)\n",
        )
        out = self.tmpdir / "isolate_summary.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "collate_isolate_summary.py"),
                "--species",
                str(species),
                "--quast",
                str(quast),
                "--mlst",
                str(mlst),
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(list(rows[0].keys()), [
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
        ])
        self.assertEqual(rows[0]["checkm2_completeness"], "NA")
        self.assertEqual(rows[0]["checkm2_contamination"], "NA")
        self.assertEqual(rows[0]["n_contigs"], "12")


class AddSampleTests(unittest.TestCase):
    def test_prepends_sample_from_input_file_name(self) -> None:
        tmpdir = Path(tempfile.mkdtemp(prefix="ttf-amr-"))
        self.addCleanup(shutil.rmtree, tmpdir, True)
        src = write(
            tmpdir / "hamr.tsv",
            "input_file_name\tgene_symbol\nERR022075\tblaTEM\nSRR1966441\taac(3)-II\n",
        )
        out = tmpdir / "amr.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "add_sample_to_amr.py"),
                "--input",
                str(src),
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(list(rows[0].keys())[0], "sample")
        self.assertEqual(rows[0]["sample"], "ERR022075")
        self.assertEqual(rows[1]["sample"], "SRR1966441")

    def test_empty_input_writes_header(self) -> None:
        tmpdir = Path(tempfile.mkdtemp(prefix="ttf-amr-empty-"))
        self.addCleanup(shutil.rmtree, tmpdir, True)
        src = write(tmpdir / "empty.tsv", "")
        out = tmpdir / "amr.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "add_sample_to_amr.py"),
                "--input",
                str(src),
                "--output",
                str(out),
            ]
        )
        self.assertEqual(out.read_text().splitlines()[0], "sample\tinput_file_name")

    def test_acquired_gene_rows_without_organism_mutations(self) -> None:
        """hAMRonization TSV from AMRFinderPlus run without --organism (gene hits only)."""
        tmpdir = Path(tempfile.mkdtemp(prefix="ttf-amr-noorg-"))
        self.addCleanup(shutil.rmtree, tmpdir, True)
        src = write(
            tmpdir / "hamr.tsv",
            "input_file_name\tgene_symbol\tgene_name\treference_database_id\t"
            "genetic_variation_type\tcoverage_percentage\tsequence_identity\n"
            "SRR2229351\tfosX\tfosX\tamrfinderplus\tgene presence detected\t100.00\t99.50\n"
            "SRR2229351\tlin\tlin\tamrfinderplus\tgene presence detected\t100.00\t98.10\n",
        )
        out = tmpdir / "amr.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "add_sample_to_amr.py"),
                "--input",
                str(src),
                "--output",
                str(out),
            ]
        )
        with out.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["sample"] for row in rows], ["SRR2229351", "SRR2229351"])
        self.assertEqual(rows[0]["gene_symbol"], "fosX")
        self.assertEqual(rows[0]["genetic_variation_type"], "gene presence detected")
        self.assertNotIn("mutation", (rows[0].get("genetic_variation_type") or "").lower())


class DumpVersionsTests(unittest.TestCase):
    def test_groups_topic_rows(self) -> None:
        tmpdir = Path(tempfile.mkdtemp(prefix="ttf-ver-"))
        self.addCleanup(shutil.rmtree, tmpdir, True)
        topic = write(tmpdir / "topic.tsv", "FASTP\tfastp\t1.4.0\nKRAKEN2\tkraken2\t2.1.3\n")
        out = tmpdir / "software_versions.yml"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "dump_versions.py"),
                "--topic",
                str(topic),
                "--workflow-name",
                "ttf-isolate",
                "--workflow-version",
                "0.1.0",
                "--nextflow-version",
                "25.10.2",
                "--output",
                str(out),
            ]
        )
        text = out.read_text()
        self.assertIn("ttf-isolate: 0.1.0", text)
        self.assertIn("fastp: 1.4.0", text)
        self.assertIn("nextflow: 25.10.2", text)


class BuildDbsTests(unittest.TestCase):
    def test_dry_run_prints_layout_and_refuses_s3(self) -> None:
        proc = subprocess.run(
            [
                sys.executable,
                str(BIN / "build_dbs.py"),
                "--outdir",
                "/tmp/ttf-isolate-refdb",
                "--dry-run",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertIn("kraken2", proc.stdout)
        self.assertIn("k2_standard_16_GB_20261022.tar.gz", proc.stdout)
        self.assertIn("checkm2-1.1.0.tar.gz", proc.stdout)
        self.assertIn("bakta-light-6.0.tar.gz", proc.stdout)
        self.assertIn("amrfinderplus-2026-10-29.1.tar.gz", proc.stdout)
        self.assertIn("/database/4.2/2026-10-29.1/", proc.stdout)
        self.assertNotIn("/database/latest/", proc.stdout)
        self.assertIn("cgMLST1748-moura2016.tar.gz", proc.stdout)
        self.assertIn("enterobase_senterica-cgmlst_v2.tar.gz", proc.stdout)
        self.assertIn("chewbbaca/cgMLST1748/moura2016", proc.stdout)
        alias = subprocess.run(
            [
                sys.executable,
                str(BIN / "build_dbs.py"),
                "--outdir",
                "/tmp/ttf-isolate-refdb",
                "--dry-run",
                "--build_dbs_only",
                "chewbbaca_cgMLST1748",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertIn("cgMLST1748-moura2016.tar.gz", alias.stdout)
        self.assertNotIn("enterobase_senterica-cgmlst_v2.tar.gz", alias.stdout)
        help_proc = subprocess.run(
            [sys.executable, str(BIN / "build_dbs.py"), "--help"],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertIn("--only", help_proc.stdout)
        self.assertIn("--build_dbs_only", help_proc.stdout)
        with self.assertRaises(subprocess.CalledProcessError):
            subprocess.run(
                [sys.executable, str(BIN / "build_dbs.py"), "--outdir", "s3://codonyat/refdb", "--dry-run"],
                check=True,
                capture_output=True,
                text=True,
            )


class AmrfinderPackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        sys.path.insert(0, str(BIN))
        import build_dbs as build_dbs_mod

        cls.build_dbs = build_dbs_mod

    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-amrfinder-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)

    def test_relative_ftp_files_skips_footer_and_dirs(self) -> None:
        html = """<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 3.2 Final//EN">
<html>
 <head>
  <title>Index of /pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1</title>
 </head>
 <body>
<h1>Index of /pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1</h1>
<pre>Name                                                       Last modified      Size  <hr><a href="/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/">Parent Directory</a>                                                                -
<a href="allele_counts_by_year/">allele_counts_by_year/</a>                                     2026-11-02 09:30    -
<a href="changelogs/">changelogs/</a>                                                2026-11-02 09:30    -
<a href="AMR.LIB">AMR.LIB</a>                                                    2026-11-02 09:30  105M
<a href="AMRProt.fa">AMRProt.fa</a>                                                 2026-11-02 09:30  4.5M
<a href="AMR_DNA-Escherichia.fa">AMR_DNA-Escherichia.fa</a>                                     2026-11-02 09:30  7.6K
<a href="version.txt">version.txt</a>                                                2026-11-02 09:30   12
<hr></pre>
<a href="https://www.hhs.gov/vulnerability-disclosure-policy/index.html">HHS Vulnerability Disclosure</a>
"""
        files = self.build_dbs.relative_ftp_files(html)
        self.assertEqual(
            files,
            ["AMR.LIB", "AMRProt.fa", "AMR_DNA-Escherichia.fa", "version.txt"],
        )

    def test_amrfinder_db_has_indexes_raw_and_indexed(self) -> None:
        raw = self.tmpdir / "raw"
        raw.mkdir()
        (raw / "AMRProt").write_text("stub")
        (raw / "AMR.LIB").write_text("stub")
        (raw / "version.txt").write_text("2026-10-29.1\n")
        self.assertFalse(self.build_dbs.amrfinder_db_has_indexes(raw))
        indexed = self.tmpdir / "indexed"
        indexed.mkdir()
        (indexed / "AMRProt.phr").write_text("")
        (indexed / "AMR_DNA-Escherichia.nin").write_text("")
        (indexed / "AMR.LIB.h3m").write_text("")
        self.assertTrue(self.build_dbs.amrfinder_db_has_indexes(indexed))

    def test_index_amrfinder_db_calls_amrfinder_index(self) -> None:
        raw = self.tmpdir / "raw"
        raw.mkdir()
        (raw / "AMR.LIB").write_text("stub")

        def fake_run(cmd, cwd=None):
            (raw / "AMRProt.phr").write_text("")
            (raw / "AMR_DNA-Escherichia.nin").write_text("")
            (raw / "AMR.LIB.h3m").write_text("")

        with (
            patch.object(
                self.build_dbs.shutil,
                "which",
                side_effect=lambda name: "/usr/bin/amrfinder_index" if name == "amrfinder_index" else None,
            ),
            patch.object(self.build_dbs, "run", side_effect=fake_run) as run,
        ):
            self.build_dbs.index_amrfinder_db(raw)
            run.assert_called_once_with(["/usr/bin/amrfinder_index", str(raw)])
        self.assertTrue(self.build_dbs.amrfinder_db_has_indexes(raw))

    def test_index_amrfinder_db_skips_when_indexed(self) -> None:
        indexed = self.tmpdir / "indexed"
        indexed.mkdir()
        (indexed / "AMRProt.phr").write_text("")
        (indexed / "AMR_DNA-Escherichia.nin").write_text("")
        (indexed / "AMR.LIB.h3m").write_text("")
        with patch.object(self.build_dbs, "run") as run:
            self.build_dbs.index_amrfinder_db(indexed)
            run.assert_not_called()

    def test_pack_amrfinder_downloads_relative_files_only(self) -> None:
        html = (
            '<a href="/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/">Parent Directory</a>'
            '<a href="allele_counts_by_year/">allele_counts_by_year/</a>'
            '<a href="AMR.LIB">AMR.LIB</a>'
            '<a href="version.txt">version.txt</a>'
            '<a href="https://www.hhs.gov/vulnerability-disclosure-policy/index.html">HHS Vulnerability Disclosure</a>'
        )
        cm = MagicMock()
        cm.read.return_value = html.encode()
        cm.__enter__.return_value = cm
        cm.__exit__.return_value = False

        def fake_download(url, dest):
            Path(dest).write_bytes(b"x")

        dest = self.tmpdir / "out.tar.gz"
        work = self.tmpdir / "work"
        url = "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/"
        with (
            patch.object(self.build_dbs.urllib.request, "urlopen", return_value=cm),
            patch.object(self.build_dbs, "download", side_effect=fake_download) as download,
            patch.object(self.build_dbs, "index_amrfinder_db") as index_db,
            patch.object(self.build_dbs, "pack_directory"),
        ):
            self.build_dbs.pack_amrfinder(url, dest, work)
            urls = [call.args[0] for call in download.call_args_list]
        self.assertEqual(urls, [url + "AMR.LIB", url + "version.txt"])
        self.assertFalse(any("hhs.gov" in item for item in urls))
        self.assertFalse(any("latest" in item for item in urls))
        index_db.assert_called_once()


LISTERIA_SPECIES_JSONLD = [
    {
        "species": {"type": "uri", "value": "http://chewbbaca.online/NS/api/species/14"},
        "name": {
            "type": "typed-literal",
            "datatype": "http://www.w3.org/2001/XMLSchema#string",
            "value": "Salmonella enterica",
        },
    },
    {
        "species": {"type": "uri", "value": "http://chewbbaca.online/NS/api/species/18"},
        "name": {
            "type": "typed-literal",
            "datatype": "http://www.w3.org/2001/XMLSchema#string",
            "value": "Listeria monocytogenes",
        },
    },
]

LISTERIA_SCHEMAS_JSONLD = [
    {
        "schemas": {"type": "uri", "value": "http://chewbbaca.online/NS/api/species/18/schemas/1"},
        "name": {
            "type": "typed-literal",
            "datatype": "http://www.w3.org/2001/XMLSchema#string",
            "value": "cgMLST",
        },
    }
]

SALMONELLA_SCHEMAS_JSONLD = [
    {
        "schemas": {"type": "uri", "value": "http://chewbbaca.online/NS/api/species/14/schemas/1"},
        "name": {
            "type": "typed-literal",
            "datatype": "http://www.w3.org/2001/XMLSchema#string",
            "value": "wgMLST",
        },
    }
]


def _write_zip(path: Path, files: dict[str, bytes]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w") as zf:
        for name, payload in files.items():
            zf.writestr(name, payload)


def _gzip_bytes(payload: bytes) -> bytes:
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb") as handle:
        handle.write(payload)
    return buf.getvalue()


class ChewbbacaPackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        sys.path.insert(0, str(BIN))
        import build_dbs as build_dbs_mod

        cls.build_dbs = build_dbs_mod

    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-chewie-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)
        self.listeria = dict(self.build_dbs.DBS["chewbbaca_cgMLST1748"])
        self.salmonella = dict(self.build_dbs.DBS["chewbbaca_enterobase_senterica"])

    def test_jsonld_value_unwraps_type_value_objects(self) -> None:
        item = LISTERIA_SPECIES_JSONLD[1]
        self.assertEqual(self.build_dbs.jsonld_value(item, "name"), "Listeria monocytogenes")
        self.assertEqual(
            self.build_dbs.jsonld_value(item, "species"),
            "http://chewbbaca.online/NS/api/species/18",
        )
        self.assertEqual(self.build_dbs.jsonld_id(self.build_dbs.jsonld_value(item, "species")), "18")
        self.assertEqual(self.build_dbs.jsonld_value({"name": "plain"}, "name"), "plain")

    def test_find_chewiens_species_parses_jsonld_listeria_id_18(self) -> None:
        species_id = self.build_dbs.find_chewiens_species(LISTERIA_SPECIES_JSONLD, self.listeria)
        self.assertEqual(species_id, "18")
        self.assertIsNone(
            self.build_dbs.find_chewiens_species(
                LISTERIA_SPECIES_JSONLD, {"species_name": "Listeria monocytogenes", "species_id": "99"}
            )
        )

    def test_find_chewiens_schema_matches_cgmlst_not_first_item(self) -> None:
        schema_id = self.build_dbs.find_chewiens_schema(LISTERIA_SCHEMAS_JSONLD, self.listeria)
        self.assertEqual(schema_id, "1")
        self.assertIsNone(
            self.build_dbs.find_chewiens_schema(
                LISTERIA_SCHEMAS_JSONLD, {"schema_name": "cgMLST1748"}
            )
        )
        self.assertIsNone(
            self.build_dbs.find_chewiens_schema(SALMONELLA_SCHEMAS_JSONLD, self.salmonella)
        )
        self.assertIsNone(
            self.build_dbs.find_chewiens_schema(
                SALMONELLA_SCHEMAS_JSONLD, {"schema_name": "Salmonella.cgMLSTv2"}
            )
        )

    def test_try_chewiens_zip_downloads_request_type_download(self) -> None:
        dest = self.tmpdir / "schema"
        zip_url = "https://chewbbaca.online/api/NS/api/species/18/schemas/1/zip?request_type=download"
        downloaded: list[str] = []

        def fake_json_get(url: str):
            if url.endswith("/species/list"):
                return LISTERIA_SPECIES_JSONLD
            if url.endswith("/species/18/schemas"):
                return LISTERIA_SCHEMAS_JSONLD
            raise AssertionError(url)

        def fake_download(url: str, dest_path: Path) -> None:
            downloaded.append(url)
            Path(dest_path).parent.mkdir(parents=True, exist_ok=True)
            if "request_type=download" in url:
                _write_zip(
                    Path(dest_path),
                    {
                        "lmo0001.fasta": b">lmo0001_1\nATGAAATAA\n",
                        "short/lmo0001.fasta": b">lmo0001_1\nATGAAA\n",
                        ".schema_config": b"{}\n",
                        ".genes_list": b"lmo0001\n",
                    },
                )
            else:
                Path(dest_path).write_text('{"zip": ["18_1_2025-10-28T16:29:58.474580.zip"]}\n')

        with (
            patch.object(self.build_dbs, "json_get", side_effect=fake_json_get),
            patch.object(self.build_dbs, "download", side_effect=fake_download),
        ):
            self.assertTrue(self.build_dbs.try_chewiens_zip(self.listeria, dest))
        self.assertEqual(downloaded, [zip_url])
        self.assertTrue((dest / "lmo0001.fasta").is_file())
        self.assertTrue((dest / ".schema_config").is_file())

    def test_try_chewiens_zip_rejects_bare_zip_json_list(self) -> None:
        dest = self.tmpdir / "schema"

        def fake_json_get(url: str):
            if url.endswith("/species/list"):
                return LISTERIA_SPECIES_JSONLD
            if url.endswith("/species/18/schemas"):
                return LISTERIA_SCHEMAS_JSONLD
            raise AssertionError(url)

        def fake_download(url: str, dest_path: Path) -> None:
            Path(dest_path).parent.mkdir(parents=True, exist_ok=True)
            Path(dest_path).write_text('{"zip": ["18_1_2025-10-28T16:29:58.474580.zip"]}\n')

        with (
            patch.object(self.build_dbs, "json_get", side_effect=fake_json_get),
            patch.object(self.build_dbs, "download", side_effect=fake_download),
        ):
            self.assertFalse(self.build_dbs.try_chewiens_zip(self.listeria, dest))

    def test_pack_chewbbaca_listeria_layout_includes_trn(self) -> None:
        dest = self.tmpdir / "chewbbaca" / "cgMLST1748" / "moura2016" / "cgMLST1748-moura2016.tar.gz"
        work = self.tmpdir / "work"

        def fake_json_get(url: str):
            if url.endswith("/species/list"):
                return LISTERIA_SPECIES_JSONLD
            if url.endswith("/species/18/schemas"):
                return LISTERIA_SCHEMAS_JSONLD
            raise AssertionError(url)

        def fake_download(url: str, dest_path: Path) -> None:
            Path(dest_path).parent.mkdir(parents=True, exist_ok=True)
            if "request_type=download" in url:
                _write_zip(
                    Path(dest_path),
                    {
                        "lmo0001.fasta": b">lmo0001_1\nATGAAATAA\n",
                        "short/lmo0001.fasta": b">lmo0001_1\nATGAAA\n",
                        ".schema_config": b"{}\n",
                        ".genes_list": b"lmo0001\n",
                    },
                )
            elif url.endswith(".trn"):
                Path(dest_path).write_bytes(b"trn-bytes")
            else:
                raise AssertionError(url)

        with (
            patch.object(self.build_dbs, "json_get", side_effect=fake_json_get) as json_get,
            patch.object(self.build_dbs, "download", side_effect=fake_download) as download,
            patch.object(self.build_dbs, "chewie_bin", return_value="/usr/bin/chewie"),
            patch.object(self.build_dbs, "run") as run,
        ):
            self.build_dbs.pack_chewbbaca(self.listeria, dest, work)
            run.assert_not_called()
        json_urls = [call.args[0] for call in json_get.call_args_list]
        self.assertTrue(any(url.endswith("/species/list") for url in json_urls))
        download_urls = [call.args[0] for call in download.call_args_list]
        self.assertTrue(any("zip?request_type=download" in url for url in download_urls))
        self.assertFalse(any(url.endswith("/zip") and "request_type=" not in url for url in download_urls))
        self.assertTrue(any(url.endswith("Listeria_monocytogenes.trn") for url in download_urls))
        self.assertTrue(dest.is_file())
        with tarfile.open(dest) as tar:
            names = tar.getnames()
        self.assertTrue(all(name == "cgMLST1748" or name.startswith("cgMLST1748/") for name in names))
        self.assertIn("cgMLST1748/lmo0001.fasta", names)
        self.assertIn("cgMLST1748/short/lmo0001.fasta", names)
        self.assertIn("cgMLST1748/Listeria_monocytogenes.trn", names)
        self.assertIn("cgMLST1748/.schema_config", names)
        self.assertIn("cgMLST1748/.genes_list", names)
        self.assertFalse(self.listeria.get("schema_name") == "cgMLST1748")
        self.assertEqual(self.build_dbs.DBS["chewbbaca_cgMLST1748"]["schema_name"], "cgMLST")
        self.assertEqual(self.build_dbs.DBS["chewbbaca_cgMLST1748"]["species_id"], "18")

    def test_enterobase_spec_does_not_use_chewiens(self) -> None:
        self.assertFalse(self.build_dbs.DBS["chewbbaca_enterobase_senterica"].get("chewiens"))
        self.assertTrue(self.build_dbs.DBS["chewbbaca_enterobase_senterica"].get("enterobase"))
        dest = self.tmpdir / "schema"
        with patch.object(self.build_dbs, "json_get") as json_get:
            self.assertFalse(self.build_dbs.try_chewiens_zip(self.salmonella, dest))
        json_get.assert_called()

    def test_pack_chewbbaca_salmonella_enterobase_and_logs_dropped_loci(self) -> None:
        dest = (
            self.tmpdir
            / "chewbbaca"
            / "enterobase_senterica"
            / "cgmlst_v2"
            / "enterobase_senterica-cgmlst_v2.tar.gz"
        )
        work = self.tmpdir / "work"
        html = """
<a href="../">Parent Directory</a>
<a href="*">*</a>
<a href="STMMW_00001.fasta.gz">STMMW_00001.fasta.gz</a>
<a href="STMMW_11461.fasta.gz">STMMW_11461.fasta.gz</a>
"""
        cm = MagicMock()
        cm.read.return_value = html.encode()
        cm.__enter__.return_value = cm
        cm.__exit__.return_value = False

        def fake_download(url: str, dest_path: Path) -> None:
            Path(dest_path).parent.mkdir(parents=True, exist_ok=True)
            if url.endswith(".trn"):
                Path(dest_path).write_bytes(b"trn-bytes")
            elif url.endswith("STMMW_00001.fasta.gz"):
                Path(dest_path).write_bytes(_gzip_bytes(b">STMMW_00001_1\nATGAAATAA\n"))
            elif url.endswith("STMMW_11461.fasta.gz"):
                Path(dest_path).write_bytes(_gzip_bytes(b">STMMW_11461_1\nNNN\n"))
            else:
                raise AssertionError(url)

        def fake_run(cmd, cwd=None):
            self.assertEqual(cmd[1], "PrepExternalSchema")
            adapted = Path(cmd[cmd.index("-o") + 1])
            adapted.mkdir(parents=True, exist_ok=True)
            (adapted / "STMMW_00001.fasta").write_text(">STMMW_00001_1\nATGAAATAA\n")
            (adapted / "short").mkdir()
            (adapted / "short" / "STMMW_00001.fasta").write_text(">STMMW_00001_1\nATGAAA\n")
            (adapted / ".schema_config").write_text("{}\n")
            (adapted / ".genes_list").write_text("STMMW_00001\n")
            (adapted / "Salmonella_enterica.trn").write_bytes(b"trn-bytes")
            (adapted.parent / "adapted_invalid_loci.txt").write_text("STMMW_11461\n")

        stderr = io.StringIO()
        with (
            patch.object(self.build_dbs.urllib.request, "urlopen", return_value=cm),
            patch.object(self.build_dbs, "download", side_effect=fake_download) as download,
            patch.object(self.build_dbs, "json_get") as json_get,
            patch.object(self.build_dbs, "chewie_bin", return_value="/usr/bin/chewie"),
            patch.object(self.build_dbs, "run", side_effect=fake_run) as run,
            patch.object(self.build_dbs.sys, "stderr", stderr),
        ):
            self.build_dbs.pack_chewbbaca(self.salmonella, dest, work)
        json_get.assert_not_called()
        run_cmds = [call.args[0] for call in run.call_args_list]
        self.assertTrue(run_cmds)
        self.assertEqual(run_cmds[0][1], "PrepExternalSchema")
        self.assertFalse(any("DownloadSchema" in str(cmd) for cmd in run_cmds))
        urls = [call.args[0] for call in download.call_args_list]
        self.assertTrue(any(url.endswith("STMMW_00001.fasta.gz") for url in urls))
        self.assertTrue(any(url.endswith("Salmonella_enterica.trn") for url in urls))
        self.assertFalse(any("chewbbaca.online" in url for url in urls if "prodigal" not in url))
        log = stderr.getvalue()
        self.assertIn("STMMW_11461", log)
        self.assertIn("0 valid CDS", log)
        with tarfile.open(dest) as tar:
            names = tar.getnames()
        self.assertTrue(all(name == "enterobase_senterica" or name.startswith("enterobase_senterica/") for name in names))
        self.assertIn("enterobase_senterica/STMMW_00001.fasta", names)
        self.assertIn("enterobase_senterica/short/STMMW_00001.fasta", names)
        self.assertIn("enterobase_senterica/Salmonella_enterica.trn", names)
        self.assertIn("enterobase_senterica/.schema_config", names)
        self.assertIn("enterobase_senterica/.genes_list", names)
        self.assertFalse(any("STMMW_11461.fasta" in name for name in names))


class SchemaTests(unittest.TestCase):
    def test_schemas_are_valid_json_schema(self) -> None:
        try:
            from jsonschema.validators import validator_for
        except ImportError as exc:  # pragma: no cover
            self.skipTest(f"jsonschema is not installed: {exc}")

        for rel in (
            "nextflow_schema.json",
            "assets/schema_input.json",
            "schemas/isolate_summary.schema.json",
            "schemas/amr.schema.json",
            "schemas/serotype.schema.json",
            "schemas/cgmlst_alleles.schema.json",
            "schemas/cgmlst_summary.schema.json",
        ):
            path = ROOT / rel
            with path.open() as handle:
                schema = json.load(handle)
            validator_for(schema).check_schema(schema)
            self.assertIn("$schema", schema)

    def test_nextflow_schema_exposes_required_params(self) -> None:
        schema = json.loads((ROOT / "nextflow_schema.json").read_text())
        defs = schema.get("$defs") or schema.get("definitions")
        self.assertIsNotNone(defs)
        props = {}
        for group in defs.values():
            props.update(group.get("properties", {}))
        for key in [
            "input",
            "outdir",
            "amrfinder_db",
            "bakta_db",
            "bakta_db_full",
            "bakta_db_type",
            "checkm2_db",
            "skip_checkm2",
            "kraken2_db_tar",
            "cgmlst_listeria",
            "cgmlst_salmonella",
            "species_map",
            "skip_lissero",
            "skip_sistr",
            "skip_seqsero2",
            "skip_ectyper",
            "skip_kleborate",
            "skip_cgmlst",
            "min_read_len",
            "min_species_fraction",
            "max_secondary_fraction",
            "large_queue",
            "build_dbs",
        ]:
            self.assertIn(key, props)
        self.assertEqual(props["bakta_db_type"]["enum"], ["light", "full"])
        self.assertEqual(props["bakta_db_type"]["default"], "light")
        self.assertEqual(props["skip_checkm2"]["default"], True)
        self.assertTrue(props["checkm2_db"].get("default") in (None, "", "null"))
        self.assertTrue(props["bakta_db_full"].get("default") in (None, "", "null"))
        self.assertIn("bring your own", (props["bakta_db_full"].get("description") or "").lower())
        self.assertTrue(props["build_dbs"].get("hidden"))
        self.assertTrue(props["build_dbs_only"].get("hidden"))
        self.assertEqual(props["min_read_len"]["default"], 50)
        self.assertEqual(props["min_species_fraction"]["default"], 0.9)
        self.assertEqual(props["max_secondary_fraction"]["default"], 0.1)
        self.assertEqual(props["large_queue"]["default"], "codonyat-queue-large")
        self.assertNotIn("kraken2_db", props)
        self.assertTrue(
            props["kraken2_db_tar"]["default"].startswith("s3://codonyat/refdb/public/kraken2/")
        )
        self.assertTrue(props["kraken2_db_tar"]["default"].endswith(".tar.gz"))
        self.assertNotIn("s3://codonyat/refdb/public/checkm2/", props["checkm2_db"].get("description") or "")
        self.assertIn("bring your own", (props["checkm2_db"].get("description") or "").lower())
        self.assertTrue(props["cgmlst_listeria"].get("default") in (None, "", "null"))
        self.assertTrue(props["cgmlst_salmonella"].get("default") in (None, "", "null"))
        self.assertIn("bring your own", (props["cgmlst_listeria"].get("description") or "").lower())
        self.assertIn("bring your own", (props["cgmlst_salmonella"].get("description") or "").lower())
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", props["cgmlst_listeria"].get("default") or "")
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", props["cgmlst_listeria"].get("description") or "")
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", props["cgmlst_salmonella"].get("description") or "")
        self.assertFalse(props["skip_lissero"]["default"])
        self.assertFalse(props["skip_cgmlst"]["default"])

    def test_nextflow_config_s3_defaults_and_offline_test_profile(self) -> None:
        config = (ROOT / "nextflow.config").read_text()
        self.assertIn("s3://codonyat/refdb/public/kraken2/", config)
        self.assertNotIn("s3://codonyat/refdb/public/checkm2/", config)
        self.assertIn("s3://codonyat/refdb/public/bakta/6.0/", config)
        self.assertNotIn("bakta-full-6.0", config)
        self.assertRegex(config, r"bakta_db_full\s*=\s*null")
        self.assertIn("s3://codonyat/refdb/public/amrfinderplus/2026-10-29.1/", config)
        self.assertIn("skip_checkm2", config)
        self.assertRegex(config, r"skip_checkm2\s*=\s*true")
        self.assertRegex(config, r"checkm2_db\s*=\s*null")
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", config)
        self.assertRegex(config, r"cgmlst_listeria\s*=\s*null")
        self.assertRegex(config, r"cgmlst_salmonella\s*=\s*null")
        self.assertIn("skip_lissero", config)
        self.assertIn("skip_cgmlst", config)
        self.assertIn("version         = '0.2.3'", config)
        self.assertRegex(config, r"kraken2_db_tar\s*=")
        self.assertNotRegex(config, r"^\s*kraken2_db\s*=", re.M)
        self.assertIn("large_queue", config)
        test_config = (ROOT / "conf" / "test.config").read_text()
        self.assertIn("tests/fixtures", test_config)
        self.assertIn("skip_checkm2", test_config)
        self.assertIn("kraken2_db_tar", test_config)
        self.assertNotRegex(test_config, r"^\s*kraken2_db\s*=", re.M)
        self.assertNotIn("s3://codonyat", test_config)
        main_nf = (ROOT / "main.nf").read_text()
        self.assertIn("params.kraken2_db_tar", main_nf)
        self.assertIn("'kraken2_db_tar'", main_nf)
        self.assertNotIn("asRefFile(params.kraken2_db)", main_nf)
        self.assertNotIn("params.kraken2_db ?: ", main_nf)
        self.assertIn("--kraken2_db_tar", (ROOT / "README.md").read_text())
        self.assertIn("--kraken2_db_tar", (ROOT / "docs" / "databases.md").read_text())
        aws = (ROOT / "conf" / "awsbatch.config").read_text()
        self.assertIn("params.large_queue", aws)
        self.assertIn("BAKTA", aws)
        self.assertIn("CHECKM2", aws)
        self.assertIn("KRAKEN2", aws)
        self.assertIn("UNTAR_KRAKEN2", aws)
        self.assertIn("CHEWBBACA_LISTERIA", aws)
        modules = (ROOT / "conf" / "modules.config").read_text()
        self.assertIn("withName: UNTAR_KRAKEN2", modules)
        self.assertIn("80.GB", modules)
        self.assertRegex(modules, r"withName: UNTAR_KRAKEN2 \{[^}]*memory\s*=\s*16\.GB", re.S)
        readme = (ROOT / "README.md").read_text()
        databases = (ROOT / "docs" / "databases.md").read_text()
        self.assertNotIn("s3://codonyat/refdb/public/checkm2/", readme)
        self.assertNotIn("s3://codonyat/refdb/public/checkm2/", databases)
        self.assertIn("bring your own", readme.lower())
        self.assertIn("not provided by treetopflow", databases.lower())
        self.assertIn("not published", databases.lower())
        self.assertIn("bring your own", databases.lower())
        self.assertIn(
            "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/",
            databases,
        )
        self.assertIn("INDEX_AMRFINDER", databases)
        for rel in (
            "README.md",
            "docs/databases.md",
            "CHANGELOG.md",
            "nextflow_schema.json",
            "nextflow.config",
            "main.nf",
            "workflows/isolate.nf",
            "bin/build_dbs.py",
        ):
            text = (ROOT / rel).read_text()
            self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", text, rel)
            self.assertNotIn("a5fd3f61cfce98290fd444b61fa86d24", text, rel)
            self.assertNotIn("4ecda22b2fe6d30d721e40c775d2b7de", text, rel)
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", readme)
        self.assertNotIn("s3://codonyat/refdb/public/chewbbaca/", databases)
        self.assertIn("academic use; commercial use requires licence from provider", databases.lower())
        self.assertIn("https://bigsdb.pasteur.fr/policy", databases)
        self.assertIn("https://enterobase.readthedocs.io/en/latest/enterobase-terms-of-use.html", databases)
        self.assertTrue((ROOT / "assets" / "schema_input.json").is_file())
        self.assertTrue((ROOT / "nextflow_schema.json").is_file())

    def test_output_schema_columns(self) -> None:
        summary = json.loads((ROOT / "schemas" / "isolate_summary.schema.json").read_text())
        for col in [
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
        ]:
            self.assertIn(col, summary["properties"])
        self.assertIn("null", summary["properties"]["checkm2_completeness"]["type"])
        self.assertIn("null", summary["properties"]["checkm2_contamination"]["type"])
        self.assertIn("NA", summary["properties"]["checkm2_completeness"]["description"])
        self.assertIn("NA", summary["properties"]["checkm2_contamination"]["description"])
        serotype = json.loads((ROOT / "schemas" / "serotype.schema.json").read_text())
        self.assertIn("sample", serotype["required"])
        self.assertIn("tool", serotype["properties"])
        alleles = json.loads((ROOT / "schemas" / "cgmlst_alleles.schema.json").read_text())
        self.assertEqual(alleles["required"], ["sample", "scheme", "locus", "allele"])
        amr = json.loads((ROOT / "schemas" / "amr.schema.json").read_text())
        self.assertIn("sample", amr["required"])
        self.assertIn("gene_symbol", amr["properties"])


class SpeciesMapTests(unittest.TestCase):
    def test_listeria_and_salmonella_rows(self) -> None:
        rows = {}
        with (ROOT / "assets" / "species_map.tsv").open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows[row["species"]] = row
        self.assertEqual(rows["Listeria monocytogenes"]["amrfinder_organism"], "")
        self.assertEqual(rows["Listeria monocytogenes"]["mlst_scheme"], "lmonocytogenes")
        self.assertEqual(rows["Listeria monocytogenes"]["serotyper"], "lissero")
        self.assertEqual(rows["Listeria monocytogenes"]["cgmlst_scheme"], "cgMLST1748")
        self.assertEqual(rows["Mycobacterium tuberculosis"]["amrfinder_organism"], "")
        self.assertEqual(rows["Salmonella enterica"]["amrfinder_organism"], "Salmonella")
        self.assertEqual(rows["Salmonella enterica"]["mlst_scheme"], "senterica")
        self.assertEqual(rows["Salmonella enterica"]["serotyper"], "sistr,seqsero2")
        self.assertEqual(rows["Salmonella enterica"]["cgmlst_scheme"], "enterobase_senterica")
        self.assertEqual(rows["Escherichia coli"]["serotyper"], "ectyper")
        self.assertEqual(rows["Escherichia coli"]["cgmlst_scheme"], "")
        self.assertEqual(rows["Klebsiella pneumoniae"]["serotyper"], "kleborate")
        self.assertEqual(rows["Klebsiella pneumoniae"]["cgmlst_scheme"], "")
        self.assertEqual(rows["Enterobacter cloacae"]["serotyper"], "")
        self.assertEqual(rows["Campylobacter jejuni"]["serotyper"], "")
        self.assertEqual(rows["Staphylococcus aureus"]["serotyper"], "")
        self.assertIn("Enterobacter cloacae complex", rows)


class AmrfinderOrganismGuardTests(unittest.TestCase):
    """--organism is only passed for names AMRFinderPlus 4.2.7 actually accepts."""

    def test_verified_list_matches_parser_constant(self) -> None:
        from_file = load_amrfinder_organisms(ROOT / "assets" / "amrfinder_organisms.txt")
        self.assertEqual(from_file, AMRFINDER_ORGANISMS)
        self.assertGreaterEqual(len(from_file), 20)
        self.assertIn("Salmonella", from_file)
        self.assertIn("Escherichia", from_file)
        self.assertIn("Klebsiella_pneumoniae", from_file)
        self.assertNotIn("Listeria_monocytogenes", from_file)
        self.assertNotIn("Mycobacterium_tuberculosis", from_file)

    def test_configured_amrfinder_organisms_are_supported(self) -> None:
        unknown: list[str] = []
        with (ROOT / "assets" / "species_map.tsv").open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                organism = (row.get("amrfinder_organism") or "").strip()
                if organism and organism not in AMRFINDER_ORGANISMS:
                    unknown.append(f"{row['species']} -> {organism}")
        self.assertEqual(
            unknown,
            [],
            "species_map.tsv amrfinder_organism values not in AMRFinderPlus "
            "--list_organisms (4.2.7 / 2026-10-29.1):\n" + "\n".join(unknown),
        )

    def test_listeria_maps_to_no_organism_flag(self) -> None:
        mapping = load_species_map(ROOT / "assets" / "species_map.tsv")
        row = lookup(mapping, "Listeria monocytogenes")
        self.assertEqual(row["amrfinder_organism"], "")
        self.assertEqual(supported_amrfinder_organism("Listeria_monocytogenes"), "")
        self.assertEqual(supported_amrfinder_organism(""), "")
        self.assertEqual(supported_amrfinder_organism("Salmonella"), "Salmonella")

    def test_unsupported_custom_map_value_is_stripped(self) -> None:
        mapping = {
            "listeria monocytogenes": {
                "amrfinder_organism": "Listeria_monocytogenes",
                "mlst_scheme": "lmonocytogenes",
                "serotyper": "lissero",
                "cgmlst_scheme": "cgMLST1748",
            }
        }
        row = lookup(mapping, "Listeria monocytogenes")
        self.assertEqual(row["amrfinder_organism"], "")
        self.assertEqual(row["mlst_scheme"], "lmonocytogenes")

    def test_amrfinderplus_run_omits_organism_when_empty(self) -> None:
        module = (ROOT / "modules" / "nf-core" / "amrfinderplus" / "run" / "main.nf").read_text()
        self.assertRegex(
            module,
            r'def organism_param = organism \? "--organism \$\{organism\} --mutation_all \$\{prefix\}-mutations\.tsv" : ""',
        )
        workflow = (ROOT / "workflows" / "isolate.nf").read_text()
        self.assertIn("meta.amrfinder_organism", workflow)
        self.assertIn("AMRFINDERPLUS_RUN", workflow)


class ModuleContainerGuardTests(unittest.TestCase):
    """AWS Batch requires a container (or job definition) on every process."""

    PROCESS_RE = re.compile(r"^process\s+([A-Za-z0-9_]+)\s*\{", re.M)
    HEADER_SPLIT_RE = re.compile(r"^\s*(input:|output:|when:|script:|stub:)\s*$", re.M)
    CONTAINER_RE = re.compile(r"^\s*container\s+", re.M)

    def test_every_module_process_declares_a_container(self) -> None:
        missing: list[str] = []
        modules_root = ROOT / "modules"
        mains = sorted(modules_root.rglob("main.nf"))
        self.assertTrue(mains, "expected process modules under modules/")
        for path in mains:
            text = path.read_text()
            matches = list(self.PROCESS_RE.finditer(text))
            self.assertTrue(matches, f"No process definition in {path.relative_to(ROOT)}")
            for i, match in enumerate(matches):
                end = matches[i + 1].start() if i + 1 < len(matches) else len(text)
                body = text[match.start() : end]
                header = self.HEADER_SPLIT_RE.split(body, maxsplit=1)[0]
                if not self.CONTAINER_RE.search(header):
                    missing.append(f"{path.relative_to(ROOT)} process {match.group(1)}")
        self.assertEqual(
            missing,
            [],
            "Processes missing a container directive (required on AWS Batch):\n" + "\n".join(missing),
        )


if __name__ == "__main__":
    os.chdir(ROOT)
    unittest.main(verbosity=2)
