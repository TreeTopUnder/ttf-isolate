#!/usr/bin/env python3
"""Download upstream isolate databases and pack them into the TreeTopFlow tar.gz layout.

Writes <outdir>/<db>/<version>/<file>.tar.gz plus an md5 sidecar. Does not upload to S3.

Layout matches pipeline params:
  s3://codonyat/refdb/public/<db>/<version>/<file>.tar.gz
  s3://codonyat/refdb/public/chewbbaca/<scheme>/<version>/<file>.tar.gz
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path
from urllib.parse import urljoin

DBS = {
    "kraken2": {
        "version": "k2_standard_16_GB_20261022",
        "filename": "k2_standard_16_GB_20261022.tar.gz",
        "source": "https://genome-idx.s3.amazonaws.com/kraken/k2_standard_16_GB_20261022.tar.gz",
        "licence": "Kraken 2 MIT; RefSeq/UniVec sequences retain NCBI licences",
        "repack": False,
    },
    "checkm2": {
        "version": "1.1.0",
        "filename": "checkm2-1.1.0.tar.gz",
        "source": "https://zenodo.org/records/14897628/files/checkm2_database.tar.gz?download=1",
        "licence": "CC-BY-4.0 (Zenodo 10.5281/zenodo.14897628)",
        "repack": True,
        "inner_name": "checkm2",
    },
    "bakta_light": {
        "version": "6.0",
        "filename": "bakta-light-6.0.tar.gz",
        "source": "https://zenodo.org/records/14916843/files/db-light.tar.xz?download=1",
        "licence": "CC-BY-NC 4.0 (Bakta database, Zenodo 10.5281/zenodo.14916843)",
        "repack": True,
        "inner_name": "bakta",
        "xz": True,
    },
    "bakta_full": {
        "version": "6.0",
        "filename": "bakta-full-6.0.tar.gz",
        "source": "https://zenodo.org/records/14916843/files/db.tar.gz?download=1",
        "licence": "CC-BY-NC 4.0 (Bakta database, Zenodo 10.5281/zenodo.14916843)",
        "repack": True,
        "inner_name": "bakta",
    },
    "amrfinderplus": {
        "version": "2026-10-29.1",
        "major": "4.2",
        "filename": "amrfinderplus-2026-10-29.1.tar.gz",
        "source": "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/",
        "licence": "NCBI public domain / US government work",
        "amrfinder_dir": True,
    },
    "chewbbaca_cgMLST1748": {
        "version": "moura2016",
        "filename": "cgMLST1748-moura2016.tar.gz",
        "source": "https://chewbbaca.online/api/NS/api/",
        "licence": "Institut Pasteur BIGSdb-Lm cgMLST (Moura et al. 2016); consult Pasteur BIGSdb terms. chewBBACA is GPL-3.0.",
        "chewbbaca": True,
        "scheme": "cgMLST1748",
        "species_name": "Listeria monocytogenes",
        "schema_name": "cgMLST1748",
        "ptf": "Listeria_monocytogenes.trn",
        "fallback": "https://bigsdb.pasteur.fr/listeria/ (cgMLST, 1748 loci) via chewBBACA PrepExternalSchema",
        "n_loci": 1748,
    },
    "chewbbaca_enterobase_senterica": {
        "version": "cgmlst_v2",
        "filename": "enterobase_senterica-cgmlst_v2.tar.gz",
        "source": "https://enterobase.warwick.ac.uk/schemes/Salmonella.cgMLSTv2/",
        "licence": "Enterobase data policy (Warwick); cite Alikhan et al. / Achtman cgMLST. chewBBACA is GPL-3.0.",
        "chewbbaca": True,
        "scheme": "enterobase_senterica",
        "species_name": "Salmonella enterica",
        "schema_name": "Salmonella.cgMLSTv2",
        "ptf": "Salmonella_enterica.trn",
        "fallback": "https://enterobase.warwick.ac.uk/schemes/Salmonella.cgMLSTv2/ (3002 loci) via chewBBACA PrepExternalSchema",
        "n_loci": 3002,
        "chewiens": True,
    },
}

S3_DB_NAME = {
    "kraken2": "kraken2",
    "checkm2": "checkm2",
    "bakta_light": "bakta",
    "bakta_full": "bakta",
    "amrfinderplus": "amrfinderplus",
    "chewbbaca_cgMLST1748": "chewbbaca",
    "chewbbaca_enterobase_senterica": "chewbbaca",
}

CHEWIENS_BASE = "https://chewbbaca.online/api/NS/api/"
PTF_BASE = "https://raw.githubusercontent.com/B-UMMI/chewBBACA/master/CHEWBBACA/prodigal_training_files/"


def md5_file(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url} -> {dest}", file=sys.stderr)
    with urllib.request.urlopen(url) as response, dest.open("wb") as handle:
        shutil.copyfileobj(response, handle)


def run(cmd: list[str], cwd: Path | None = None) -> None:
    subprocess.check_call(cmd, cwd=cwd)


def pack_directory(src: Path, dest: Path, inner_name: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(dest, "w:gz") as tar:
        tar.add(src, arcname=inner_name)


_HREF_RE = re.compile(r"""href=["']([^"']+)["']""", re.IGNORECASE)


def is_relative_ftp_file(href: str) -> bool:
    """True for a filename in the current FTP directory listing.

    NCBI directory pages include an absolute Parent Directory path and an
    HHS vulnerability-disclosure footer. Those must not be downloaded.
    """
    name = (href or "").strip()
    if not name or name.startswith("#") or name.startswith("?"):
        return False
    if name.endswith("/"):
        return False
    lower = name.lower()
    if lower.startswith(("http://", "https://", "ftp://", "mailto:")):
        return False
    if "://" in name:
        return False
    if name.startswith("/") or name.startswith("../"):
        return False
    if "/" in name or "\\" in name:
        return False
    if lower == "parent directory":
        return False
    return True


def relative_ftp_files(html: str) -> list[str]:
    seen: list[str] = []
    for match in _HREF_RE.finditer(html):
        href = match.group(1)
        if is_relative_ftp_file(href) and href not in seen:
            seen.append(href)
    return seen


def amrfinder_db_has_indexes(db_dir: Path) -> bool:
    """BLAST protein, BLAST nucleotide, and HMMER indexes NCBI ships after amrfinder_index."""
    db_dir = Path(db_dir)
    return (
        any(db_dir.glob("AMRProt*.p*"))
        and any(db_dir.glob("AMR_DNA-*.n*"))
        and any(db_dir.glob("AMR.LIB.h3*"))
    )


def index_amrfinder_db(db_dir: Path) -> None:
    """Build BLAST/HMM indexes so the packed archive is runnable, not just raw NCBI files."""
    db_dir = Path(db_dir)
    if amrfinder_db_has_indexes(db_dir):
        print(f"AMRFinderPlus BLAST/HMM indexes already present in {db_dir}", file=sys.stderr)
        return
    indexer = shutil.which("amrfinder_index")
    if indexer:
        run([indexer, str(db_dir)])
    else:
        updater = shutil.which("amrfinder_update")
        if not updater:
            raise SystemExit(
                "AMRFinderPlus BLAST/HMM indexes are missing and neither amrfinder_index "
                "nor amrfinder_update is on PATH. Install ncbi-amrfinderplus and rerun."
            )
        run([updater, "-d", str(db_dir)])
    if not amrfinder_db_has_indexes(db_dir):
        raise SystemExit(
            f"Indexing finished but BLAST/HMM indexes are still missing in {db_dir} "
            "(expected AMRProt*.p*, AMR_DNA-*.n*, AMR.LIB.h3*)"
        )


def pack_amrfinder(url: str, dest: Path, work: Path) -> None:
    """Mirror relative files from a pinned NCBI version folder and index them."""
    listing_dir = work / "amrfinderplus"
    listing_dir.mkdir(parents=True, exist_ok=True)
    listing_url = url if url.endswith("/") else f"{url}/"
    with urllib.request.urlopen(listing_url) as response:
        html = response.read().decode("utf-8", errors="replace")
    files = relative_ftp_files(html)
    if not files:
        raise SystemExit(f"No relative file links found at {listing_url}")
    for name in files:
        download(urljoin(listing_url, name), listing_dir / name)
    index_amrfinder_db(listing_dir)
    pack_directory(listing_dir, dest, "amrfinderplus")


def extract_archive(archive: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    if archive.name.endswith(".tar.xz") or archive.name.endswith(".txz"):
        run(["tar", "-xJf", str(archive), "-C", str(dest)])
    else:
        with tarfile.open(archive) as tar:
            tar.extractall(dest)


def flatten_extracted(extracted: Path) -> Path:
    children = [p for p in extracted.iterdir() if not p.name.startswith(".")]
    if len(children) == 1 and children[0].is_dir():
        return children[0]
    return extracted


def dest_path(outdir: Path, key: str, spec: dict) -> Path:
    db_name = S3_DB_NAME[key]
    if spec.get("scheme"):
        return outdir / db_name / spec["scheme"] / spec["version"] / spec["filename"]
    return outdir / db_name / spec["version"] / spec["filename"]


def json_get(url: str) -> object:
    with urllib.request.urlopen(url) as response:
        import json

        return json.loads(response.read().decode("utf-8"))


def pack_chewbbaca(spec: dict, dest: Path, work: Path) -> None:
    """Pack a chewBBACA schema. Prefers Chewie-NS zip; falls back to chewie CLI.

    Does not upload to S3. Requires network and, for PrepExternalSchema fallback,
    a chewBBACA (`chewie`) install.
    """
    work.mkdir(parents=True, exist_ok=True)
    extracted = work / "schema"
    packed = False
    if spec.get("species_name"):
        packed = try_chewiens_zip(spec, extracted)
    if not packed:
        packed = try_chewie_cli(spec, extracted)
    if not packed:
        raise SystemExit(
            "Could not download chewBBACA schema "
            f"{spec.get('scheme')}. Install chewBBACA (`chewie`) and retry, or pack "
            f"manually: {spec.get('fallback')}. Prodigal training file: {PTF_BASE}{spec.get('ptf', '')}"
        )
    inner = flatten_extracted(extracted)
    pack_directory(inner, dest, spec.get("scheme") or "schema")


def try_chewiens_zip(spec: dict, dest: Path) -> bool:
    species_name = (spec.get("species_name") or "").lower()
    schema_hint = (spec.get("schema_name") or spec.get("scheme") or "").lower()
    try:
        listing = json_get(CHEWIENS_BASE.rstrip("/") + "/species/list")
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS species list failed: {exc}", file=sys.stderr)
        return False
    items = listing if isinstance(listing, list) else listing.get("data") or listing.get("species") or []
    species_id = None
    for item in items:
        name = str(item.get("name") or item.get("species") or "").lower()
        if name == species_name:
            species_id = item.get("id") or item.get("species_id")
            break
    if not species_id:
        print(f"Chewie-NS has no species named {spec.get('species_name')}", file=sys.stderr)
        return False
    try:
        schemas = json_get(CHEWIENS_BASE.rstrip("/") + f"/species/{species_id}/schemas")
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS schema list failed: {exc}", file=sys.stderr)
        return False
    schema_items = schemas if isinstance(schemas, list) else schemas.get("data") or schemas.get("schemas") or []
    schema_id = None
    for item in schema_items:
        name = str(item.get("name") or item.get("schema_name") or "").lower()
        if schema_hint in name or name in schema_hint:
            schema_id = item.get("id") or item.get("schema_id")
            break
    if schema_id is None and schema_items:
        schema_id = schema_items[0].get("id") or schema_items[0].get("schema_id")
    if not schema_id:
        return False
    zip_url = CHEWIENS_BASE.rstrip("/") + f"/species/{species_id}/schemas/{schema_id}/zip"
    zip_path = dest.parent / "schema.zip"
    try:
        download(zip_url, zip_path)
        dest.mkdir(parents=True, exist_ok=True)
        run(["unzip", "-q", str(zip_path), "-d", str(dest)])
        return True
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS zip download failed ({zip_url}): {exc}", file=sys.stderr)
        return False


def try_chewie_cli(spec: dict, dest: Path) -> bool:
    chewie = shutil.which("chewie") or shutil.which("chewBBACA.py")
    if not chewie:
        return False
    dest.mkdir(parents=True, exist_ok=True)
    cmd = [chewie, "DownloadSchema", "-sp", spec.get("species_name", ""), "-sc", spec.get("schema_name", ""), "-o", str(dest)]
    try:
        run(cmd)
        return True
    except Exception as exc:  # noqa: BLE001
        print(f"{chewie} DownloadSchema failed: {exc}", file=sys.stderr)
        return False


def build_one(key: str, spec: dict, outdir: Path, work: Path) -> Path:
    filename = spec["filename"]
    dest = dest_path(outdir, key, spec)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if spec.get("chewbbaca"):
        pack_chewbbaca(spec, dest, work / key)
    elif spec.get("amrfinder_dir"):
        pack_amrfinder(spec["source"], dest, work / key)
    elif not spec.get("repack"):
        download(spec["source"], dest)
    else:
        raw = work / key / Path(spec["source"].split("?")[0]).name
        download(spec["source"], raw)
        extracted = work / key / "extracted"
        extract_archive(raw, extracted)
        inner = flatten_extracted(extracted)
        pack_directory(inner, dest, spec.get("inner_name") or db_name)
    sidecar = dest.with_suffix(dest.suffix + ".md5") if dest.suffix == ".gz" else Path(str(dest) + ".md5")
    # Write <file>.tar.gz.md5
    sidecar = Path(str(dest) + ".md5")
    digest = md5_file(dest)
    sidecar.write_text(f"{digest}  {dest.name}\n")
    print(f"Wrote {dest} md5={digest}", file=sys.stderr)
    return dest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path, help="Local output root (NOT an s3:// path)")
    parser.add_argument(
        "--only",
        default="",
        help="Comma-separated subset: kraken2,checkm2,bakta_light,bakta_full,amrfinderplus,chewbbaca_cgMLST1748,chewbbaca_enterobase_senterica",
    )
    parser.add_argument("--dry-run", action="store_true", help="Print planned downloads and exit")
    args = parser.parse_args(argv)

    raw_outdir = str(args.outdir)
    if raw_outdir.startswith("s3:") or raw_outdir.startswith("S3:"):
        raise SystemExit("Refusing to write to S3. Pass a local --outdir.")
    outdir = args.outdir.expanduser().resolve()
    wanted = [item.strip() for item in args.only.split(",") if item.strip()] or list(DBS)
    unknown = [item for item in wanted if item not in DBS]
    if unknown:
        raise SystemExit(f"Unknown database keys: {unknown}. Choose from {list(DBS)}")

    if args.dry_run:
        for key in wanted:
            spec = DBS[key]
            dest = dest_path(outdir, key, spec)
            extra = ""
            if spec.get("chewbbaca"):
                extra = f"\tchewbbaca scheme={spec.get('scheme')} n_loci={spec.get('n_loci')} fallback={spec.get('fallback')}"
            print(f"{key}\t{spec['source']}\t{dest}{extra}")
        return 0

    with tempfile.TemporaryDirectory(prefix="ttf-isolate-dbs-") as tmp:
        work = Path(tmp)
        for key in wanted:
            build_one(key, DBS[key], outdir, work)
    return 0


if __name__ == "__main__":
    sys.exit(main())
