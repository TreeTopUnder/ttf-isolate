#!/usr/bin/env python3
"""Download upstream isolate databases and pack them into the TreeTopFlow tar.gz layout.

Writes <outdir>/<db>/<version>/<file>.tar.gz plus an md5 sidecar. Does not upload to S3.

Layout matches pipeline params:
  s3://codonyat/refdb/public/<db>/<version>/<file>.tar.gz
"""
from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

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
        "filename": "amrfinderplus-2026-10-29.1.tar.gz",
        "source": "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/",
        "licence": "NCBI public domain / US government work",
        "amrfinder_dir": True,
    },
}

S3_DB_NAME = {
    "kraken2": "kraken2",
    "checkm2": "checkm2",
    "bakta_light": "bakta",
    "bakta_full": "bakta",
    "amrfinderplus": "amrfinderplus",
}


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


def pack_amrfinder(url: str, dest: Path, work: Path) -> None:
    """Mirror the NCBI latest/ directory and tar it."""
    listing_dir = work / "amrfinderplus"
    listing_dir.mkdir(parents=True)
    # Fetch directory listing and download files (not subdirs).
    with urllib.request.urlopen(url) as response:
        html = response.read().decode("utf-8", errors="replace")
    names = sorted(set(re_hrefs(html)))
    files = [
        name
        for name in names
        if name
        and not name.startswith("?")
        and not name.startswith("/")
        and not name.endswith("/")
        and name not in {"Parent Directory"}
    ]
    if not files:
        raise SystemExit(f"No files listed at {url}")
    for name in files:
        download(url.rstrip("/") + "/" + name, listing_dir / name)
    pack_directory(listing_dir, dest, "amrfinderplus")


def re_hrefs(html: str) -> list[str]:
    import re

    return re.findall(r'href="([^"]+)"', html)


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


def build_one(key: str, spec: dict, outdir: Path, work: Path) -> Path:
    db_name = S3_DB_NAME[key]
    version = spec["version"]
    filename = spec["filename"]
    dest = outdir / db_name / version / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if spec.get("amrfinder_dir"):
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
        help="Comma-separated subset: kraken2,checkm2,bakta_light,bakta_full,amrfinderplus",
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
            dest = outdir / S3_DB_NAME[key] / spec["version"] / spec["filename"]
            print(f"{key}\t{spec['source']}\t{dest}")
        return 0

    with tempfile.TemporaryDirectory(prefix="ttf-isolate-dbs-") as tmp:
        work = Path(tmp)
        for key in wanted:
            build_one(key, DBS[key], outdir, work)
    return 0


if __name__ == "__main__":
    sys.exit(main())
