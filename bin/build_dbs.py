#!/usr/bin/env python3
"""Download upstream isolate databases and pack them into the TreeTopFlow tar.gz layout.

Writes <outdir>/<db>/<version>/<file>.tar.gz plus an md5 sidecar. Does not upload to S3.

Layout matches pipeline params:
  s3://codonyat/refdb/public/<db>/<version>/<file>.tar.gz
  chewbbaca/<scheme>/<version>/<file>.tar.gz  (bring-your-own; not published)
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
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
        "licence": "CC-BY 4.0 (Bakta database, Zenodo 10.5281/zenodo.14916843)",
        "repack": True,
        "inner_name": "bakta",
        "xz": True,
    },
    "bakta_full": {
        "version": "6.0",
        "filename": "bakta-full-6.0.tar.gz",
        "source": "https://zenodo.org/records/14916843/files/db.tar.gz?download=1",
        "licence": "CC-BY 4.0 (Bakta database, Zenodo 10.5281/zenodo.14916843)",
        "repack": True,
        "inner_name": "bakta",
    },
    "amrfinderplus": {
        "version": "2026-10-29.1",
        "major": "4.2",
        "filename": "amrfinderplus-2026-10-29.1.tar.gz",
        "source": "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-10-29.1/",
        "licence": "Public domain (US Government work, NCBI)",
        "amrfinder_dir": True,
    },
    "chewbbaca_cgMLST1748": {
        "version": "moura2016",
        "filename": "cgMLST1748-moura2016.tar.gz",
        "source": "https://chewbbaca.online/api/NS/api/",
        "licence": "Institut Pasteur BIGSdb-Lm cgMLST (Moura et al. 2016); consult Pasteur BIGSdb terms. chewBBACA is GPL-3.0.",
        "chewbbaca": True,
        "chewiens": True,
        "scheme": "cgMLST1748",
        "species_name": "Listeria monocytogenes",
        "species_id": "18",
        "schema_name": "cgMLST",
        "ptf": "Listeria_monocytogenes.trn",
        "fallback": "Chewie-NS species 18 schema 1 (name cgMLST) zip?request_type=download; pack as cgMLST1748/moura2016",
        "n_loci": 1748,
    },
    "chewbbaca_enterobase_senterica": {
        "version": "cgmlst_v2",
        "filename": "enterobase_senterica-cgmlst_v2.tar.gz",
        "source": "https://enterobase.warwick.ac.uk/schemes/Salmonella.cgMLSTv2/",
        "licence": "Enterobase data policy (Warwick); cite Alikhan et al. / Achtman cgMLST. chewBBACA is GPL-3.0.",
        "chewbbaca": True,
        "enterobase": True,
        "scheme": "enterobase_senterica",
        "species_name": "Salmonella enterica",
        "schema_name": "Salmonella.cgMLSTv2",
        "ptf": "Salmonella_enterica.trn",
        "fallback": "https://enterobase.warwick.ac.uk/schemes/Salmonella.cgMLSTv2/ (3002 loci) via chewBBACA PrepExternalSchema",
        "n_loci": 3002,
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
        return json.loads(response.read().decode("utf-8"))


def jsonld_value(node: object, *keys: str) -> str:
    """Return a scalar from a Chewie-NS JSON-LD {type,value} object or a plain field."""
    current: object = node
    for key in keys:
        if not isinstance(current, dict):
            return ""
        current = current.get(key)
    if current is None:
        return ""
    if isinstance(current, dict) and "value" in current:
        current = current["value"]
    return str(current).strip()


def jsonld_id(uri: str) -> str:
    return uri.rstrip("/").split("/")[-1] if uri else ""


def chewiens_records(payload: object) -> list[dict]:
    if isinstance(payload, list):
        return [item for item in payload if isinstance(item, dict)]
    if isinstance(payload, dict):
        for key in ("data", "species", "schemas", "message"):
            value = payload.get(key)
            if isinstance(value, list):
                return [item for item in value if isinstance(item, dict)]
    return []


def find_chewiens_species(items: list[dict], spec: dict) -> str | None:
    """Match Chewie-NS species by id and/or scientific name (JSON-LD aware)."""
    want_name = (spec.get("species_name") or "").strip().lower()
    want_id = str(spec.get("species_id") or "").strip()
    for item in items:
        name = jsonld_value(item, "name").lower()
        uri = jsonld_value(item, "species") or jsonld_value(item, "id")
        species_id = jsonld_id(uri) or str(item.get("id") or item.get("species_id") or "").strip()
        if want_id and species_id != want_id:
            continue
        if want_name and name != want_name:
            continue
        if species_id:
            return species_id
    return None


def find_chewiens_schema(items: list[dict], spec: dict) -> str | None:
    """Match a Chewie-NS schema by name. Never fall back to schema_items[0]."""
    want_name = (spec.get("schema_name") or "").strip().lower()
    if not want_name:
        return None
    for item in items:
        name = jsonld_value(item, "name").lower()
        uri = jsonld_value(item, "schemas") or jsonld_value(item, "id")
        schema_id = jsonld_id(uri) or str(item.get("id") or item.get("schema_id") or "").strip()
        if name == want_name and schema_id:
            return schema_id
    return None


def is_zip_file(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size < 4:
        return False
    with path.open("rb") as handle:
        magic = handle.read(4)
    return magic[:2] == b"PK"


def unzip_archive(archive: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as zf:
        zf.extractall(dest)


def gunzip_file(src: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rb") as hin, dest.open("wb") as hout:
        shutil.copyfileobj(hin, hout)


def ptf_url(spec: dict) -> str:
    return PTF_BASE + spec.get("ptf", "")


def download_ptf(spec: dict, dest_dir: Path) -> Path:
    name = spec.get("ptf") or ""
    if not name:
        raise SystemExit("chewBBACA spec is missing ptf")
    dest = dest_dir / name
    download(ptf_url(spec), dest)
    return dest


def chewie_bin() -> str | None:
    return shutil.which("chewie") or shutil.which("chewBBACA.py")


def pack_chewbbaca(spec: dict, dest: Path, work: Path) -> None:
    """Pack a chewBBACA schema as a single top-level scheme directory plus .trn.

    Listeria: Chewie-NS zip (`?request_type=download`). Does not call DownloadSchema
    (chewBBACA 3.3.10 raises JSONDecodeError on Chewie-NS JSON-LD).
    Salmonella: public EnteroBase cgMLST v2 allele listing + PrepExternalSchema.
    Chewie-NS Salmonella only has wgMLST, so it is not used.
    """
    work.mkdir(parents=True, exist_ok=True)
    extracted = work / "schema"
    packed = False
    if spec.get("chewiens"):
        packed = try_chewiens_zip(spec, extracted)
    elif spec.get("enterobase"):
        packed = try_enterobase_schema(spec, extracted, work)
    if not packed:
        raise SystemExit(
            "Could not download chewBBACA schema "
            f"{spec.get('scheme')}. {spec.get('fallback')}. "
            f"Prodigal training file: {ptf_url(spec)}"
        )
    inner = flatten_extracted(extracted)
    download_ptf(spec, inner)
    pack_directory(inner, dest, spec.get("scheme") or "schema")


def try_chewiens_zip(spec: dict, dest: Path) -> bool:
    """Download a Chewie-NS schema zip. Match species id + schema name; parse JSON-LD."""
    try:
        listing = json_get(CHEWIENS_BASE.rstrip("/") + "/species/list")
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS species list failed: {exc}", file=sys.stderr)
        return False
    species_id = find_chewiens_species(chewiens_records(listing), spec)
    if not species_id:
        print(
            f"Chewie-NS has no species matching id={spec.get('species_id')!r} "
            f"name={spec.get('species_name')!r}",
            file=sys.stderr,
        )
        return False
    try:
        schemas = json_get(CHEWIENS_BASE.rstrip("/") + f"/species/{species_id}/schemas")
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS schema list failed: {exc}", file=sys.stderr)
        return False
    schema_id = find_chewiens_schema(chewiens_records(schemas), spec)
    if not schema_id:
        print(
            f"Chewie-NS species {species_id} has no schema named {spec.get('schema_name')!r} "
            "(not falling back to schema_items[0])",
            file=sys.stderr,
        )
        return False
    zip_url = (
        CHEWIENS_BASE.rstrip("/")
        + f"/species/{species_id}/schemas/{schema_id}/zip?request_type=download"
    )
    zip_path = dest.parent / "schema.zip"
    try:
        download(zip_url, zip_path)
        if not is_zip_file(zip_path):
            preview = zip_path.read_bytes()[:200]
            print(
                f"Chewie-NS zip is not a ZIP archive ({zip_url}); "
                f"bare /zip returns a JSON list. First bytes: {preview!r}",
                file=sys.stderr,
            )
            return False
        dest.mkdir(parents=True, exist_ok=True)
        unzip_archive(zip_path, dest)
        return True
    except Exception as exc:  # noqa: BLE001
        print(f"Chewie-NS zip download failed ({zip_url}): {exc}", file=sys.stderr)
        return False


def enterobase_allele_files(names: list[str]) -> list[str]:
    files = []
    for name in names:
        lower = name.lower()
        if lower in {"*", "parent directory"}:
            continue
        if lower.endswith((".fasta.gz", ".fa.gz", ".fasta", ".fa")):
            files.append(name)
    return files


def log_dropped_loci(schema_dir: Path, spec: dict, search_dirs: list[Path] | None = None) -> list[str]:
    """Log loci dropped by PrepExternalSchema (e.g. STMMW_11461 had 0 valid CDS)."""
    roots: list[Path] = [schema_dir, schema_dir.parent]
    if search_dirs:
        roots.extend(search_dirs)
    seen: set[Path] = set()
    dropped: list[str] = []
    candidates: list[Path] = []
    for root in roots:
        if root in seen or not root.exists():
            continue
        seen.add(root)
        candidates.extend(
            [
                root / f"{schema_dir.name}_invalid_loci.txt",
                root / f"{schema_dir.name}_invalid_genes.txt",
                *sorted(root.glob("*invalid_loci.txt")),
                *sorted(root.glob("*invalid_genes.txt")),
            ]
        )
    for path in candidates:
        if path.is_file():
            dropped = [line.strip() for line in path.read_text().splitlines() if line.strip()]
            break
    if not dropped:
        stats_files: list[Path] = []
        for root in seen:
            stats_files.extend(sorted(root.glob("*summary_stats.tsv")))
        for stats in stats_files:
            with stats.open() as handle:
                header = handle.readline()
                cols = header.rstrip("\n").split("\t")
                try:
                    valid_idx = next(i for i, col in enumerate(cols) if "valid" in col.lower())
                    id_idx = 0
                except StopIteration:
                    continue
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) > valid_idx and parts[valid_idx] in {"0", "0.0"}:
                        dropped.append(parts[id_idx])
    fasta_count = sum(
        1
        for path in schema_dir.iterdir()
        if path.is_file() and path.suffix.lower() in {".fasta", ".fa"}
    )
    expected = spec.get("n_loci")
    print(
        f"PrepExternalSchema kept {fasta_count} of {expected} loci; dropped {len(dropped)}",
        file=sys.stderr,
    )
    for locus in dropped:
        print(f"PrepExternalSchema dropped locus {locus} (0 valid CDS)", file=sys.stderr)
    return dropped


def try_enterobase_schema(spec: dict, dest: Path, work: Path) -> bool:
    """Download EnteroBase cgMLST v2 allele FASTAs and run chewBBACA PrepExternalSchema."""
    listing_url = spec["source"]
    listing_url = listing_url if listing_url.endswith("/") else f"{listing_url}/"
    try:
        with urllib.request.urlopen(listing_url) as response:
            html = response.read().decode("utf-8", errors="replace")
    except Exception as exc:  # noqa: BLE001
        print(f"EnteroBase listing failed ({listing_url}): {exc}", file=sys.stderr)
        return False
    files = enterobase_allele_files(relative_ftp_files(html))
    if not files:
        print(f"No allele FASTA files listed at {listing_url}", file=sys.stderr)
        return False
    alleles = work / "alleles"
    alleles.mkdir(parents=True, exist_ok=True)
    for name in files:
        raw = alleles / name
        try:
            download(urljoin(listing_url, name), raw)
        except Exception as exc:  # noqa: BLE001
            print(f"EnteroBase allele download failed ({name}): {exc}", file=sys.stderr)
            return False
        if name.lower().endswith(".gz"):
            gunzip_file(raw, alleles / Path(name).stem)
            raw.unlink()
    ptf_path = download_ptf(spec, work)
    chewie = chewie_bin()
    if not chewie:
        print(
            "chewBBACA (`chewie`) is required to run PrepExternalSchema on the EnteroBase listing",
            file=sys.stderr,
        )
        return False
    adapted = work / "adapted"
    cmd = [
        chewie,
        "PrepExternalSchema",
        "-g",
        str(alleles),
        "-o",
        str(adapted),
        "--ptf",
        str(ptf_path),
    ]
    try:
        run(cmd)
    except Exception as exc:  # noqa: BLE001
        print(f"{chewie} PrepExternalSchema failed: {exc}", file=sys.stderr)
        return False
    if not adapted.exists():
        print(f"PrepExternalSchema produced no output at {adapted}", file=sys.stderr)
        return False
    inner = flatten_extracted(adapted)
    log_dropped_loci(inner, spec, search_dirs=[work, adapted.parent])
    if dest.exists():
        shutil.rmtree(dest)
    shutil.copytree(inner, dest)
    return True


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
        "--build_dbs_only",
        dest="only",
        default="",
        help=(
            "Comma-separated subset: kraken2,checkm2,bakta_light,bakta_full,amrfinderplus,"
            "chewbbaca_cgMLST1748,chewbbaca_enterobase_senterica. "
            "--build_dbs_only is an alias of --only (the Nextflow param name)."
        ),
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
