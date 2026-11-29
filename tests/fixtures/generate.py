#!/usr/bin/env python3
"""Create tiny FASTQs, stub tar.gz databases, and stub_bin wrappers. No credentials, no real reads."""
from __future__ import annotations

import gzip
import stat
import tarfile
from io import BytesIO
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures"
READS = FIXTURES / "reads"
DBS = FIXTURES / "dbs"
STUB_BIN = ROOT / "tests" / "stub_bin"

READ = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n"
QUAL = b"IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"


def write_fastq(path: Path, sample: str, mate: int, n: int = 4) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as handle:
        for i in range(n):
            handle.write(f"@{sample}.{i+1}/{mate}\n".encode())
            handle.write(READ)
            handle.write(b"+\n")
            handle.write(QUAL)


def write_tar(path: Path, files: dict[str, bytes]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path, "w:gz") as tar:
        for name, payload in files.items():
            info = tarfile.TarInfo(name=name)
            info.size = len(payload)
            tar.addfile(info, BytesIO(payload))


def write_stub(name: str, body: str) -> None:
    STUB_BIN.mkdir(parents=True, exist_ok=True)
    path = STUB_BIN / name
    path.write_text("#!/bin/bash\n" + body.rstrip() + "\n")
    path.chmod(0o755)


def main() -> None:
    for sample in ("ERR022075", "SRR1966441"):
        write_fastq(READS / f"{sample}_1.fastq.gz", sample, 1)
        write_fastq(READS / f"{sample}_2.fastq.gz", sample, 2)

    (FIXTURES / "samplesheet.csv").write_text(
        "sample,fastq_1,fastq_2,species\n"
        "ERR022075,tests/fixtures/reads/ERR022075_1.fastq.gz,tests/fixtures/reads/ERR022075_2.fastq.gz,Listeria monocytogenes\n"
        "SRR1966441,tests/fixtures/reads/SRR1966441_1.fastq.gz,tests/fixtures/reads/SRR1966441_2.fastq.gz,\n"
    )

    # Flat archives so nf-core/untar stub stages files into ${prefix}/ (else branch).
    write_tar(
        DBS / "kraken2.tar.gz",
        {
            "hash.k2d": b"stub",
            "opts.k2d": b"stub",
            "taxo.k2d": b"stub",
        },
    )
    write_tar(DBS / "checkm2.tar.gz", {"uniref100.KO.1.dmnd": b"STUB"})
    write_tar(
        DBS / "bakta.tar.gz",
        {
            "version.json": b'{"db":{"version":"6.0","type":"light-stub"}}\n',
            "bakta.db": b"stub",
        },
    )
    # Raw NCBI layout: sequences/TSVs only, no BLAST/HMM indexes.
    write_tar(
        DBS / "amrfinderplus.tar.gz",
        {
            "AMRProt": b"stub",
            "AMR.LIB": b"stub",
            "AMRProt.fa": b">stub\nM\n",
            "AMR_DNA-Escherichia.fa": b">stub\nATG\n",
            "version.txt": b"2026-10-29.1\n",
        },
    )
    # Pre-indexed layout: BLAST protein, BLAST nucleotide, and HMMER indexes present.
    write_tar(
        DBS / "amrfinderplus_indexed.tar.gz",
        {
            "AMRProt": b"stub",
            "AMR.LIB": b"stub",
            "AMRProt.fa": b">stub\nM\n",
            "AMR_DNA-Escherichia.fa": b">stub\nATG\n",
            "AMRProt.phr": b"stub",
            "AMRProt.pin": b"stub",
            "AMRProt.psq": b"stub",
            "AMR_DNA-Escherichia.nin": b"stub",
            "AMR_DNA-Escherichia.nhr": b"stub",
            "AMR_DNA-Escherichia.nsq": b"stub",
            "AMR.LIB.h3m": b"stub",
            "AMR.LIB.h3i": b"stub",
            "AMR.LIB.h3f": b"stub",
            "AMR.LIB.h3p": b"stub",
            "version.txt": b"2026-10-29.1\n",
        },
    )
    write_tar(
        DBS / "chewbbaca_cgMLST1748.tar.gz",
        {
            "lmo0001.fasta": b">lmo0001_1\nATGAAATAA\n",
            "short.fasta": b">lmo0001_1\nATGAAA\n",
        },
    )
    write_tar(
        DBS / "chewbbaca_enterobase_senterica.tar.gz",
        {
            "SE0001.fasta": b">SE0001_1\nATGAAATAA\n",
            "short.fasta": b">SE0001_1\nATGAAA\n",
        },
    )

    write_stub("fastp", 'echo "fastp 1.4.0"\nexit 0')
    write_stub("shovill", 'echo "shovill 1.1.0"\nexit 0')
    write_stub(
        "quast.py",
        'echo "QUAST v5.3.0"\nexit 0',
    )
    write_stub("checkm2", 'echo "1.1.0"\nexit 0')
    write_stub("kraken2", 'echo "Kraken version 2.1.3"\nexit 0')
    write_stub("pigz", 'echo "pigz 2.8"\nexit 0')
    write_stub("bakta", 'echo "bakta 1.11.4"\nexit 0')
    write_stub("mlst", 'echo "mlst 2.25.0"\nexit 0')
    write_stub(
        "amrfinder",
        """
if [[ " $* " == *" --version "* ]] || [[ "$1" == "--version" ]]; then
    echo "4.2.7"
    exit 0
fi
if [[ " $* " == *" --database_version "* ]]; then
    echo "Database version: 2026-10-29.1"
    exit 0
fi
echo "4.2.7"
exit 0
""",
    )
    write_stub(
        "amrfinder_index",
        """
dir="${1:-.}"
if [[ ! -d "$dir" ]]; then
    echo "amrfinder_index: not a directory: $dir" >&2
    exit 1
fi
touch "$dir/AMRProt.phr" "$dir/AMRProt.pin" "$dir/AMRProt.psq"
if compgen -G "$dir/AMR_DNA-"*.fa > /dev/null; then
    for fa in "$dir"/AMR_DNA-*.fa; do
        base="${fa%.fa}"
        touch "${base}.nin" "${base}.nhr" "${base}.nsq"
    done
else
    touch "$dir/AMR_DNA-Escherichia.nin"
fi
touch "$dir/AMR.LIB.h3m" "$dir/AMR.LIB.h3i" "$dir/AMR.LIB.h3f" "$dir/AMR.LIB.h3p"
exit 0
""",
    )
    write_stub("hamronize", 'echo "hamronize 1.1.9"\nexit 0')
    write_stub("multiqc", 'echo "multiqc, version 1.35"\nexit 0')
    write_stub("lissero", 'echo "LisSero 0.4.9"\nexit 0')
    write_stub("sistr", 'echo "sistr_cmd 1.1.1"\nexit 0')
    write_stub("SeqSero2_package.py", 'echo "SeqSero2_package.py 1.2.1"\nexit 0')
    write_stub("ectyper", 'echo "ectyper 1.0.0"\nexit 0')
    write_stub("kleborate", 'echo "Kleborate v2.1.0"\nexit 0')
    write_stub("chewie", 'echo "chewBBACA version: 3.3.10"\nexit 0')
    print(f"Wrote fixtures under {FIXTURES} and {STUB_BIN}")


if __name__ == "__main__":
    main()
