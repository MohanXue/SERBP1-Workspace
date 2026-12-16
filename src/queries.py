from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

DRIVE_SERBP1_HUMAN_ID = "1QpcROYON91dPosyh8Fuuz337Kd_o4Kie"
EXPECTED_FULL_LEN = 402
EXPECTED_CONSERVED_SEQ = "GRGDGFDSRGKREFDRHSGSDRSGLKHEDKRGGSGSHNWGTVKDEL"
EXPECTED_CONSERVED_START = 180  # 1-based inclusive
EXPECTED_CONSERVED_END = 225    # 1-based inclusive


@dataclass(frozen=True)
class QuerySpec:
    name: str
    fasta_path: Path
    sequence: str
    length: int
    matrix: str
    gapopen: int
    gapextend: int
    word_size: int | None
    seg: str
    comp_based_stats: str
    evalue: float


def load_and_clean_drive_fasta(raw_path: Path, drive_file_id: str = DRIVE_SERBP1_HUMAN_ID) -> tuple[str, str]:
    """Download the reference FASTA from Google Drive if needed and fix missing '>' / whitespace."""
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    if not raw_path.exists() or raw_path.stat().st_size == 0:
        subprocess.run(
            ["gdrive", "readonly", "download", drive_file_id, "--out", str(raw_path)],
            check=True,
        )

    lines = [line.strip() for line in raw_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty FASTA file at {raw_path}")

    header = lines[0]
    if not header.startswith(">"):
        header = ">" + header

    seq = "".join(lines[1:]).replace(" ", "").upper()
    if len(seq) != EXPECTED_FULL_LEN:
        raise ValueError(f"Expected SERBP1_HUMAN Isoform 2 length {EXPECTED_FULL_LEN}, got {len(seq)}")
    if not (seq.startswith("MPGHLQEGFG") and seq.endswith("DPEAFPALA")):
        raise ValueError("SERBP1_HUMAN sequence boundary check failed")

    return header, seq


def prepare_queries(cache_dir: Path) -> dict[str, QuerySpec]:
    """Prepare validated full-length and conserved-region query FASTAs and parameters."""
    raw_path = cache_dir / "raw_SERBP1_HUMAN.fasta"
    header, full_seq = load_and_clean_drive_fasta(raw_path)

    conserved_seq = full_seq[EXPECTED_CONSERVED_START - 1 : EXPECTED_CONSERVED_END]
    if conserved_seq != EXPECTED_CONSERVED_SEQ:
        raise ValueError(
            f"Expected 180-225 sequence {EXPECTED_CONSERVED_SEQ}, got {conserved_seq}"
        )

    queries_dir = cache_dir / "queries"
    queries_dir.mkdir(parents=True, exist_ok=True)

    full_fasta = queries_dir / "full_1_402.fasta"
    full_fasta.write_text(f"{header}\n{full_seq}\n", encoding="utf-8")

    seg_header = ">SERBP1_HUMAN_Isoform2_180_225 Q8NC51-2 residues 180-225 (46 aa)"
    seg_fasta = queries_dir / "conserved_180_225.fasta"
    seg_fasta.write_text(f"{seg_header}\n{conserved_seq}\n", encoding="utf-8")

    return {
        "full_1_402": QuerySpec(
            name="full_1_402",
            fasta_path=full_fasta,
            sequence=full_seq,
            length=len(full_seq),
            matrix="BLOSUM62",
            gapopen=11,
            gapextend=1,
            word_size=None,  # standard blastp default (3)
            seg="yes",
            comp_based_stats="2",
            evalue=1e-3,
        ),
        "conserved_180_225": QuerySpec(
            name="conserved_180_225",
            fasta_path=seg_fasta,
            sequence=conserved_seq,
            length=len(conserved_seq),
            matrix="BLOSUM45",
            gapopen=15,
            gapextend=2,
            word_size=2,
            seg="no",
            comp_based_stats="0",
            evalue=0.5,
        ),
    }
