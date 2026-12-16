from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path

DRIVE_SERBP1_HUMAN_ID = "1QpcROYON91dPosyh8Fuuz337Kd_o4Kie"
DRIVE_STM1_YEAST_ID = "1bglHbyeP8JJVqmHoqakLMcbMfKn8i1FB"


@dataclass(frozen=True)
class TargetConfig:
    target_id: str
    file_prefix: str
    results_subdir: str
    tsv_subdir: str
    full_key: str
    seg_key: str
    seg_summary_prefix: str
    drive_file_id: str
    raw_filename: str
    expected_full_len: int
    expected_prefix: str
    expected_suffix: str
    conserved_start: int  # 1-based inclusive
    conserved_end: int    # 1-based inclusive
    expected_conserved_seq: str
    seg_header: str


TARGETS: dict[str, TargetConfig] = {
    "serbp1": TargetConfig(
        target_id="serbp1",
        file_prefix="SERBP1_human",
        results_subdir="serbp1_human",
        tsv_subdir="tsv",
        full_key="full_1_402",
        seg_key="conserved_180_225",
        seg_summary_prefix="seg180_225",
        drive_file_id=DRIVE_SERBP1_HUMAN_ID,
        raw_filename="raw_SERBP1_HUMAN.fasta",
        expected_full_len=402,
        expected_prefix="MPGHLQEGFG",
        expected_suffix="DPEAFPALA",
        conserved_start=180,
        conserved_end=225,
        expected_conserved_seq="GRGDGFDSRGKREFDRHSGSDRSGLKHEDKRGGSGSHNWGTVKDEL",
        seg_header=">SERBP1_HUMAN_Isoform2_180_225 Q8NC51-2 residues 180-225 (46 aa)",
    ),
    "stm1": TargetConfig(
        target_id="stm1",
        file_prefix="STM1_yeast",
        results_subdir="stm1_yeast",
        tsv_subdir="tsv_stm1",
        full_key="full_1_273",
        seg_key="conserved_70_120",
        seg_summary_prefix="seg70_120",
        drive_file_id=DRIVE_STM1_YEAST_ID,
        raw_filename="raw_STM1_YEAST.fasta",
        expected_full_len=273,
        expected_prefix="MSNPFDLLGN",
        expected_suffix="VSNLPSLA",
        conserved_start=70,
        conserved_end=120,
        expected_conserved_seq="NNRSKDVTDSATTKKSNTRRATDRHSRTGKTDTKKKVNQGWGDDKKELSAE",
        seg_header=">STM1_YEAST_70_120 P39015 residues 70-120 (51 aa)",
    ),
}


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


def get_target_config(target: str) -> TargetConfig:
    key = target.lower()
    if key not in TARGETS:
        raise ValueError(f"Unknown target '{target}'. Expected one of: {', '.join(TARGETS)}")
    return TARGETS[key]


def load_and_clean_drive_fasta(raw_path: Path, cfg: TargetConfig) -> tuple[str, str]:
    """Download the reference FASTA from Google Drive if needed and fix missing '>' / whitespace."""
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    if not raw_path.exists() or raw_path.stat().st_size == 0:
        subprocess.run(
            ["gdrive", "readonly", "download", cfg.drive_file_id, "--out", str(raw_path)],
            check=True,
        )

    lines = [line.strip() for line in raw_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty FASTA file at {raw_path}")

    header = lines[0]
    if not header.startswith(">"):
        header = ">" + header

    seq = "".join(lines[1:]).replace(" ", "").upper()
    if len(seq) != cfg.expected_full_len:
        raise ValueError(f"Expected {cfg.file_prefix} length {cfg.expected_full_len}, got {len(seq)}")
    if not (seq.startswith(cfg.expected_prefix) and seq.endswith(cfg.expected_suffix)):
        raise ValueError(f"{cfg.file_prefix} sequence boundary check failed")

    return header, seq


def prepare_queries(cache_dir: Path, target: str = "serbp1") -> dict[str, QuerySpec]:
    """Prepare validated full-length and conserved-region query FASTAs and parameters."""
    cfg = get_target_config(target)
    raw_path = cache_dir / cfg.raw_filename
    header, full_seq = load_and_clean_drive_fasta(raw_path, cfg)

    conserved_seq = full_seq[cfg.conserved_start - 1 : cfg.conserved_end]
    if conserved_seq != cfg.expected_conserved_seq:
        raise ValueError(
            f"Expected {cfg.conserved_start}-{cfg.conserved_end} sequence "
            f"{cfg.expected_conserved_seq}, got {conserved_seq}"
        )

    queries_dir = cache_dir / "queries"
    queries_dir.mkdir(parents=True, exist_ok=True)

    full_fasta = queries_dir / f"{cfg.full_key}.fasta"
    full_fasta.write_text(f"{header}\n{full_seq}\n", encoding="utf-8")

    seg_fasta = queries_dir / f"{cfg.seg_key}.fasta"
    seg_fasta.write_text(f"{cfg.seg_header}\n{conserved_seq}\n", encoding="utf-8")

    return {
        cfg.full_key: QuerySpec(
            name=cfg.full_key,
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
        cfg.seg_key: QuerySpec(
            name=cfg.seg_key,
            fasta_path=seg_fasta,
            sequence=conserved_seq,
            length=len(conserved_seq),
            matrix="BLOSUM45",
            gapopen=15,
            gapextend=2,
            word_size=2,
            seg="no",
            comp_based_stats="2",
            evalue=0.5,
        ),
    }
