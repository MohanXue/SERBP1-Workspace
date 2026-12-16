from __future__ import annotations

import re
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
    seg_key: str | None
    seg_summary_prefix: str | None
    drive_file_id: str | None
    raw_filename: str
    expected_full_len: int
    expected_prefix: str | None
    expected_suffix: str | None
    conserved_start: int | None  # 1-based inclusive
    conserved_end: int | None    # 1-based inclusive
    expected_conserved_seq: str | None
    seg_header: str | None
    source_label: str = ""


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
        source_label="Google Drive Q8NC51-2|SERBP1_HUMAN Isoform 2.fasta (ID: 1QpcROYON91dPosyh8Fuuz337Kd_o4Kie)",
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
        source_label="Google Drive P39015|STM1_YEAST.fasta (ID: 1bglHbyeP8JJVqmHoqakLMcbMfKn8i1FB)",
    ),
}


@dataclass(frozen=True)
class QuerySpec:
    name: str
    fasta_path: Path
    header: str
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


def parse_range_spec(range_str: str) -> tuple[int, int]:
    m = re.fullmatch(r"\s*(\d+)\s*(?:-|\.\.|:)\s*(\d+)\s*", range_str)
    if not m:
        raise ValueError(f"Invalid conserved range '{range_str}'. Expected format START-END (e.g., 180-225).")
    start, end = int(m.group(1)), int(m.group(2))
    if start < 1 or end <= start:
        raise ValueError(f"Invalid conserved range {start}-{end}: require 1 <= start < end.")
    return start, end


def _read_single_fasta(raw_path: Path) -> tuple[str, str]:
    lines = [line.strip() for line in raw_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty FASTA file at {raw_path}")

    header = lines[0]
    if not header.startswith(">"):
        header = ">" + header

    seq_lines: list[str] = []
    for line in lines[1:]:
        if line.startswith(">"):
            break
        seq_lines.append(line)
    seq = "".join(seq_lines).replace(" ", "").upper()
    if not seq:
        raise ValueError(f"No sequence residues found in {raw_path}")
    return header, seq


def load_and_clean_drive_fasta(raw_path: Path, cfg: TargetConfig) -> tuple[str, str]:
    """Download the reference FASTA from Google Drive if needed and fix missing '>' / whitespace."""
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    if not raw_path.exists() or raw_path.stat().st_size == 0:
        if not cfg.drive_file_id:
            raise ValueError(f"Missing both local file {raw_path} and drive_file_id")
        subprocess.run(
            ["gdrive", "readonly", "download", cfg.drive_file_id, "--out", str(raw_path)],
            check=True,
        )

    header, seq = _read_single_fasta(raw_path)
    if len(seq) != cfg.expected_full_len:
        raise ValueError(f"Expected {cfg.file_prefix} length {cfg.expected_full_len}, got {len(seq)}")
    if cfg.expected_prefix and not seq.startswith(cfg.expected_prefix):
        raise ValueError(f"{cfg.file_prefix} prefix check failed")
    if cfg.expected_suffix and not seq.endswith(cfg.expected_suffix):
        raise ValueError(f"{cfg.file_prefix} suffix check failed")
    return header, seq


def prepare_queries(cache_dir: Path, target: str = "serbp1") -> dict[str, QuerySpec]:
    """Prepare validated full-length and conserved-region query FASTAs and parameters for preset targets."""
    cfg = get_target_config(target)
    raw_path = cache_dir / cfg.raw_filename
    header, full_seq = load_and_clean_drive_fasta(raw_path, cfg)

    queries_dir = cache_dir / "queries"
    queries_dir.mkdir(parents=True, exist_ok=True)

    full_fasta = queries_dir / f"{cfg.full_key}.fasta"
    full_fasta.write_text(f"{header}\n{full_seq}\n", encoding="utf-8")

    queries: dict[str, QuerySpec] = {
        cfg.full_key: QuerySpec(
            name=cfg.full_key,
            fasta_path=full_fasta,
            header=header,
            sequence=full_seq,
            length=len(full_seq),
            matrix="BLOSUM62",
            gapopen=11,
            gapextend=1,
            word_size=None,
            seg="yes",
            comp_based_stats="2",
            evalue=1e-3,
        )
    }

    if cfg.seg_key and cfg.conserved_start and cfg.conserved_end:
        conserved_seq = full_seq[cfg.conserved_start - 1 : cfg.conserved_end]
        if cfg.expected_conserved_seq and conserved_seq != cfg.expected_conserved_seq:
            raise ValueError(
                f"Expected {cfg.conserved_start}-{cfg.conserved_end} sequence "
                f"{cfg.expected_conserved_seq}, got {conserved_seq}"
            )
        seg_header = cfg.seg_header or f">{cfg.file_prefix}_{cfg.conserved_start}_{cfg.conserved_end}"
        seg_fasta = queries_dir / f"{cfg.seg_key}.fasta"
        seg_fasta.write_text(f"{seg_header}\n{conserved_seq}\n", encoding="utf-8")
        queries[cfg.seg_key] = QuerySpec(
            name=cfg.seg_key,
            fasta_path=seg_fasta,
            header=seg_header,
            sequence=conserved_seq,
            length=len(conserved_seq),
            matrix="BLOSUM45",
            gapopen=15,
            gapextend=2,
            word_size=2,
            seg="no",
            comp_based_stats="2",
            evalue=0.5,
        )

    return queries


def prepare_custom_queries(
    cache_dir: Path,
    name: str,
    fasta_path: Path | None = None,
    drive_file_id: str | None = None,
    conserved_range: tuple[int, int] | None = None,
    full_evalue: float = 1e-3,
    seg_evalue: float = 0.5,
) -> tuple[TargetConfig, dict[str, QuerySpec]]:
    """Prepare queries and TargetConfig for any arbitrary protein (local FASTA or Google Drive ID)."""
    slug = re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_")
    if not slug:
        raise ValueError(f"Invalid protein name '{name}'")

    if fasta_path is not None:
        if not fasta_path.exists() or fasta_path.stat().st_size == 0:
            raise FileNotFoundError(f"Query FASTA not found or empty: {fasta_path}")
        raw_path = fasta_path
        src_label = f"Local FASTA {fasta_path}"
    elif drive_file_id:
        raw_path = cache_dir / f"raw_{slug}.fasta"
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["gdrive", "readonly", "download", drive_file_id, "--out", str(raw_path)],
            check=True,
        )
        src_label = f"Google Drive file ID {drive_file_id}"
    else:
        raise ValueError("Provide either --fasta or --drive-id for custom target runs.")

    header, full_seq = _read_single_fasta(raw_path)
    full_len = len(full_seq)
    if full_len < 15:
        raise ValueError(f"Query sequence too short ({full_len} aa)")

    full_key = f"full_1_{full_len}"
    queries_dir = cache_dir / "queries"
    queries_dir.mkdir(parents=True, exist_ok=True)

    full_fasta = queries_dir / f"{slug}_{full_key}.fasta"
    full_fasta.write_text(f"{header}\n{full_seq}\n", encoding="utf-8")

    queries: dict[str, QuerySpec] = {
        full_key: QuerySpec(
            name=full_key,
            fasta_path=full_fasta,
            header=header,
            sequence=full_seq,
            length=full_len,
            matrix="BLOSUM62",
            gapopen=11,
            gapextend=1,
            word_size=None,
            seg="yes",
            comp_based_stats="2",
            evalue=full_evalue,
        )
    }

    seg_key: str | None = None
    seg_summary_prefix: str | None = None
    c_start: int | None = None
    c_end: int | None = None
    c_seq: str | None = None
    seg_header: str | None = None

    if conserved_range is not None:
        c_start, c_end = conserved_range
        if c_start < 1 or c_end > full_len or c_end <= c_start:
            raise ValueError(
                f"Conserved range {c_start}-{c_end} out of bounds for sequence of length {full_len}."
            )
        c_seq = full_seq[c_start - 1 : c_end]
        seg_key = f"conserved_{c_start}_{c_end}"
        seg_summary_prefix = f"seg{c_start}_{c_end}"
        seg_header = f">{slug}_{c_start}_{c_end} residues {c_start}-{c_end} ({len(c_seq)} aa)"
        seg_fasta = queries_dir / f"{slug}_{seg_key}.fasta"
        seg_fasta.write_text(f"{seg_header}\n{c_seq}\n", encoding="utf-8")
        queries[seg_key] = QuerySpec(
            name=seg_key,
            fasta_path=seg_fasta,
            header=seg_header,
            sequence=c_seq,
            length=len(c_seq),
            matrix="BLOSUM45",
            gapopen=15,
            gapextend=2,
            word_size=2,
            seg="no",
            comp_based_stats="2",
            evalue=seg_evalue,
        )

    cfg = TargetConfig(
        target_id=slug.lower(),
        file_prefix=slug,
        results_subdir=slug.lower(),
        tsv_subdir=f"tsv_{slug.lower()}",
        full_key=full_key,
        seg_key=seg_key,
        seg_summary_prefix=seg_summary_prefix,
        drive_file_id=drive_file_id,
        raw_filename=raw_path.name,
        expected_full_len=full_len,
        expected_prefix=None,
        expected_suffix=None,
        conserved_start=c_start,
        conserved_end=c_end,
        expected_conserved_seq=c_seq,
        seg_header=seg_header,
        source_label=src_label,
    )
    return cfg, queries
