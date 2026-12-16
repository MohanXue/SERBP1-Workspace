from __future__ import annotations

import csv
import datetime as dt
import json
import subprocess
from pathlib import Path

from src.blast_runner import MAX_TARGET_SEQS, OUTFMT, PRELIM_EUK_DBSIZE
from src.queries import QuerySpec, TargetConfig


def _run_cmd_short(cmd: list[str], cwd: Path | None = None) -> str:
    try:
        res = subprocess.run(
            cmd,
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        out = (res.stdout or res.stderr or "").strip()
        return out
    except Exception:
        return "N/A"


def _count_csv_rows(csv_path: Path) -> int:
    if not csv_path.exists():
        return 0
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        rows = sum(1 for _ in reader)
    return max(0, rows - 1)


def _format_evalue(val: float) -> str:
    if val >= 0.01:
        return f"{val:g}"
    return f"{val:.0e}".replace("e-0", "e-")


def _load_db_stats(
    used_local_db: bool,
    local_db_path: Path | None,
    cache_dir: Path,
    target_cfg: TargetConfig,
    is_smoke: bool,
) -> tuple[dict, list[tuple[str, int | None, int | None, int | None]]]:
    meta: dict = {}
    div_rows: list[tuple[str, int | None, int | None, int | None]] = []

    if used_local_db and local_db_path is not None:
        manifest_path = local_db_path.parent / "manifest.json"
        if manifest_path.exists():
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                meta["exact_residues"] = manifest.get("exact_residues")
                meta["exact_sequences"] = manifest.get("exact_sequences")
                meta["shard_count"] = manifest.get("shard_count")
                meta["created_at_utc"] = manifest.get("created_at_utc")
                meta["scheduled_delete_at"] = manifest.get("scheduled_delete_at")
                meta["db_version"] = manifest.get("refseq_release") or manifest.get("db_version")
                divs = manifest.get("divisions")
                if isinstance(divs, dict):
                    for div_name, info in divs.items():
                        if isinstance(info, dict):
                            div_rows.append((
                                str(div_name),
                                info.get("shards") or info.get("shard_count") or info.get("files"),
                                info.get("sequences") or info.get("total_sequences"),
                                info.get("residues") or info.get("total_residues"),
                            ))
                elif isinstance(divs, list):
                    for info in divs:
                        if isinstance(info, dict):
                            div_rows.append((
                                str(info.get("division") or info.get("name") or "unknown"),
                                info.get("shards") or info.get("shard_count") or info.get("files"),
                                info.get("sequences") or info.get("total_sequences"),
                                info.get("residues") or info.get("total_residues"),
                            ))
            except Exception:
                pass

    if not div_rows and not is_smoke:
        candidates = [
            cache_dir / f"eukaryota_dbsize_{target_cfg.tsv_subdir}.json",
            cache_dir / "eukaryota_dbsize.json",
        ]
        for cand in candidates:
            if cand.exists():
                try:
                    data = json.loads(cand.read_text(encoding="utf-8"))
                    meta["exact_residues"] = meta.get("exact_residues") or data.get("exact_residues") or data.get("total_residues")
                    meta["exact_sequences"] = meta.get("exact_sequences") or data.get("exact_sequences") or data.get("total_sequences")
                    divs = data.get("divisions") or data.get("by_division")
                    if isinstance(divs, dict):
                        for div_name, info in divs.items():
                            if isinstance(info, dict):
                                div_rows.append((
                                    str(div_name),
                                    info.get("shards") or info.get("chunks") or info.get("files"),
                                    info.get("sequences") or info.get("total_sequences"),
                                    info.get("residues") or info.get("total_residues"),
                                ))
                    break
                except Exception:
                    pass

    return meta, div_rows


def write_parameters_markdown(
    out_dir: Path,
    target_cfg: TargetConfig,
    queries: dict[str, QuerySpec],
    out_files: dict[str, Path],
    used_local_db: bool,
    local_db_path: Path | None,
    cache_dir: Path,
    is_smoke: bool,
    positive_control_info: str = "",
) -> Path:
    """Write `<file_prefix>_BLAST_parameters.md` alongside exported CSV outputs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    md_path = out_dir / f"{target_cfg.file_prefix}_BLAST_parameters.md"

    repo_root = Path(__file__).resolve().parent.parent
    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    blastp_ver = _run_cmd_short(["blastp", "-version"]).replace("\n", " | ")
    git_commit = _run_cmd_short(["git", "rev-parse", "--short", "HEAD"], cwd=repo_root)

    full_q = queries[target_cfg.full_key]
    seg_q = queries.get(target_cfg.seg_key) if target_cfg.seg_key else None

    meta, div_rows = _load_db_stats(
        used_local_db=used_local_db,
        local_db_path=local_db_path,
        cache_dir=cache_dir,
        target_cfg=target_cfg,
        is_smoke=is_smoke,
    )

    exact_residues = meta.get("exact_residues")
    exact_sequences = meta.get("exact_sequences")
    evalue_scale = (
        exact_residues / PRELIM_EUK_DBSIZE
        if isinstance(exact_residues, int) and exact_residues > 0 and not used_local_db
        else 1.0
    )

    lines: list[str] = []
    lines.append(f"# {target_cfg.file_prefix} Eukaryota RefSeq Protein BLAST Parameters & Run Record")
    lines.append("")
    lines.append("## 1. Run Overview")
    lines.append("")
    lines.append(f"- **Run timestamp (UTC)**: `{now_utc}`")
    lines.append(f"- **Run mode**: `{'smoke-test (local subset)' if is_smoke else ('local persistent 8-division Eukaryota DB' if used_local_db else 'streaming 8-division Eukaryota RefSeq FTP')}`")
    lines.append(f"- **Target identifier**: `{target_cfg.target_id}` (`file_prefix={target_cfg.file_prefix}`)")
    lines.append(f"- **BLAST+ version**: `{blastp_ver}`")
    lines.append(f"- **Repository commit**: `{git_commit}`")
    if target_cfg.source_label:
        lines.append(f"- **Query source**: `{target_cfg.source_label}`")
    if target_cfg.drive_file_id:
        lines.append(f"- **Google Drive source ID**: `{target_cfg.drive_file_id}`")
    if used_local_db and local_db_path is not None:
        lines.append(f"- **Local BLAST DB prefix**: `{local_db_path}`")
    lines.append("")

    lines.append("## 2. Query Sequences")
    lines.append("")
    lines.append(f"### Full-Length Query (`{full_q.name}`, {full_q.length} aa)")
    lines.append("")
    lines.append("```fasta")
    lines.append(f">{full_q.header.lstrip('>')}")
    for i in range(0, len(full_q.sequence), 80):
        lines.append(full_q.sequence[i : i + 80])
    lines.append("```")
    lines.append("")

    if seg_q is not None and target_cfg.conserved_start and target_cfg.conserved_end:
        lines.append(
            f"### Conserved Region Query (`{seg_q.name}`, positions {target_cfg.conserved_start}-{target_cfg.conserved_end}, {seg_q.length} aa)"
        )
        lines.append("")
        lines.append("```fasta")
        lines.append(f">{seg_q.header.lstrip('>')}")
        for i in range(0, len(seg_q.sequence), 80):
            lines.append(seg_q.sequence[i : i + 80])
        lines.append("```")
        lines.append("")

    lines.append("## 3. Database Scope & Effective Search Space")
    lines.append("")
    if is_smoke:
        lines.append("- **Database**: Smoke-test subset mini-DB constructed from Eukaryota representative accessions.")
    elif used_local_db:
        db_ver = meta.get("db_version") or "NCBI RefSeq Protein (8 Eukaryota divisions)"
        lines.append(f"- **Database**: {db_ver}")
        lines.append("- **Taxonomic scope**: Eukaryota (`taxid:2759`) across 8 divisions (`mitochondrion`, `plastid`, `protozoa`, `fungi`, `plant`, `vertebrate_mammalian`, `invertebrate`, `vertebrate_other`)")
        if meta.get("shard_count"):
            lines.append(f"- **Shards**: `{meta['shard_count']}`")
        if isinstance(exact_sequences, int):
            lines.append(f"- **Exact total sequences**: `{exact_sequences:,}`")
        if isinstance(exact_residues, int):
            lines.append(f"- **Exact total residues (`dbsize`)**: `{exact_residues:,}` aa (computed natively by `blastp` via `-dbsize` / alias DB; `evalue_scale={evalue_scale:.6f}`)")
        if meta.get("scheduled_delete_at"):
            lines.append(f"- **Local DB scheduled cleanup**: `{meta['scheduled_delete_at']}`")
    else:
        lines.append("- **Database**: NCBI RefSeq Protein (streamed per-division across all 8 Eukaryota divisions)")
        lines.append(f"- **Preliminary per-chunk `-dbsize`**: `{PRELIM_EUK_DBSIZE:,}` aa (`-evalue` pre-filter at `2x` target threshold)")
        if isinstance(exact_sequences, int):
            lines.append(f"- **Exact total sequences**: `{exact_sequences:,}`")
        if isinstance(exact_residues, int):
            lines.append(f"- **Exact Eukaryota total residues**: `{exact_residues:,}` aa")
        lines.append(f"- **Linear E-value rescale factor**: `exact_residues / {PRELIM_EUK_DBSIZE:,} = {evalue_scale:.6f}`")
    lines.append("")

    if div_rows:
        lines.append("| Division | Shards / Files | Sequences | Residues (aa) |")
        lines.append("|---|---:|---:|---:|")
        for div_name, shards, seqs, res in div_rows:
            s_str = f"{shards}" if shards is not None else "-"
            q_str = f"{seqs:,}" if isinstance(seqs, int) else "-"
            r_str = f"{res:,}" if isinstance(res, int) else "-"
            lines.append(f"| `{div_name}` | {s_str} | {q_str} | {r_str} |")
        lines.append("")

    lines.append("## 4. BLASTP Parameter Comparison")
    lines.append("")
    if seg_q is not None:
        lines.append(f"| Parameter | Full-Length (`{full_q.name}`) | Conserved Region (`{seg_q.name}`) |")
        lines.append("|---|---|---|")
        lines.append(f"| **Query length** | `{full_q.length} aa` | `{seg_q.length} aa` |")
        lines.append(f"| **Scoring matrix** | `{full_q.matrix}` | `{seg_q.matrix}` |")
        lines.append(f"| **Gap open / extend** | `{full_q.gapopen}` / `{full_q.gapextend}` | `{seg_q.gapopen}` / `{seg_q.gapextend}` |")
        lines.append(f"| **Word size (`-word_size`)** | `{full_q.word_size or '3 (default)'}` | `{seg_q.word_size or 'default'}` |")
        lines.append(f"| **SEG low-complexity filter (`-seg`)** | `{full_q.seg}` | `{seg_q.seg}` |")
        lines.append(f"| **Compositional adjustments (`-comp_based_stats`)** | `{full_q.comp_based_stats}` | `{seg_q.comp_based_stats}` |")
        lines.append(f"| **Final E-value cutoff** | `<= {_format_evalue(full_q.evalue)}` | `<= {_format_evalue(seg_q.evalue)}` |")
        lines.append(f"| **Max target seqs (`-max_target_seqs`)** | `{MAX_TARGET_SEQS:,}` | `{MAX_TARGET_SEQS:,}` |")
        lines.append(f"| **Output format (`-outfmt`)** | `{OUTFMT}` | `{OUTFMT}` |")
    else:
        lines.append(f"| Parameter | Full-Length (`{full_q.name}`) |")
        lines.append("|---|---|")
        lines.append(f"| **Query length** | `{full_q.length} aa` |")
        lines.append(f"| **Scoring matrix** | `{full_q.matrix}` |")
        lines.append(f"| **Gap open / extend** | `{full_q.gapopen}` / `{full_q.gapextend}` |")
        lines.append(f"| **Word size (`-word_size`)** | `{full_q.word_size or '3 (default)'}` |")
        lines.append(f"| **SEG low-complexity filter (`-seg`)** | `{full_q.seg}` |")
        lines.append(f"| **Compositional adjustments (`-comp_based_stats`)** | `{full_q.comp_based_stats}` |")
        lines.append(f"| **Final E-value cutoff** | `<= {_format_evalue(full_q.evalue)}` |")
        lines.append(f"| **Max target seqs (`-max_target_seqs`)** | `{MAX_TARGET_SEQS:,}` |")
        lines.append(f"| **Output format (`-outfmt`)** | `{OUTFMT}` |")
    lines.append("")

    lines.append("## 5. CLI Command Templates")
    lines.append("")
    lines.append("```bash")
    full_ws = f"-word_size {full_q.word_size} " if full_q.word_size else ""
    lines.append(
        f"# Full-length tier\n"
        f"blastp -query {full_q.name}.fasta -db <db_prefix> "
        f"-matrix {full_q.matrix} -gapopen {full_q.gapopen} -gapextend {full_q.gapextend} {full_ws}"
        f"-seg {full_q.seg} -comp_based_stats {full_q.comp_based_stats} "
        f"-evalue {_format_evalue(full_q.evalue)} -max_target_seqs {MAX_TARGET_SEQS} "
        f"-outfmt \"{OUTFMT}\""
    )
    if seg_q is not None:
        seg_ws = f"-word_size {seg_q.word_size} " if seg_q.word_size else ""
        lines.append(
            f"\n# Conserved-region tier\n"
            f"blastp -query {seg_q.name}.fasta -db <db_prefix> "
            f"-matrix {seg_q.matrix} -gapopen {seg_q.gapopen} -gapextend {seg_q.gapextend} {seg_ws}"
            f"-seg {seg_q.seg} -comp_based_stats {seg_q.comp_based_stats} "
            f"-evalue {_format_evalue(seg_q.evalue)} -max_target_seqs {MAX_TARGET_SEQS} "
            f"-outfmt \"{OUTFMT}\""
        )
    lines.append("```")
    lines.append("")

    lines.append("## 6. Post-Processing, Taxonomy Filtering & Deduplication Rules")
    lines.append("")
    lines.append("1. **Multi-HSP interval merging**: Union of aligned query intervals per `(query, accession)` yields non-overlapping `query_cover_aa` and `query_cover_pct = 100 * query_cover_aa / query_len`, avoiding >100% inflation from repeated domains.")
    lines.append("2. **Taxonomic filtering (`taxid:2759`)**: Accessions are resolved via NCBI `gene2refseq.gz` + Entrez GenPept + local `taxdump` (with UniProt `OX=` fallback), retaining strictly Eukaryota hits (`superkingdom_or_clade == 'Eukaryota'`) and standard NCBI phylum / clade labels (`phylum` non-empty).")
    lines.append("3. **Gene-level isoform deduplication**: Within each `(species_taxid, gene_id)`, isoforms are collapsed to the single best isoform ranked by lowest `evalue`, highest `bitscore`, and highest `query_cover_pct`, preventing paralog collapse across distinct genes while removing splice-variant inflation.")
    lines.append("4. **Phylum summary rollup**: Aggregates gene-deduplicated hit counts, distinct species counts, minimum E-value, and maximum query coverage per phylum.")
    lines.append("")

    lines.append("## 7. Output CSV Files & Verification Summary")
    lines.append("")
    lines.append("| Artifact Key | Filename | Data Rows |")
    lines.append("|---|---|---:|")
    preferred_order = ["full_raw", "full_dedup", "seg_raw", "seg_dedup", "phylum_summary"]
    ordered_keys = [k for k in preferred_order if k in out_files] + [
        k for k in out_files if k not in preferred_order
    ]
    for key in ordered_keys:
        path = out_files[key]
        rows = _count_csv_rows(path)
        lines.append(f"| `{key}` | `{path.name}` | `{rows:,}` |")
    lines.append("")
    if positive_control_info:
        lines.append(f"- **Verification / control check**: {positive_control_info}")
        lines.append("")

    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return md_path
