#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from src.blast_runner import (
    DEFAULT_LOCAL_DB,
    EUKARYOTA_DIVISIONS,
    LocalRefSeqBlastRunner,
    compute_exact_eukaryota_dbsize,
    local_db_exists,
)
from src.enrich_and_export import enrich_and_export_all
from src.net_utils import force_ipv4
from src.queries import TargetConfig, get_target_config, prepare_queries
from src.taxonomy import TaxonomyDB

DEFAULT_CACHE_DIR = Path("/tmp/serbp1_blast_cache")
DEFAULT_REPO_DIR = Path(__file__).resolve().parent


def verify_outputs(
    out_files: dict[str, Path],
    taxonomy: TaxonomyDB,
    is_smoke: bool,
    target_cfg: TargetConfig,
) -> bool:
    expected_keys = ["full_raw", "full_dedup", "seg_raw", "seg_dedup", "phylum_summary"]
    for k in expected_keys:
        p = out_files[k]
        if not p.exists() or p.stat().st_size == 0:
            raise AssertionError(f"Missing or empty output CSV: {p}")

    evalue_limits = {
        "full_raw": 1e-3,
        "full_dedup": 1e-3,
        "seg_raw": 0.5,
        "seg_dedup": 0.5,
    }
    forbidden_seq_cols = {"qseq", "sseq", "aligned_seq", "sequence", "alignment"}

    loaded: dict[str, list[dict[str, str]]] = {}
    for key in expected_keys:
        with out_files[key].open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            fieldnames = set(reader.fieldnames or [])
            bad_cols = fieldnames & forbidden_seq_cols
            if bad_cols:
                raise AssertionError(f"Forbidden sequence columns {bad_cols} found in {out_files[key]}")
            rows = list(reader)
            if not rows:
                raise AssertionError(f"CSV has 0 data rows: {out_files[key]}")
            loaded[key] = rows

    for key, max_eval in evalue_limits.items():
        for r in loaded[key]:
            tid = int(r["taxid"])
            if not taxonomy.is_eukaryote(tid):
                raise AssertionError(f"Non-Eukaryota taxid {tid} in {key}: {r['accession']}")
            if not r["phylum"].strip() or not r["species_name"].strip():
                raise AssertionError(f"Empty phylum/species_name in {key}: {r}")
            qcov = float(r["query_cover_pct"])
            if not (0.0 < qcov <= 100.0):
                raise AssertionError(f"Invalid query_cover_pct {qcov} in {key}: {r['accession']}")
            ev = float(r["evalue"])
            if ev > max_eval:
                raise AssertionError(f"E-value {ev} > {max_eval} in {key}: {r['accession']}")

    pos_ctrl_ok = True
    if target_cfg.target_id == "serbp1":
        # Check Homo sapiens SERBP1 (26135) & HABP4 (22927) isoform collapse + paralog preservation
        for key in ("full_dedup", "seg_dedup"):
            human_rows = [r for r in loaded[key] if int(r["species_taxid"]) == 9606]
            human_gids = {r["gene_id"]: r for r in human_rows}
            if "26135" not in human_gids:
                raise AssertionError(f"Human SERBP1 (GeneID 26135) missing from {key}")
            if "22927" not in human_gids:
                raise AssertionError(f"Human paralog HABP4 (GeneID 22927) missing from {key}")

            serbp1_count = sum(1 for r in human_rows if r["gene_id"] == "26135")
            if serbp1_count != 1:
                raise AssertionError(f"Expected 1 collapsed SERBP1 row in {key}, got {serbp1_count}")
            if int(human_gids["26135"]["species_paralog_count"]) < 2:
                raise AssertionError(f"Expected human species_paralog_count >= 2 in {key}")

        human_full_raw_serbp1 = [
            r for r in loaded["full_raw"] if int(r["species_taxid"]) == 9606 and r["gene_id"] == "26135"
        ]
        if len(human_full_raw_serbp1) < 2:
            raise AssertionError(
                f"Expected >=2 SERBP1 isoforms in full_raw for human, got {len(human_full_raw_serbp1)}"
            )

        acanth_raw = [
            r
            for r in loaded["seg_raw"]
            if r["accession"] == "XP_004342189.1" or int(r["species_taxid"]) == 5755
        ]
        acanth_dedup = [
            r
            for r in loaded["seg_dedup"]
            if r["accession"] == "XP_004342189.1" or int(r["species_taxid"]) == 5755
        ]
        pos_ctrl_ok = any(r["accession"] == "XP_004342189.1" for r in acanth_raw) and any(
            r["accession"] == "XP_004342189.1" for r in acanth_dedup
        )

        if is_smoke:
            if not pos_ctrl_ok:
                raise AssertionError("Positive control Acanthamoeba castellanii XP_004342189.1 missing in smoke test")
            xp_row = next(r for r in acanth_dedup if r["accession"] == "XP_004342189.1")
            qcov = float(xp_row["query_cover_pct"])
            ev = float(xp_row["evalue"])
            if not (70.0 <= qcov <= 85.0) or ev > 0.5:
                raise AssertionError(f"Smoke test positive control out of expected range: qcov={qcov}, evalue={ev}")

    elif target_cfg.target_id == "stm1":
        # Verify Saccharomyces cerevisiae STM1 (NP_013251.1, GeneID 850843) self-hit in full_dedup & seg_dedup
        for key in ("full_dedup", "seg_dedup"):
            yeast_rows = [
                r
                for r in loaded[key]
                if r["accession"] == "NP_013251.1" or (int(r["species_taxid"]) == 4932 and r["gene_id"] == "850843")
            ]
            if not yeast_rows:
                raise AssertionError(f"S. cerevisiae STM1 self-hit (NP_013251.1 / GeneID 850843) missing from {key}")
            self_hit = yeast_rows[0]
            if float(self_hit["query_cover_pct"]) < 90.0 or float(self_hit["pct_identity"]) != 100.0:
                raise AssertionError(f"Unexpected S. cerevisiae STM1 self-hit metrics in {key}: {self_hit}")

    mode_lbl = "SMOKE TEST" if is_smoke else "FULL EUKARYOTA"
    print(f"[VERIFY PASSED - {target_cfg.file_prefix} - {mode_lbl}]", flush=True)
    for key in expected_keys:
        print(f"  {key:15s}: {len(loaded[key]):6d} rows -> {out_files[key]}", flush=True)

    if target_cfg.target_id == "serbp1":
        if pos_ctrl_ok:
            xp_row = next(r for r in loaded["seg_dedup"] if r["accession"] == "XP_004342189.1")
            print(
                "[POSITIVE CONTROL FOUND] Acanthamoeba castellanii XP_004342189.1 | "
                f"gene_id={xp_row['gene_id']} | phylum={xp_row['supergroup']}/{xp_row['phylum']} | "
                f"query_cover_pct={xp_row['query_cover_pct']}% | pct_identity={xp_row['pct_identity']}% | "
                f"bit_score={xp_row['bit_score']} | evalue={xp_row['evalue']}",
                flush=True,
            )
        else:
            print(
                "[POSITIVE CONTROL MISSING] Acanthamoeba castellanii XP_004342189.1 not found in seg_raw/seg_dedup",
                flush=True,
            )
    elif target_cfg.target_id == "stm1":
        for key in ("full_dedup", "seg_dedup"):
            self_hit = next(r for r in loaded[key] if r["accession"] == "NP_013251.1")
            print(
                f"[SELF-HIT {key}] {self_hit['species_name']} {self_hit['accession']} "
                f"(GeneID:{self_hit['gene_id']}, {self_hit['gene_symbol']}) | "
                f"qcov={self_hit['query_cover_pct']}% | pid={self_hit['pct_identity']}% | "
                f"bit={self_hit['bit_score']} | evalue={self_hit['evalue']}",
                flush=True,
            )

    if not is_smoke:
        sp_col = f"{target_cfg.seg_summary_prefix}_unique_species"
        print(f"  Phyla ({len(loaded['phylum_summary'])} total) by union_unique_species:", flush=True)
        for r in loaded["phylum_summary"]:
            print(
                f"    {r['kingdom']:30s} | {r['phylum']:34s} | union_sp={r['union_unique_species']:>4s} "
                f"| full_sp={r['full_unique_species']:>4s} | seg_sp={r[sp_col]:>4s}",
                flush=True,
            )

    return pos_ctrl_ok


def main() -> None:
    force_ipv4()
    parser = argparse.ArgumentParser(
        description="SERBP1 / STM1 Eukaryota RefSeq Protein BLAST Pipeline"
    )
    parser.add_argument(
        "--target",
        choices=["serbp1", "stm1"],
        default="serbp1",
        help="Target query sequence: serbp1 (SERBP1_HUMAN Isoform 2) or stm1 (STM1_YEAST P39015).",
    )
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Run fast smoke test against target positive control(s) instead of full Eukaryota.",
    )
    parser.add_argument(
        "--export-only",
        action="store_true",
        help="Skip BLAST execution and re-export CSVs from cached full Eukaryota TSVs.",
    )
    parser.add_argument(
        "--blast-only",
        action="store_true",
        help="Only run BLAST for selected divisions without exporting final CSVs yet.",
    )
    parser.add_argument(
        "--divisions",
        nargs="+",
        default=None,
        help="Optional subset of RefSeq Eukaryota divisions to run.",
    )
    parser.add_argument(
        "--chunks",
        nargs="+",
        type=int,
        default=None,
        help="Optional chunk indices (for large divisions split into 80-file chunks).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Force re-running BLAST divisions even if cached .done markers exist.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=DEFAULT_CACHE_DIR,
        help="Temporary cache directory (default: /tmp/serbp1_blast_cache).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output CSV directory.",
    )
    parser.add_argument(
        "--local-db",
        type=Path,
        default=None,
        help=f"Optional persistent local BLAST DB prefix (default auto-detected: {DEFAULT_LOCAL_DB}).",
    )
    parser.add_argument(
        "--no-local-db",
        action="store_true",
        help="Disable auto-detection of persistent local BLAST DB and stream RefSeq divisions.",
    )
    args = parser.parse_args()

    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    target_cfg = get_target_config(args.target)
    queries = prepare_queries(cache_dir, target=args.target)

    if args.smoke_test:
        taxonomy = TaxonomyDB(cache_dir)
        runner = LocalRefSeqBlastRunner(cache_dir)
        out_dir = args.out_dir or (cache_dir / f"smoke_results_{args.target}")
        smoke_tsvs = runner.run_smoke_test(queries, target=args.target, force=args.force)
        tsv_by_query = {qn: [p] for qn, p in smoke_tsvs.items()}
        out_files = enrich_and_export_all(
            queries,
            tsv_by_query,
            cache_dir,
            out_dir,
            taxonomy,
            evalue_scale=1.0,
            target_cfg=target_cfg,
        )
        verify_outputs(out_files, taxonomy, is_smoke=True, target_cfg=target_cfg)
    else:
        out_dir = args.out_dir or (DEFAULT_REPO_DIR / "results" / target_cfg.results_subdir)
        use_local_db: Path | None = None
        if args.local_db is not None:
            use_local_db = args.local_db
        elif (
            not args.no_local_db
            and not args.export_only
            and not args.blast_only
            and args.divisions is None
            and args.chunks is None
            and local_db_exists(DEFAULT_LOCAL_DB)
        ):
            use_local_db = DEFAULT_LOCAL_DB

        if use_local_db is not None:
            runner = LocalRefSeqBlastRunner(cache_dir)
            tsv_by_query, exact_seqs, exact_residues = runner.run_against_local_db(
                queries,
                use_local_db,
                tsv_subdir=target_cfg.tsv_subdir,
                force=args.force,
            )
            evalue_scale = 1.0
            print(
                f"[EUKARYOTA DBSIZE:{target_cfg.target_id}:local] exact_sequences={exact_seqs:,}, "
                f"exact_residues={exact_residues:,}, evalue_scale=1.000000",
                flush=True,
            )
        else:
            if args.export_only:
                tsv_dir = cache_dir / target_cfg.tsv_subdir
                tsv_by_query = {
                    qn: [tsv_dir / f"{qn}__{div}.tsv" for div in EUKARYOTA_DIVISIONS]
                    for qn in queries
                }
            else:
                runner = LocalRefSeqBlastRunner(cache_dir)
                tsv_by_query = runner.run_full_eukaryota(
                    queries,
                    divisions=args.divisions,
                    chunk_indices=set(args.chunks) if args.chunks is not None else None,
                    force=args.force,
                    tsv_subdir=target_cfg.tsv_subdir,
                )
                if args.blast_only:
                    print("[BLAST ONLY DONE]", flush=True)
                    return

            exact_residues, prelim_dbsize, exact_seqs = compute_exact_eukaryota_dbsize(
                cache_dir, tsv_subdir=target_cfg.tsv_subdir
            )
            evalue_scale = exact_residues / prelim_dbsize
            print(
                f"[EUKARYOTA DBSIZE:{target_cfg.target_id}] exact_sequences={exact_seqs:,}, "
                f"exact_residues={exact_residues:,}, prelim_dbsize={prelim_dbsize:,}, "
                f"evalue_scale={evalue_scale:.6f}",
                flush=True,
            )
        taxonomy = TaxonomyDB(cache_dir)
        out_files = enrich_and_export_all(
            queries,
            tsv_by_query,
            cache_dir,
            out_dir,
            taxonomy,
            evalue_scale=evalue_scale,
            target_cfg=target_cfg,
        )
        verify_outputs(out_files, taxonomy, is_smoke=False, target_cfg=target_cfg)


if __name__ == "__main__":
    main()
