#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from src.blast_runner import (
    EUKARYOTA_DIVISIONS,
    LocalRefSeqBlastRunner,
    compute_exact_eukaryota_dbsize,
)
from src.enrich_and_export import enrich_and_export_all
from src.net_utils import force_ipv4
from src.queries import prepare_queries
from src.taxonomy import TaxonomyDB

DEFAULT_CACHE_DIR = Path("/tmp/serbp1_blast_cache")
DEFAULT_REPO_DIR = Path(__file__).resolve().parent


def verify_outputs(out_files: dict[str, Path], taxonomy: TaxonomyDB, is_smoke: bool) -> bool:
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

    # Verify full_raw had multiple SERBP1 isoforms that collapsed in full_dedup
    human_full_raw_serbp1 = [
        r for r in loaded["full_raw"] if int(r["species_taxid"]) == 9606 and r["gene_id"] == "26135"
    ]
    if len(human_full_raw_serbp1) < 2:
        raise AssertionError(
            f"Expected >=2 SERBP1 isoforms in full_raw for human, got {len(human_full_raw_serbp1)}"
        )

    # Check Acanthamoeba castellanii XP_004342189.1 positive control in conserved 180-225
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

    mode_lbl = "SMOKE TEST" if is_smoke else "FULL EUKARYOTA"
    print(f"[VERIFY PASSED - {mode_lbl}]", flush=True)
    for key in expected_keys:
        print(f"  {key:15s}: {len(loaded[key]):6d} rows -> {out_files[key]}", flush=True)

    if pos_ctrl_ok:
        xp_row = next(r for r in acanth_dedup if r["accession"] == "XP_004342189.1")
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

    if not is_smoke:
        print(f"  Phyla ({len(loaded['phylum_summary'])} total) by union_unique_species:", flush=True)
        for r in loaded["phylum_summary"]:
            print(
                f"    {r['kingdom']:30s} | {r['phylum']:34s} | union_sp={r['union_unique_species']:>4s} "
                f"| full_sp={r['full_unique_species']:>4s} | seg_sp={r['seg180_225_unique_species']:>4s}",
                flush=True,
            )

    return pos_ctrl_ok


def main() -> None:
    force_ipv4()
    parser = argparse.ArgumentParser(
        description="SERBP1_human Eukaryota RefSeq Protein BLAST Pipeline"
    )
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Run fast Homo sapiens + Acanthamoeba castellanii smoke test instead of full Eukaryota.",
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
    args = parser.parse_args()

    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    queries = prepare_queries(cache_dir)

    if args.smoke_test:
        taxonomy = TaxonomyDB(cache_dir)
        runner = LocalRefSeqBlastRunner(cache_dir)
        out_dir = args.out_dir or (cache_dir / "smoke_results")
        smoke_tsvs = runner.run_smoke_test(queries, force=args.force)
        tsv_by_query = {qn: [p] for qn, p in smoke_tsvs.items()}
        out_files = enrich_and_export_all(
            queries, tsv_by_query, cache_dir, out_dir, taxonomy, evalue_scale=1.0
        )
        verify_outputs(out_files, taxonomy, is_smoke=True)
    else:
        out_dir = args.out_dir or (DEFAULT_REPO_DIR / "results" / "serbp1_human")
        if args.export_only:
            tsv_dir = cache_dir / "tsv"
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
            )
            if args.blast_only:
                print("[BLAST ONLY DONE]", flush=True)
                return

        exact_residues, prelim_dbsize, exact_seqs = compute_exact_eukaryota_dbsize(cache_dir)
        evalue_scale = exact_residues / prelim_dbsize
        print(
            f"[EUKARYOTA DBSIZE] exact_sequences={exact_seqs:,}, exact_residues={exact_residues:,}, "
            f"prelim_dbsize={prelim_dbsize:,}, evalue_scale={evalue_scale:.6f}",
            flush=True,
        )
        taxonomy = TaxonomyDB(cache_dir)
        out_files = enrich_and_export_all(
            queries, tsv_by_query, cache_dir, out_dir, taxonomy, evalue_scale=evalue_scale
        )
        verify_outputs(out_files, taxonomy, is_smoke=False)


if __name__ == "__main__":
    main()
