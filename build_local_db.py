#!/usr/bin/env python3
from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import json
import shutil
import subprocess
from pathlib import Path

from src.blast_runner import (
    EUKARYOTA_DIVISIONS,
    REFSEQ_RELEASE_BASE,
    _build_blast_shard,
    _download_file,
    get_blastdb_stats,
    list_division_faa_files,
)
from src.net_utils import force_ipv4

DEFAULT_LOCAL_DB_DIR = Path("/home/antigravity/blastdb/refseq_eukaryota")
CHUNK_SIZE = 80
MIN_FREE_BYTES = 12 * 1024**3  # 12 GB safety floor


def check_free_disk(path: Path) -> float:
    free_bytes = shutil.disk_usage(path).free
    free_gb = free_bytes / (1024**3)
    if free_bytes < MIN_FREE_BYTES:
        raise RuntimeError(
            f"Free disk space dropped below 12 GB safety floor: {free_gb:.2f} GB free at {path}"
        )
    return free_gb


def build_chunks(
    db_dir: Path,
    divisions: list[str],
    chunk_indices: set[int] | None = None,
    force: bool = False,
) -> None:
    shards_dir = db_dir / "shards"
    ckpt_dir = db_dir / "checkpoints"
    shards_dir.mkdir(parents=True, exist_ok=True)
    ckpt_dir.mkdir(parents=True, exist_ok=True)

    for div in divisions:
        filenames = list_division_faa_files(div)
        file_chunks = [filenames[i : i + CHUNK_SIZE] for i in range(0, len(filenames), CHUNK_SIZE)]
        num_chunks = len(file_chunks)
        print(f"[DB DIV] {div}: {len(filenames)} .protein.faa.gz files across {num_chunks} chunk(s)", flush=True)

        selected = sorted(idx for idx in range(num_chunks) if chunk_indices is None or idx in chunk_indices)
        for c_idx in selected:
            c_files = file_chunks[c_idx]
            ckpt_path = ckpt_dir / f"{div}_c{c_idx}.done"
            if not force and ckpt_path.exists():
                meta = json.loads(ckpt_path.read_text(encoding="utf-8"))
                print(
                    f"[CACHE] {div} c{c_idx}/{num_chunks - 1}: "
                    f"{meta['total_sequences']:,} seqs, {meta['total_residues']:,} residues",
                    flush=True,
                )
                continue

            dl_dir = db_dir / f"tmp_dl_{div}_c{c_idx}"
            shutil.rmtree(dl_dir, ignore_errors=True)
            dl_dir.mkdir(parents=True, exist_ok=True)

            try:
                print(f"[DOWNLOAD] {div} c{c_idx}/{num_chunks - 1}: {len(c_files)} files...", flush=True)
                downloaded: list[Path] = []
                with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
                    futs = [
                        pool.submit(
                            _download_file,
                            f"{REFSEQ_RELEASE_BASE}/{div}/{fn}",
                            dl_dir / fn,
                        )
                        for fn in c_files
                    ]
                    for fut in concurrent.futures.as_completed(futs):
                        downloaded.append(fut.result())

                for p in downloaded:
                    if not p.exists() or p.stat().st_size == 0:
                        raise RuntimeError(f"Missing or empty downloaded file: {p}")

                k_shards = min(4, len(downloaded))
                shards: list[list[Path]] = [[] for _ in range(k_shards)]
                shard_bytes = [0] * k_shards
                for p in sorted(downloaded, key=lambda x: x.stat().st_size, reverse=True):
                    idx = min(range(k_shards), key=lambda i: shard_bytes[i])
                    shards[idx].append(p)
                    shard_bytes[idx] += p.stat().st_size

                shard_prefixes: list[Path] = []
                with concurrent.futures.ThreadPoolExecutor(max_workers=k_shards) as pool:
                    futs = [
                        pool.submit(
                            _build_blast_shard,
                            idx,
                            shard_files,
                            shards_dir / f"{div}_c{c_idx}_s{idx}",
                            f"{div}_c{c_idx}_s{idx}",
                        )
                        for idx, shard_files in enumerate(shards)
                    ]
                    for fut in concurrent.futures.as_completed(futs):
                        shard_prefixes.append(fut.result())
                shard_prefixes.sort()

                chunk_seqs = 0
                chunk_residues = 0
                shard_names: list[str] = []
                for sp in shard_prefixes:
                    s_seqs, s_res = get_blastdb_stats(sp)
                    chunk_seqs += s_seqs
                    chunk_residues += s_res
                    shard_names.append(sp.name)

                ckpt_path.write_text(
                    json.dumps(
                        {
                            "division": div,
                            "chunk_index": c_idx,
                            "num_chunks": num_chunks,
                            "files": len(c_files),
                            "shard_names": shard_names,
                            "total_sequences": chunk_seqs,
                            "total_residues": chunk_residues,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )
                free_gb = check_free_disk(db_dir)
                print(
                    f"[BUILT]    {div} c{c_idx}/{num_chunks - 1}: {chunk_seqs:,} seqs, "
                    f"{chunk_residues:,} residues | free disk: {free_gb:.2f} GB",
                    flush=True,
                )
            finally:
                shutil.rmtree(dl_dir, ignore_errors=True)


def finalize_alias(db_dir: Path) -> None:
    ckpt_dir = db_dir / "checkpoints"
    all_shards: list[str] = []
    per_division: dict[str, dict[str, int]] = {}
    exact_sequences = 0
    exact_residues = 0

    for div in EUKARYOTA_DIVISIONS:
        filenames = list_division_faa_files(div)
        num_chunks = (len(filenames) + CHUNK_SIZE - 1) // CHUNK_SIZE
        div_seqs = 0
        div_res = 0
        for c_idx in range(num_chunks):
            ckpt_path = ckpt_dir / f"{div}_c{c_idx}.done"
            if not ckpt_path.exists():
                raise FileNotFoundError(f"Incomplete build: missing checkpoint {ckpt_path}")
            meta = json.loads(ckpt_path.read_text(encoding="utf-8"))
            div_seqs += int(meta["total_sequences"])
            div_res += int(meta["total_residues"])
            for sname in sorted(meta["shard_names"]):
                all_shards.append(f"shards/{sname}")

        per_division[div] = {"total_sequences": div_seqs, "total_residues": div_res}
        exact_sequences += div_seqs
        exact_residues += div_res

    dblist_str = " ".join(all_shards)
    subprocess.run(
        [
            "blastdb_aliastool",
            "-dblist",
            dblist_str,
            "-dbtype",
            "prot",
            "-title",
            "NCBI RefSeq Release 238 Eukaryota (8 divisions)",
            "-out",
            "refseq_eukaryota",
        ],
        cwd=str(db_dir),
        check=True,
    )

    alias_path = db_dir / "refseq_eukaryota"
    pal_path = db_dir / "refseq_eukaryota.pal"
    if not pal_path.exists():
        raise FileNotFoundError(f"Expected master alias file missing: {pal_path}")

    # Verify alias works from repository directory (different CWD)
    repo_dir = Path(__file__).resolve().parent
    info_out = subprocess.check_output(
        ["blastdbcmd", "-db", str(alias_path), "-info"],
        cwd=str(repo_dir),
        text=True,
    )
    seqs_verified, res_verified = get_blastdb_stats(alias_path)
    if seqs_verified != exact_sequences or res_verified != exact_residues:
        raise AssertionError(
            f"Alias stats mismatch: expected ({exact_sequences}, {exact_residues}), "
            f"got ({seqs_verified}, {res_verified})"
        )

    manifest = {
        "alias_path": str(alias_path),
        "exact_sequences": exact_sequences,
        "exact_residues": exact_residues,
        "shard_count": len(all_shards),
        "created_at_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "scheduled_delete_at": "2026-12-31T10:05:00-08:00",
        "per_division": per_division,
    }
    (db_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[FINALIZE PASSED] {alias_path} ({len(all_shards)} shards)", flush=True)
    print(info_out.strip(), flush=True)


def main() -> None:
    force_ipv4()
    parser = argparse.ArgumentParser(
        description="Build persistent local 8-division Eukaryota RefSeq BLAST+ database"
    )
    parser.add_argument(
        "--db-dir",
        type=Path,
        default=DEFAULT_LOCAL_DB_DIR,
        help="Target persistent BLAST DB directory.",
    )
    parser.add_argument(
        "--divisions",
        nargs="+",
        default=None,
        help="Optional subset of Eukaryota RefSeq divisions to build.",
    )
    parser.add_argument(
        "--chunks",
        nargs="+",
        type=int,
        default=None,
        help="Optional 80-file chunk indices to build.",
    )
    parser.add_argument(
        "--finalize",
        action="store_true",
        help="Create master refseq_eukaryota.pal alias and verify totals.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Rebuild chunks even if checkpoints already exist.",
    )
    args = parser.parse_args()

    args.db_dir.mkdir(parents=True, exist_ok=True)
    if args.finalize:
        finalize_alias(args.db_dir)
    else:
        divs = args.divisions or EUKARYOTA_DIVISIONS
        build_chunks(
            args.db_dir,
            divs,
            chunk_indices=set(args.chunks) if args.chunks is not None else None,
            force=args.force,
        )


if __name__ == "__main__":
    main()
