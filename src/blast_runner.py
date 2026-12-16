from __future__ import annotations

import concurrent.futures
import json
import re
import shlex
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

from src.net_utils import force_ipv4, urlopen_ipv4
from src.queries import QuerySpec

force_ipv4()

REFSEQ_RELEASE_BASE = "https://ftp.ncbi.nlm.nih.gov/refseq/release"
DEFAULT_LOCAL_DB = Path("/home/antigravity/blastdb/refseq_eukaryota/refseq_eukaryota")
PRELIM_EUK_DBSIZE = 50_000_000_000
PRELIM_EVALUE_MULTIPLIER = 3.0
MAX_TARGET_SEQS = 500000
OUTFMT = "6 saccver slen qstart qend sstart send length pident ppos evalue bitscore stitle"


def local_db_exists(db_path: Path) -> bool:
    return (
        db_path.with_suffix(".pal").exists()
        or db_path.with_suffix(".pin").exists()
        or db_path.with_suffix(".00.pin").exists()
    )

EUKARYOTA_DIVISIONS: list[str] = [
    "mitochondrion",
    "plastid",
    "protozoa",
    "fungi",
    "plant",
    "vertebrate_mammalian",
    "invertebrate",
    "vertebrate_other",
]


def get_blastdb_stats(db_prefix: Path) -> tuple[int, int]:
    """Return (num_sequences, total_residues) from blastdbcmd -info."""
    out = subprocess.check_output(
        ["blastdbcmd", "-db", str(db_prefix), "-info"],
        text=True,
    )
    m = re.search(r"([\d,]+)\s+sequences;\s+([\d,]+)\s+total residues", out)
    if not m:
        raise RuntimeError(f"Could not parse blastdbcmd -info output for {db_prefix}:\n{out}")
    num_seqs = int(m.group(1).replace(",", ""))
    total_residues = int(m.group(2).replace(",", ""))
    if num_seqs <= 0 or total_residues <= 0:
        raise RuntimeError(f"Invalid BLASTDB stats for {db_prefix}: seqs={num_seqs}, residues={total_residues}")
    return num_seqs, total_residues


def compute_exact_eukaryota_dbsize(
    cache_dir: Path,
    tsv_subdir: str = "tsv",
) -> tuple[int, int, int]:
    """Sum exact Eukaryota sequence/residue totals across all 8 divisions and verify prelim_dbsize."""
    tsv_dir = cache_dir / tsv_subdir
    exact_residues = 0
    exact_sequences = 0
    prelim_dbsizes: set[int] = set()
    per_division: dict[str, dict[str, int]] = {}

    for div in EUKARYOTA_DIVISIONS:
        done_marker = tsv_dir / f"{div}.done"
        if not done_marker.exists():
            raise FileNotFoundError(f"Missing completed division checkpoint: {done_marker}")
        data = json.loads(done_marker.read_text(encoding="utf-8"))
        div_res = int(data.get("total_residues", 0))
        div_seq = int(data.get("total_sequences", 0))
        p_db = int(data.get("prelim_dbsize", 0))
        if div_res <= 0 or div_seq <= 0 or p_db <= 0:
            raise ValueError(f"Invalid or missing residue/prelim_dbsize stats in {done_marker}: {data}")
        exact_residues += div_res
        exact_sequences += div_seq
        prelim_dbsizes.add(p_db)
        per_division[div] = {"total_sequences": div_seq, "total_residues": div_res}

    if len(prelim_dbsizes) != 1:
        raise ValueError(f"Inconsistent prelim_dbsize values across divisions: {prelim_dbsizes}")

    prelim_dbsize = next(iter(prelim_dbsizes))
    summary = {
        "tsv_subdir": tsv_subdir,
        "exact_sequences": exact_sequences,
        "exact_residues": exact_residues,
        "prelim_dbsize": prelim_dbsize,
        "evalue_scale": exact_residues / prelim_dbsize,
        "per_division": per_division,
    }
    dbsize_filename = "eukaryota_dbsize.json" if tsv_subdir == "tsv" else f"eukaryota_dbsize_{tsv_subdir}.json"
    out_path = cache_dir / dbsize_filename
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return exact_residues, prelim_dbsize, exact_sequences


def list_division_faa_files(division: str) -> list[str]:
    url = f"{REFSEQ_RELEASE_BASE}/{division}/"
    html = subprocess.check_output(
        ["curl", "-4", "-fsSL", "--retry", "4", "--retry-delay", "2", url],
        text=True,
        timeout=60,
    )
    matches = re.findall(r'href="([^"]+\.protein\.faa\.gz)"', html)
    seen: set[str] = set()
    files: list[str] = []
    for name in matches:
        fname = name.rsplit("/", 1)[-1]
        if fname not in seen:
            seen.add(fname)
            files.append(fname)
    if not files:
        raise RuntimeError(f"No .protein.faa.gz files found in {url}")
    return files


def _download_file(url: str, dest: Path) -> Path:
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.unlink(missing_ok=True)
    subprocess.run(
        [
            "curl",
            "-4",
            "-fsSL",
            "--retry",
            "5",
            "--retry-delay",
            "3",
            url,
            "-o",
            str(tmp),
        ],
        check=True,
        timeout=600,
    )
    if not tmp.exists() or tmp.stat().st_size == 0:
        raise RuntimeError(f"Downloaded empty file from {url}")
    tmp.replace(dest)
    return dest


def _build_blast_shard(shard_idx: int, files: list[Path], db_prefix: Path, title: str) -> Path:
    quoted = " ".join(shlex.quote(str(p)) for p in files)
    cmd = (
        "set -euo pipefail; "
        f"(for f in {quoted}; do gzip -dc \"$f\"; printf '\\n'; done) "
        "| awk 'NF' "
        f"| makeblastdb -in - -dbtype prot -title {shlex.quote(title)} -out {shlex.quote(str(db_prefix))} >/dev/null"
    )
    subprocess.run(["bash", "-c", cmd], check=True)
    for f in files:
        f.unlink(missing_ok=True)
    return db_prefix


def run_local_blastp(
    db_path: Path,
    query: QuerySpec,
    dbsize: int,
    out_tsv: Path,
    num_threads: int = 4,
    evalue_override: float | None = None,
) -> None:
    eval_cutoff = evalue_override if evalue_override is not None else query.evalue
    cmd = [
        "blastp",
        "-db",
        str(db_path),
        "-query",
        str(query.fasta_path),
        "-matrix",
        query.matrix,
        "-gapopen",
        str(query.gapopen),
        "-gapextend",
        str(query.gapextend),
        "-seg",
        query.seg,
        "-comp_based_stats",
        str(query.comp_based_stats),
        "-evalue",
        str(eval_cutoff),
        "-dbsize",
        str(dbsize),
        "-max_target_seqs",
        str(MAX_TARGET_SEQS),
        "-num_threads",
        str(num_threads),
        "-outfmt",
        OUTFMT,
        "-out",
        str(out_tsv),
    ]
    if query.word_size is not None:
        cmd.extend(["-word_size", str(query.word_size)])

    subprocess.run(cmd, check=True)


class LocalRefSeqBlastRunner:
    def __init__(self, cache_dir: Path) -> None:
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.prelim_dbsize = PRELIM_EUK_DBSIZE

    def run_smoke_test(
        self,
        queries: dict[str, QuerySpec],
        target: str = "serbp1",
        force: bool = False,
        extra_accs: list[str] | None = None,
    ) -> dict[str, Path]:
        """Build a mini local BLAST DB of positive controls and BLAST against it."""
        smoke_dir = self.cache_dir / "smoke_work"
        smoke_tsv_dir = self.cache_dir / "smoke_tsv"
        smoke_dir.mkdir(parents=True, exist_ok=True)
        smoke_tsv_dir.mkdir(parents=True, exist_ok=True)

        if target == "stm1":
            faa_path = smoke_dir / "smoke_stm1.faa"
            db_prefix = smoke_dir / "stm1_db"
            uids = ["NP_013251.1", "NP_001018078.1"]
        elif target == "serbp1":
            faa_path = smoke_dir / "smoke_controls.faa"
            db_prefix = smoke_dir / "human_db"
            uids = []
        else:
            safe_t = re.sub(r"[^A-Za-z0-9_]+", "_", target).strip("_") or "custom"
            faa_path = smoke_dir / f"smoke_{safe_t}.faa"
            db_prefix = smoke_dir / f"{safe_t}_db"
            uids = list(dict.fromkeys(a.strip() for a in (extra_accs or []) if a.strip()))

        if force or not faa_path.exists() or faa_path.stat().st_size == 0:
            chunks: list[bytes] = []
            if target == "serbp1":
                term = '(GeneID:26135[UID] OR GeneID:22927[UID] OR "SERBP1"[Gene] OR "HABP4"[Gene]) AND txid9606[Organism] AND srcdb_refseq[PROP]'
                esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
                    {"db": "protein", "term": term, "retmax": "200", "retmode": "json"}
                )
                payload = json.loads(urlopen_ipv4(esearch_url, timeout=30).decode("utf-8"))
                uids = list(payload.get("esearchresult", {}).get("idlist", []))
                if not uids:
                    uids = [
                        "NP_001018077.1",
                        "NP_001018078.1",
                        "NP_001018079.1",
                        "NP_056455.1",
                        "NP_055097.2",
                        "XP_011539711.1",
                    ]
                if "XP_004342189.1" not in uids:
                    uids.append("XP_004342189.1")
                time.sleep(0.45)

            if uids:
                post_data = urllib.parse.urlencode(
                    {
                        "db": "protein",
                        "id": ",".join(uids),
                        "rettype": "fasta",
                        "retmode": "text",
                    }
                ).encode("utf-8")
                req = urllib.request.Request(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    data=post_data,
                )
                chunks.append(urlopen_ipv4(req, timeout=60))

            if target not in ("serbp1", "stm1"):
                full_q = max(queries.values(), key=lambda q: q.length)
                hdr = (
                    full_q.header
                    if ("[" in full_q.header or "OX=" in full_q.header)
                    else f"{full_q.header} [Homo sapiens]"
                )
                chunks.append(f"{hdr}\n{full_q.sequence}\n".encode("utf-8"))

            faa_path.write_bytes(b"\n".join(chunks))

        subprocess.run(
            [
                "makeblastdb",
                "-in",
                str(faa_path),
                "-dbtype",
                "prot",
                "-title",
                f"smoke_{target}",
                "-out",
                str(db_prefix),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )

        outputs: dict[str, Path] = {}
        for qname, q in queries.items():
            tsv_out = smoke_tsv_dir / f"{qname}__smoke.tsv"
            run_local_blastp(
                db_prefix,
                q,
                self.prelim_dbsize,
                tsv_out,
                num_threads=4,
                evalue_override=None,
            )
            outputs[qname] = tsv_out
            n_lines = sum(1 for _ in tsv_out.open("r", encoding="utf-8"))
            print(f"[SMOKE BLAST] {qname}: {n_lines} HSP lines (dbsize={self.prelim_dbsize})", flush=True)
        return outputs

    def run_full_eukaryota(
        self,
        queries: dict[str, QuerySpec],
        divisions: list[str] | None = None,
        chunk_indices: set[int] | None = None,
        force: bool = False,
        tsv_subdir: str = "tsv",
    ) -> dict[str, list[Path]]:
        divs = divisions or EUKARYOTA_DIVISIONS
        tsv_dir = self.cache_dir / tsv_subdir
        chunks_dir = tsv_dir / "chunks"
        tsv_dir.mkdir(parents=True, exist_ok=True)
        chunks_dir.mkdir(parents=True, exist_ok=True)

        chunk_size = 80
        results: dict[str, list[Path]] = {qname: [] for qname in queries}

        for div in divs:
            done_marker = tsv_dir / f"{div}.done"
            div_tsvs = {qname: tsv_dir / f"{qname}__{div}.tsv" for qname in queries}
            if not force and done_marker.exists() and all(p.exists() for p in div_tsvs.values()):
                counts = {qn: sum(1 for _ in p.open("r", encoding="utf-8")) for qn, p in div_tsvs.items()}
                print(f"[CACHE] Division {div} already complete: {counts}", flush=True)
                for qn, p in div_tsvs.items():
                    results[qn].append(p)
                continue

            filenames = list_division_faa_files(div)
            file_chunks = [filenames[i : i + chunk_size] for i in range(0, len(filenames), chunk_size)]
            num_chunks = len(file_chunks)
            print(f"[DIV INFO] {div}: {len(filenames)} .protein.faa.gz files across {num_chunks} chunk(s)", flush=True)

            selected_indices = sorted(
                idx for idx in range(num_chunks) if chunk_indices is None or idx in chunk_indices
            )

            for c_idx in selected_indices:
                c_files = file_chunks[c_idx]
                c_done = chunks_dir / f"{div}_c{c_idx}.done"
                c_tsvs = {qname: chunks_dir / f"{qname}__{div}_c{c_idx}.tsv" for qname in queries}

                if not force and c_done.exists() and all(p.exists() for p in c_tsvs.values()):
                    c_counts = {qn: sum(1 for _ in p.open("r", encoding="utf-8")) for qn, p in c_tsvs.items()}
                    print(f"[CACHE] {div} chunk {c_idx}/{num_chunks - 1} already complete: {c_counts}", flush=True)
                    continue

                t_start = time.time()
                work_dir = self.cache_dir / f"work_{div}_c{c_idx}"
                shutil.rmtree(work_dir, ignore_errors=True)
                dl_dir = work_dir / "faa"
                db_dir = work_dir / "db"
                dl_dir.mkdir(parents=True, exist_ok=True)
                db_dir.mkdir(parents=True, exist_ok=True)

                try:
                    print(
                        f"[CHUNK START] {div} chunk {c_idx}/{num_chunks - 1}: {len(c_files)} files",
                        flush=True,
                    )
                    t_dl0 = time.time()
                    downloaded: list[Path] = []
                    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
                        futs = {
                            pool.submit(
                                _download_file,
                                f"{REFSEQ_RELEASE_BASE}/{div}/{fn}",
                                dl_dir / fn,
                            ): fn
                            for fn in c_files
                        }
                        for fut in concurrent.futures.as_completed(futs):
                            downloaded.append(fut.result())

                    for p in downloaded:
                        if not p.exists() or p.stat().st_size == 0:
                            raise RuntimeError(f"Missing or empty file after download: {p}")

                    total_mb = sum(p.stat().st_size for p in downloaded) / (1024 * 1024)
                    print(
                        f"[DOWNLOAD]    {div} c{c_idx}: {len(downloaded)} files ({total_mb:.1f} MB gz) in {time.time() - t_dl0:.1f}s",
                        flush=True,
                    )

                    k_shards = min(4, len(downloaded))
                    shards: list[list[Path]] = [[] for _ in range(k_shards)]
                    shard_bytes = [0] * k_shards
                    for p in sorted(downloaded, key=lambda x: x.stat().st_size, reverse=True):
                        idx = min(range(k_shards), key=lambda i: shard_bytes[i])
                        shards[idx].append(p)
                        shard_bytes[idx] += p.stat().st_size

                    t_db0 = time.time()
                    shard_dbs: list[Path] = []
                    with concurrent.futures.ThreadPoolExecutor(max_workers=k_shards) as pool:
                        futs = [
                            pool.submit(
                                _build_blast_shard,
                                idx,
                                shard_files,
                                db_dir / f"db_{idx}",
                                f"{div}_c{c_idx}_shard_{idx}",
                            )
                            for idx, shard_files in enumerate(shards)
                        ]
                        for fut in concurrent.futures.as_completed(futs):
                            shard_dbs.append(fut.result())
                    shard_dbs.sort()

                    chunk_seqs = 0
                    chunk_residues = 0
                    for db_prefix in shard_dbs:
                        s_seqs, s_res = get_blastdb_stats(db_prefix)
                        chunk_seqs += s_seqs
                        chunk_residues += s_res

                    print(
                        f"[BLASTDB]     {div} c{c_idx}: built {len(shard_dbs)} shards "
                        f"({chunk_seqs:,} seqs, {chunk_residues:,} residues) in {time.time() - t_db0:.1f}s",
                        flush=True,
                    )

                    t_b0 = time.time()
                    c_counts: dict[str, int] = {}
                    for qname, q in queries.items():
                        tmp_chunk = chunks_dir / f"{qname}__{div}_c{c_idx}.tsv.tmp"
                        tmp_chunk.unlink(missing_ok=True)
                        prelim_eval = q.evalue * PRELIM_EVALUE_MULTIPLIER
                        with tmp_chunk.open("w", encoding="utf-8") as out_fh:
                            for s_idx, db_prefix in enumerate(shard_dbs):
                                shard_tsv = work_dir / f"{qname}_shard_{s_idx}.tsv"
                                run_local_blastp(
                                    db_prefix,
                                    q,
                                    self.prelim_dbsize,
                                    shard_tsv,
                                    num_threads=4,
                                    evalue_override=prelim_eval,
                                )
                                with shard_tsv.open("r", encoding="utf-8") as in_fh:
                                    shutil.copyfileobj(in_fh, out_fh)
                                shard_tsv.unlink(missing_ok=True)
                        tmp_chunk.replace(c_tsvs[qname])
                        c_counts[qname] = sum(1 for _ in c_tsvs[qname].open("r", encoding="utf-8"))

                    c_done.write_text(
                        json.dumps(
                            {
                                "division": div,
                                "chunk_index": c_idx,
                                "num_chunks": num_chunks,
                                "files": len(c_files),
                                "total_sequences": chunk_seqs,
                                "total_residues": chunk_residues,
                                "prelim_dbsize": self.prelim_dbsize,
                                "prelim_evalue_multiplier": PRELIM_EVALUE_MULTIPLIER,
                                "hsp_counts": c_counts,
                                "elapsed_sec": round(time.time() - t_start, 2),
                            },
                            indent=2,
                        ),
                        encoding="utf-8",
                    )
                    print(
                        f"[CHUNK DONE]  {div} c{c_idx}: BLAST in {time.time() - t_b0:.1f}s | total {time.time() - t_start:.1f}s | HSPs={c_counts}",
                        flush=True,
                    )
                finally:
                    shutil.rmtree(work_dir, ignore_errors=True)

            # Merge chunks once all chunks for this division are complete
            all_chunks_done = all(
                (chunks_dir / f"{div}_c{idx}.done").exists()
                and all((chunks_dir / f"{qn}__{div}_c{idx}.tsv").exists() for qn in queries)
                for idx in range(num_chunks)
            )
            if all_chunks_done:
                div_seqs = 0
                div_residues = 0
                for idx in range(num_chunks):
                    c_meta = json.loads((chunks_dir / f"{div}_c{idx}.done").read_text(encoding="utf-8"))
                    div_seqs += int(c_meta["total_sequences"])
                    div_residues += int(c_meta["total_residues"])

                div_counts: dict[str, int] = {}
                for qname in queries:
                    tmp_final = tsv_dir / f"{qname}__{div}.tsv.tmp"
                    tmp_final.unlink(missing_ok=True)
                    with tmp_final.open("w", encoding="utf-8") as out_fh:
                        for idx in range(num_chunks):
                            cp = chunks_dir / f"{qname}__{div}_c{idx}.tsv"
                            with cp.open("r", encoding="utf-8") as in_fh:
                                shutil.copyfileobj(in_fh, out_fh)
                    tmp_final.replace(div_tsvs[qname])
                    div_counts[qname] = sum(1 for _ in div_tsvs[qname].open("r", encoding="utf-8"))
                    results[qname].append(div_tsvs[qname])
                done_marker.write_text(
                    json.dumps(
                        {
                            "division": div,
                            "files": len(filenames),
                            "chunks": num_chunks,
                            "total_sequences": div_seqs,
                            "total_residues": div_residues,
                            "prelim_dbsize": self.prelim_dbsize,
                            "prelim_evalue_multiplier": PRELIM_EVALUE_MULTIPLIER,
                            "hsp_counts": div_counts,
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )
                print(
                    f"[DIV MERGED]  {div}: {num_chunks} chunk(s), {div_seqs:,} seqs, {div_residues:,} residues, HSPs={div_counts}",
                    flush=True,
                )

        return results

    def run_against_local_db(
        self,
        queries: dict[str, QuerySpec],
        local_db: Path,
        tsv_subdir: str = "tsv",
        force: bool = False,
    ) -> tuple[dict[str, list[Path]], int, int]:
        if not local_db_exists(local_db):
            raise FileNotFoundError(f"Local BLAST DB not found at {local_db}")

        total_seqs, total_residues = get_blastdb_stats(local_db)
        tsv_dir = self.cache_dir / tsv_subdir
        tsv_dir.mkdir(parents=True, exist_ok=True)

        print(
            f"[LOCAL DB] Using {local_db} ({total_seqs:,} seqs, {total_residues:,} residues)",
            flush=True,
        )
        tsv_by_query: dict[str, list[Path]] = {}
        for qname, q in queries.items():
            out_tsv = tsv_dir / f"{qname}__local_all.tsv"
            if force or not out_tsv.exists():
                t0 = time.time()
                tmp_tsv = out_tsv.with_suffix(".tsv.tmp")
                tmp_tsv.unlink(missing_ok=True)
                run_local_blastp(
                    local_db,
                    q,
                    total_residues,
                    tmp_tsv,
                    num_threads=4,
                    evalue_override=None,
                )
                tmp_tsv.replace(out_tsv)
                n_hsps = sum(1 for _ in out_tsv.open("r", encoding="utf-8"))
                print(
                    f"[LOCAL BLAST] {qname}: {n_hsps} HSPs in {time.time() - t0:.1f}s (exact dbsize={total_residues:,})",
                    flush=True,
                )
            else:
                n_hsps = sum(1 for _ in out_tsv.open("r", encoding="utf-8"))
                print(f"[CACHE LOCAL] {qname}: {n_hsps} HSPs from {out_tsv}", flush=True)
            tsv_by_query[qname] = [out_tsv]

        return tsv_by_query, total_seqs, total_residues
