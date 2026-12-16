from __future__ import annotations

import csv
import json
import re
import statistics
import subprocess
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from src.net_utils import force_ipv4, urlopen_ipv4
from src.queries import TARGETS, QuerySpec, TargetConfig
from src.taxonomy import TaxonomyDB

force_ipv4()

GENE2REFSEQ_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2refseq.gz"

RAW_COLUMNS = [
    "accession",
    "gene_id",
    "gene_symbol",
    "protein_title",
    "taxid",
    "species_taxid",
    "species_name",
    "organism_name",
    "supergroup",
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "subject_length",
    "query_cover_pct",
    "pct_identity",
    "pct_positives",
    "alignment_length",
    "query_start",
    "query_end",
    "subject_start",
    "subject_end",
    "num_hsps",
    "bit_score",
    "total_bit_score",
    "evalue",
    "matched_in_other_query",
    "gene_matched_in_other_query",
]

DEDUP_COLUMNS = RAW_COLUMNS + [
    "isoform_count_for_gene",
    "species_paralog_count",
]


def build_summary_columns(seg_prefix: str | None = "seg180_225") -> list[str]:
    cols = [
        "supergroup",
        "kingdom",
        "phylum",
        "full_raw_hits",
        "full_unique_genes",
        "full_unique_species",
        "full_best_evalue",
        "full_max_bit_score",
        "full_median_query_cover_pct",
    ]
    if seg_prefix:
        cols.extend(
            [
                f"{seg_prefix}_raw_hits",
                f"{seg_prefix}_unique_genes",
                f"{seg_prefix}_unique_species",
                f"{seg_prefix}_best_evalue",
                f"{seg_prefix}_max_bit_score",
                f"{seg_prefix}_median_query_cover_pct",
            ]
        )
    cols.extend(["union_unique_genes", "union_unique_species", "representative_hits"])
    return cols


SUMMARY_COLUMNS = build_summary_columns()


@dataclass(frozen=True)
class HspRecord:
    slen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    length: int
    pident: float
    ppos: float
    evalue: float
    bitscore: float
    stitle: str


def parse_stitle(saccver: str, stitle: str) -> tuple[str, str]:
    """Extract (protein_title, header_organism) from FASTA stitle with balanced trailing [...]."""
    text = stitle.strip()
    if text.startswith(saccver + " "):
        text = text[len(saccver) + 1 :].strip()

    organism = ""
    title = text
    if text.endswith("]"):
        depth = 0
        open_idx = -1
        for i in range(len(text) - 1, -1, -1):
            ch = text[i]
            if ch == "]":
                depth += 1
            elif ch == "[":
                depth -= 1
                if depth == 0:
                    open_idx = i
                    break
        if open_idx != -1:
            organism = text[open_idx + 1 : -1].strip()
            title = text[:open_idx].strip()

    return title, organism


def compute_union_coverage_pct(hsps: list[HspRecord], query_len: int) -> float:
    intervals = sorted((min(h.qstart, h.qend), max(h.qstart, h.qend)) for h in hsps)
    merged: list[tuple[int, int]] = []
    for s, e in intervals:
        if not merged or s > merged[-1][1] + 1:
            merged.append((s, e))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
    covered = sum(e - s + 1 for s, e in merged)
    return round(min(100.0, 100.0 * covered / query_len), 2)


def aggregate_tsv_hits(
    tsv_paths: list[Path],
    query: QuerySpec,
    evalue_scale: float = 1.0,
) -> dict[str, dict]:
    by_acc: dict[str, list[HspRecord]] = defaultdict(list)
    seen_hsp_keys: dict[str, set[tuple]] = defaultdict(set)

    for p in tsv_paths:
        if not p.exists():
            continue
        with p.open("r", encoding="utf-8") as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t", 11)
                if len(parts) < 12:
                    continue
                saccver = parts[0].strip()
                slen = int(parts[1])
                qstart = int(parts[2])
                qend = int(parts[3])
                sstart = int(parts[4])
                send = int(parts[5])
                length = int(parts[6])
                pident = float(parts[7])
                ppos = float(parts[8])
                scaled_eval = float(parts[9]) * evalue_scale
                if scaled_eval > query.evalue:
                    continue
                bitscore = float(parts[10])
                stitle = parts[11]

                dedup_sig = (qstart, qend, sstart, send, length, bitscore, round(scaled_eval, 12))
                if dedup_sig in seen_hsp_keys[saccver]:
                    continue
                seen_hsp_keys[saccver].add(dedup_sig)
                by_acc[saccver].append(
                    HspRecord(
                        slen=slen,
                        qstart=qstart,
                        qend=qend,
                        sstart=sstart,
                        send=send,
                        length=length,
                        pident=pident,
                        ppos=ppos,
                        evalue=scaled_eval,
                        bitscore=bitscore,
                        stitle=stitle,
                    )
                )

    aggregated: dict[str, dict] = {}
    for acc, hsps in by_acc.items():
        min_eval = min(h.evalue for h in hsps)
        if min_eval > query.evalue:
            continue
        formatted_eval = 0.0 if min_eval == 0.0 else float(f"{min_eval:.4g}")
        best = max(hsps, key=lambda h: (h.bitscore, -h.evalue, h.length))
        header_title, header_org = parse_stitle(acc, best.stitle)
        aggregated[acc] = {
            "accession": acc,
            "subject_length": best.slen,
            "query_cover_pct": compute_union_coverage_pct(hsps, query.length),
            "pct_identity": round(best.pident, 2),
            "pct_positives": round(best.ppos, 2),
            "alignment_length": best.length,
            "query_start": best.qstart,
            "query_end": best.qend,
            "subject_start": best.sstart,
            "subject_end": best.send,
            "num_hsps": len(hsps),
            "bit_score": round(best.bitscore, 2),
            "total_bit_score": round(sum(h.bitscore for h in hsps), 2),
            "evalue": formatted_eval,
            "header_title": header_title,
            "header_organism": header_org,
        }
    return aggregated


def _parse_genpept_blocks(gp_text: str) -> dict[str, dict]:
    parsed: dict[str, dict] = {}
    for block in gp_text.split("\n//"):
        if not block.strip():
            continue
        m_ver = re.search(r"^VERSION\s+(\S+)", block, re.M)
        if not m_ver:
            continue
        acc = m_ver.group(1).strip()

        m_def = re.search(r"^DEFINITION\s+(.*?)(?=\n[A-Z_]+\s)", block, re.M | re.S)
        definition = ""
        if m_def:
            definition = re.sub(r"\s+", " ", m_def.group(1)).strip().rstrip(".")
            # Remove trailing [Organism] if present so it matches clean protein title
            _, _ = parse_stitle(acc, definition)
            if definition.endswith("]"):
                t_clean, _ = parse_stitle(acc, definition)
                if t_clean:
                    definition = t_clean

        m_tax = re.search(r'/db_xref="taxon:(\d+)"', block)
        m_geneid = re.search(r'/db_xref="GeneID:(\d+)"', block)
        m_sym = re.search(r'/gene="([^"]+)"', block)

        parsed[acc] = {
            "taxid": int(m_tax.group(1)) if m_tax else None,
            "gene_id": m_geneid.group(1) if m_geneid else "",
            "gene_symbol": m_sym.group(1) if m_sym else "",
            "gp_title": definition,
        }
    return parsed


def resolve_accession_metadata(
    all_hits_header: dict[str, tuple[str, str]],
    cache_dir: Path,
    taxonomy: TaxonomyDB,
) -> dict[str, dict]:
    """Map accession -> {taxid, gene_id, gene_symbol, protein_title} with gene2refseq.gz + GenPept efetch."""
    cache_path = cache_dir / "acc_gene_meta.json"
    meta: dict[str, dict] = {}
    if cache_path.exists() and cache_path.stat().st_size > 0:
        try:
            meta = json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            meta = {}

    missing = set(all_hits_header.keys()) - set(meta.keys())
    print(f"[META] Total unique accessions={len(all_hits_header)}, cached={len(meta)}, missing={len(missing)}", flush=True)

    # Stream gene2refseq.gz for bulk lookups (>2,500 accessions)
    if len(missing) > 2500:
        wanted_path = cache_dir / "wanted_accs.txt"
        matched_path = cache_dir / "gene2refseq_matched.tsv"
        wanted_path.write_text("\n".join(sorted(missing)) + "\n", encoding="utf-8")

        awk_cmd = (
            "set -euo pipefail; "
            f'curl -4 -fsSL --retry 4 --retry-delay 3 "{GENE2REFSEQ_URL}" '
            "| gzip -dc "
            f"| awk -F'\\t' 'NR==FNR {{w[$1]=1; next}} ($6 in w) {{print $6 \"\\t\" $1 \"\\t\" $2 \"\\t\" $16}}' "
            f'"{wanted_path}" - > "{matched_path}"'
        )
        print("[META] Streaming NCBI gene2refseq.gz for bulk GeneID/TaxID annotation...", flush=True)
        t0 = time.time()
        subprocess.run(["bash", "-c", awk_cmd], check=True)
        g2r_hits = 0
        with matched_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                acc, tax_s, gid_s, sym = parts[0], parts[1], parts[2], parts[3]
                if sym == "-":
                    sym = ""
                if gid_s == "-":
                    gid_s = ""
                tax_val = int(tax_s) if tax_s.isdigit() else None
                hdr_title, _ = all_hits_header.get(acc, ("", ""))
                prev = meta.get(acc)
                if prev is None or (not prev.get("gene_symbol") and sym):
                    meta[acc] = {
                        "taxid": tax_val,
                        "gene_id": gid_s,
                        "gene_symbol": sym,
                        "protein_title": hdr_title,
                    }
                    g2r_hits += 1
        print(f"[META] gene2refseq.gz matched {g2r_hits} rows in {time.time() - t0:.1f}s", flush=True)

    still_missing = sorted(set(all_hits_header.keys()) - set(meta.keys()))
    if still_missing:
        print(f"[META] Fetching GenPept metadata via Entrez efetch for {len(still_missing)} accessions...", flush=True)
        last_call = 0.0
        for i in range(0, len(still_missing), 200):
            batch = still_missing[i : i + 200]
            elapsed = time.time() - last_call
            if elapsed < 0.45:
                time.sleep(0.45 - elapsed)
            last_call = time.time()

            post_data = urllib.parse.urlencode(
                {
                    "db": "protein",
                    "id": ",".join(batch),
                    "rettype": "gp",
                    "retmode": "text",
                }
            ).encode("utf-8")
            req = urllib.request.Request(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                data=post_data,
            )
            try:
                gp_txt = urlopen_ipv4(req, timeout=60).decode("utf-8", errors="replace")
                parsed = _parse_genpept_blocks(gp_txt)
            except Exception as exc:
                print(f"[WARN] efetch batch {i} failed: {exc}", flush=True)
                parsed = {}

            for acc in batch:
                hdr_title, hdr_org = all_hits_header[acc]
                rec = parsed.get(acc)
                if rec:
                    meta[acc] = {
                        "taxid": rec["taxid"],
                        "gene_id": rec["gene_id"],
                        "gene_symbol": rec["gene_symbol"],
                        "protein_title": hdr_title or rec["gp_title"],
                    }
                else:
                    meta[acc] = {
                        "taxid": None,
                        "gene_id": "",
                        "gene_symbol": "",
                        "protein_title": hdr_title,
                    }

    # Final TaxID fallback via local taxdump organism name or UniProt OX=/OS= resolution
    fallback_count = 0
    for acc, (hdr_title, hdr_org) in all_hits_header.items():
        rec = meta.setdefault(
            acc,
            {"taxid": None, "gene_id": "", "gene_symbol": "", "protein_title": hdr_title},
        )
        if not rec.get("protein_title") and hdr_title:
            rec["protein_title"] = hdr_title
        if rec.get("taxid") is None:
            tid = taxonomy.get_taxid_by_name(hdr_org) if hdr_org else None
            if tid is None and hdr_title:
                m_ox = re.search(r"\bOX=(\d+)\b", hdr_title)
                if m_ox:
                    tid = int(m_ox.group(1))
                else:
                    m_os = re.search(r"\bOS=(.+?)(?:\s+(?:OX|GN|PE|SV)=|$)", hdr_title)
                    if m_os:
                        tid = taxonomy.get_taxid_by_name(m_os.group(1))
            if tid is not None:
                rec["taxid"] = tid
                fallback_count += 1

    if fallback_count:
        print(f"[META] Resolved {fallback_count} remaining TaxIDs via local taxdump organism names", flush=True)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(meta), encoding="utf-8")
    return meta


def _build_euk_rows(
    hits_by_acc: dict[str, dict],
    meta: dict[str, dict],
    taxonomy: TaxonomyDB,
) -> list[dict]:
    rows: list[dict] = []
    for acc, h in hits_by_acc.items():
        m = meta.get(acc, {})
        raw_taxid = m.get("taxid")
        if raw_taxid is None:
            continue
        taxid = int(raw_taxid)
        if not taxonomy.is_eukaryote(taxid):
            continue

        lin = taxonomy.get_lineage(taxid)
        gene_id = str(m.get("gene_id") or "").strip()
        gene_symbol = str(m.get("gene_symbol") or "").strip()
        protein_title = str(m.get("protein_title") or h["header_title"] or "").strip()

        rows.append(
            {
                "accession": acc,
                "gene_id": gene_id,
                "gene_symbol": gene_symbol,
                "protein_title": protein_title,
                "taxid": lin.taxid,
                "species_taxid": lin.species_taxid,
                "species_name": lin.species_name,
                "organism_name": lin.organism_name,
                "supergroup": lin.supergroup,
                "kingdom": lin.kingdom,
                "phylum": lin.phylum,
                "class": lin.class_name,
                "order": lin.order_name,
                "family": lin.family_name,
                "genus": lin.genus_name,
                "subject_length": h["subject_length"],
                "query_cover_pct": h["query_cover_pct"],
                "pct_identity": h["pct_identity"],
                "pct_positives": h["pct_positives"],
                "alignment_length": h["alignment_length"],
                "query_start": h["query_start"],
                "query_end": h["query_end"],
                "subject_start": h["subject_start"],
                "subject_end": h["subject_end"],
                "num_hsps": h["num_hsps"],
                "bit_score": h["bit_score"],
                "total_bit_score": h["total_bit_score"],
                "evalue": h["evalue"],
            }
        )
    return rows


def _gene_key(row: dict) -> tuple[int, str]:
    if row["gene_id"]:
        return (int(row["species_taxid"]), f"G:{row['gene_id']}")
    return (int(row["species_taxid"]), f"A:{row['accession']}")


def _deduplicate_by_gene(rows: list[dict]) -> list[dict]:
    groups: dict[tuple[int, str], list[dict]] = defaultdict(list)
    species_genes: dict[int, set[tuple[int, str]]] = defaultdict(set)
    for r in rows:
        gk = _gene_key(r)
        groups[gk].append(r)
        species_genes[int(r["species_taxid"])].add(gk)

    deduped: list[dict] = []
    for gk, grp in groups.items():
        best = min(
            grp,
            key=lambda r: (
                -float(r["bit_score"]),
                float(r["evalue"]),
                -float(r["query_cover_pct"]),
                0 if str(r["accession"]).startswith("NP_") else 1,
                str(r["accession"]),
            ),
        )
        row_copy = dict(best)
        row_copy["isoform_count_for_gene"] = len(grp)
        row_copy["species_paralog_count"] = len(species_genes[int(best["species_taxid"])])
        deduped.append(row_copy)

    deduped.sort(
        key=lambda r: (
            -float(r["bit_score"]),
            float(r["evalue"]),
            -float(r["query_cover_pct"]),
            str(r["accession"]),
        )
    )
    return deduped


def _write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def _format_evalue(val: float) -> str:
    if val == 0.0:
        return "0.0"
    return f"{val:.3g}"


def _build_phylum_summary(
    full_raw: list[dict],
    full_dedup: list[dict],
    seg_raw: list[dict],
    seg_dedup: list[dict],
    seg_prefix: str | None = "seg180_225",
) -> list[dict]:
    phylum_keys: set[tuple[str, str, str]] = set()
    for r in full_raw + seg_raw:
        phylum_keys.add((r["supergroup"], r["kingdom"], r["phylum"]))

    full_raw_by_p: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    seg_raw_by_p: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    full_dedup_by_p: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    seg_dedup_by_p: dict[tuple[str, str, str], list[dict]] = defaultdict(list)

    for r in full_raw:
        full_raw_by_p[(r["supergroup"], r["kingdom"], r["phylum"])].append(r)
    for r in seg_raw:
        seg_raw_by_p[(r["supergroup"], r["kingdom"], r["phylum"])].append(r)
    for r in full_dedup:
        full_dedup_by_p[(r["supergroup"], r["kingdom"], r["phylum"])].append(r)
    for r in seg_dedup:
        seg_dedup_by_p[(r["supergroup"], r["kingdom"], r["phylum"])].append(r)

    summary_rows: list[dict] = []
    for pkey in phylum_keys:
        sg, kg, ph = pkey
        f_raw = full_raw_by_p[pkey]
        s_raw = seg_raw_by_p[pkey]
        f_dd = full_dedup_by_p[pkey]
        s_dd = seg_dedup_by_p[pkey]

        f_genes = {_gene_key(r) for r in f_dd}
        f_species = {int(r["species_taxid"]) for r in f_dd}
        s_genes = {_gene_key(r) for r in s_dd}
        s_species = {int(r["species_taxid"]) for r in s_dd}

        union_genes = f_genes | s_genes
        union_species = f_species | s_species

        reps: list[str] = []
        seen_rep_species: set[int] = set()
        for r in f_dd + s_dd:
            sp_tid = int(r["species_taxid"])
            if sp_tid in seen_rep_species:
                continue
            seen_rep_species.add(sp_tid)
            sym = r["gene_symbol"] or (f"GeneID:{r['gene_id']}" if r["gene_id"] else "unannotated")
            reps.append(f"{r['species_name']}: {sym} ({r['accession']}, E={_format_evalue(float(r['evalue']))})")
            if len(reps) >= 5:
                break

        row = {
            "supergroup": sg,
            "kingdom": kg,
            "phylum": ph,
            "full_raw_hits": len(f_raw),
            "full_unique_genes": len(f_genes),
            "full_unique_species": len(f_species),
            "full_best_evalue": min(float(r["evalue"]) for r in f_raw) if f_raw else "",
            "full_max_bit_score": max(float(r["bit_score"]) for r in f_raw) if f_raw else "",
            "full_median_query_cover_pct": (
                round(statistics.median(float(r["query_cover_pct"]) for r in f_dd), 2) if f_dd else ""
            ),
            "union_unique_genes": len(union_genes),
            "union_unique_species": len(union_species),
            "representative_hits": "; ".join(reps),
        }
        if seg_prefix:
            row.update(
                {
                    f"{seg_prefix}_raw_hits": len(s_raw),
                    f"{seg_prefix}_unique_genes": len(s_genes),
                    f"{seg_prefix}_unique_species": len(s_species),
                    f"{seg_prefix}_best_evalue": min(float(r["evalue"]) for r in s_raw) if s_raw else "",
                    f"{seg_prefix}_max_bit_score": max(float(r["bit_score"]) for r in s_raw) if s_raw else "",
                    f"{seg_prefix}_median_query_cover_pct": (
                        round(statistics.median(float(r["query_cover_pct"]) for r in s_dd), 2) if s_dd else ""
                    ),
                }
            )
        summary_rows.append(row)

    summary_rows.sort(
        key=lambda r: (
            -int(r["union_unique_species"]),
            -int(r["union_unique_genes"]),
            r["kingdom"],
            r["phylum"],
        )
    )
    return summary_rows


def enrich_and_export_all(
    queries: dict[str, QuerySpec],
    tsv_by_query: dict[str, list[Path]],
    cache_dir: Path,
    out_dir: Path,
    taxonomy: TaxonomyDB,
    evalue_scale: float = 1.0,
    target_cfg: TargetConfig | None = None,
) -> dict[str, Path]:
    cfg = target_cfg or TARGETS["serbp1"]
    full_q = queries[cfg.full_key]
    full_hits = aggregate_tsv_hits(tsv_by_query[cfg.full_key], full_q, evalue_scale=evalue_scale)

    has_seg = bool(cfg.seg_key and cfg.seg_key in queries)
    if has_seg and cfg.seg_key:
        seg_q = queries[cfg.seg_key]
        seg_hits = aggregate_tsv_hits(tsv_by_query[cfg.seg_key], seg_q, evalue_scale=evalue_scale)
    else:
        seg_hits = {}

    all_headers: dict[str, tuple[str, str]] = {}
    for acc, h in full_hits.items():
        all_headers[acc] = (h["header_title"], h["header_organism"])
    for acc, h in seg_hits.items():
        if acc not in all_headers:
            all_headers[acc] = (h["header_title"], h["header_organism"])

    meta = resolve_accession_metadata(all_headers, cache_dir, taxonomy)

    full_raw = _build_euk_rows(full_hits, meta, taxonomy)
    seg_raw = _build_euk_rows(seg_hits, meta, taxonomy) if has_seg else []

    full_acc_set = {r["accession"] for r in full_raw}
    seg_acc_set = {r["accession"] for r in seg_raw}
    full_gene_set = {_gene_key(r) for r in full_raw}
    seg_gene_set = {_gene_key(r) for r in seg_raw}

    for r in full_raw:
        r["matched_in_other_query"] = r["accession"] in seg_acc_set if has_seg else False
        r["gene_matched_in_other_query"] = _gene_key(r) in seg_gene_set if has_seg else False
    for r in seg_raw:
        r["matched_in_other_query"] = r["accession"] in full_acc_set
        r["gene_matched_in_other_query"] = _gene_key(r) in full_gene_set

    sort_key = lambda r: (-float(r["bit_score"]), float(r["evalue"]), -float(r["query_cover_pct"]), str(r["accession"]))
    full_raw.sort(key=sort_key)
    seg_raw.sort(key=sort_key)

    full_dedup = _deduplicate_by_gene(full_raw)
    seg_dedup = _deduplicate_by_gene(seg_raw) if has_seg else []
    summary_cols = build_summary_columns(cfg.seg_summary_prefix if has_seg else None)
    summary_rows = _build_phylum_summary(
        full_raw,
        full_dedup,
        seg_raw,
        seg_dedup,
        seg_prefix=cfg.seg_summary_prefix if has_seg else None,
    )

    out_files = {
        "full_raw": out_dir / f"{cfg.file_prefix}_{cfg.full_key}_raw.csv",
        "full_dedup": out_dir / f"{cfg.file_prefix}_{cfg.full_key}_gene_dedup.csv",
        "phylum_summary": out_dir / f"{cfg.file_prefix}_phylum_summary.csv",
    }
    _write_csv(out_files["full_raw"], RAW_COLUMNS, full_raw)
    _write_csv(out_files["full_dedup"], DEDUP_COLUMNS, full_dedup)
    _write_csv(out_files["phylum_summary"], summary_cols, summary_rows)

    if has_seg and cfg.seg_key:
        out_files["seg_raw"] = out_dir / f"{cfg.file_prefix}_{cfg.seg_key}_raw.csv"
        out_files["seg_dedup"] = out_dir / f"{cfg.file_prefix}_{cfg.seg_key}_gene_dedup.csv"
        _write_csv(out_files["seg_raw"], RAW_COLUMNS, seg_raw)
        _write_csv(out_files["seg_dedup"], DEDUP_COLUMNS, seg_dedup)

    print(
        f"[EXPORT:{cfg.target_id}] full_raw={len(full_raw)}, full_dedup={len(full_dedup)} | "
        f"seg_raw={len(seg_raw)}, seg_dedup={len(seg_dedup)} | phyla={len(summary_rows)}",
        flush=True,
    )
    return out_files
