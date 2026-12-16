---
name: eukaryota-homolog-blast
description: Reusable two-tier Eukaryota RefSeq Protein BLAST workflow for finding orthologs, paralogs, and remote homologs of any protein query using the local 8-division Eukaryota DB or NCBI streaming, including isoform deduplication, phylum summaries, parameter reports, and Google Drive delivery.
---

# Eukaryota Two-Tier RefSeq Protein BLAST Workflow

Use this workflow when searching **NCBI RefSeq Protein (`Eukaryota`, `taxid:2759`)** for orthologs, paralogs, and divergent/remote homologs of a protein query across all eukaryotic phyla while bypassing the 5,000-hit web limit (`-max_target_seqs 500000`).

## 1. Required & Optional Inputs

Collect from the user before running:
- **Target name** (`--name`): Prefix for output files and folder (e.g., `MYPROT_human`).
- **Query sequence**: Either a local single-sequence protein FASTA (`--fasta /path/to/query.fasta`) or a Google Drive file ID (`--drive-id <FILE_ID>`).
- **Conserved motif/domain range** (`--conserved-range START-END`, optional): 1-based inclusive residue coordinates for remote-homolog sensitivity (e.g., `180-225` or `70-120`). Omit to run full-length BLAST only.
- **Positive control accession** (`--positive-control <ACC>`, optional): Known divergent RefSeq accession (e.g., `XP_004342189.1`) or self-hit accession (e.g., `NP_013251.1`) to verify automatically.
- **E-value thresholds** (optional overrides): `--full-evalue` (default `1e-3`), `--seg-evalue` (default `0.5`).

## 2. Database Modes & Retention

Code repository: `/home/antigravity/MohanXue/SERBP1-Workspace`

- **Primary — Persistent Local 8-Division DB (~3–4 min)**:
  - Path prefix: `/home/antigravity/blastdb/refseq_eukaryota/refseq_eukaryota` (documented in [/home/antigravity/blastdb/refseq_eukaryota/README.md](/home/antigravity/blastdb/refseq_eukaryota/README.md)).
  - Version & scope: RefSeq Release 238 (`2026-11-09`), 44 shards, `78,488,560` sequences, `48,564,777,252` aa across all 8 Eukaryota divisions (`mitochondrion`, `plastid`, `protozoa`, `fungi`, `plant`, `vertebrate_mammalian`, `invertebrate`, `vertebrate_other`).
  - Auto-detected by `run_pipeline.py` while `.pal` exists on disk (15-day retention until `2026-12-31`).
- **Fallback — Streaming 8-Division RefSeq FTP (`--no-local-db` or after expiry)**:
  - Downloads and runs shard chunks incrementally with checkpoint `.done` markers, `-dbsize 50000000000` preliminary filter (`2x` cutoff), `blastdbcmd -info` exact residue summation, and linear E-value rescaling.
  - Supports `--blast-only --divisions <div...> --chunks <idx...>` followed by `--export-only`.
  - Requires interactive Turbo mode (or `ftp.ncbi.nlm.nih.gov` and `eutils.ncbi.nlm.nih.gov` allowed).

## 3. Two-Tier BLASTP Parameter Standard

| Parameter | Tier 1: Full-Length (Orthologs & Paralogs) | Tier 2: Conserved Region (Remote Homologs) |
|---|---|---|
| Scoring matrix | `BLOSUM62` | `BLOSUM45` |
| Gap open / extend | `11` / `1` | `15` / `2` |
| Word size (`-word_size`) | `3` (default) | `2` |
| Low-complexity filter (`-seg`) | `yes` | `no` |
| Composition stats (`-comp_based_stats`) | `2` | `2` |
| Final E-value cutoff | `<= 1e-3` | `<= 0.5` |
| Max targets (`-max_target_seqs`) | `500000` | `500000` |

## 4. Execution Steps

Run commands from `/home/antigravity/MohanXue/SERBP1-Workspace`:

1. **Smoke test first (fast, ~5–15 s)** to validate FASTA parsing, conserved extraction, metadata resolution, and positive control detection:
   ```bash
   python3 run_pipeline.py \
     --name <NAME> \
     --fasta /path/to/query.fasta \
     --conserved-range 70-120 \
     --positive-control <ACCESSION> \
     --smoke-test --force
   ```
   (Substitute `--drive-id <FILE_ID>` for `--fasta ...`, or omit `--conserved-range` for full-length only.)

2. **Full Eukaryota RefSeq search**:
   ```bash
   python3 run_pipeline.py \
     --name <NAME> \
     --fasta /path/to/query.fasta \
     --conserved-range 70-120 \
     --positive-control <ACCESSION>
   ```
   Preset regression runs remain available via `--target serbp1` and `--target stm1`.

3. **Verify outputs** under `results/<name_lowercase>/`:
   - `<Name>_full_1_<L>_raw.csv` & `<Name>_full_1_<L>_gene_dedup.csv`
   - `<Name>_conserved_<S>_<E>_raw.csv` & `<Name>_conserved_<S>_<E>_gene_dedup.csv` (when `--conserved-range` is set)
   - `<Name>_phylum_summary.csv`
   - `<Name>_BLAST_parameters.md` (automatically written alongside CSVs)
   - Confirm: zero non-Eukaryota taxids, non-empty `phylum`/`species_name`, `0 < query_cover_pct <= 100` (multi-HSP interval union), gene-level deduplication within `(species_taxid, gene_id)` preserving distinct paralogs, and zero aligned sequence columns.

## 5. Delivery & Repository Hygiene

- **Google Drive upload**:
  1. Create subfolder `BLAST_<Name>_RefSeq_Eukaryota` inside `Multisequence alignment/` (`1BUHxewlLT1z6VFk_nScsmWRC7xhGRc8L`):
     ```bash
     gdrive mutate mkdir "BLAST_<Name>_RefSeq_Eukaryota" --parent 1BUHxewlLT1z6VFk_nScsmWRC7xhGRc8L
     ```
  2. Upload all generated CSV files and `<Name>_BLAST_parameters.md` into that folder using `gdrive mutate upload <file> --parent <NEW_FOLDER_ID>`.
  3. Create a `.url.json` artifact (`UserFacing: true`) pointing to `https://drive.google.com/drive/folders/<NEW_FOLDER_ID>`.
- **GitHub (`MohanXue/SERBP1-Workspace`)**: Keep code-only — **never** commit CSVs, TSVs, XMLs, taxonomy dumps, or `results/` (enforced by `.gitignore`).
