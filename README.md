# SERBP1 Eukaryota RefSeq Protein BLAST Pipeline

Automated pipeline for identifying **SERBP1** orthologs, homologs, and paralogs (e.g., **HABP4**) across all **Eukaryota (`taxid:2759`)** in NCBI RefSeq proteins, overcoming NCBI Web BLAST's 5,000-hit limit and preparing phylum-level taxonomic summaries and gene-deduplicated CSV tables for downstream phylogenetic tree construction.

## Query Sequences

Source references (read-only from Google Drive `Query sequence/`):

### 1. `serbp1` — `Q8NC51-2|SERBP1_HUMAN Isoform 2.fasta` (**402 aa**)
- **Full-length (`full_1_402`, 402 aa)**: `blastp`, `BLOSUM62`, gap `11 1`, `-seg yes`, `-comp_based_stats 2`, `E <= 1e-3`
- **Conserved region (`conserved_180_225`, 46 aa)**: `GRGDGFDSRGKREFDRHSGSDRSGLKHEDKRGGSGSHNWGTVKDEL`; `blastp`, `BLOSUM45`, gap `15 2`, `word_size=2`, `-seg no`, `-comp_based_stats 2`, `E <= 0.5`

### 2. `stm1` — `P39015|STM1_YEAST.fasta` (**273 aa**)
- **Full-length (`full_1_273`, 273 aa)**: `blastp`, `BLOSUM62`, gap `11 1`, `-seg yes`, `-comp_based_stats 2`, `E <= 1e-3`
- **Conserved region (`conserved_70_120`, 51 aa)**: `NNRSKDVTDSATTKKSNTRRATDRHSRTGKTDTKKKVNQGWGDDKKELSAE`; `blastp`, `BLOSUM45`, gap `15 2`, `word_size=2`, `-seg no`, `-comp_based_stats 2`, `E <= 0.5`

## Overcoming the 5,000-Hit Ceiling & Eukaryota-Only Effective Search Space

Instead of NCBI Web QBlast (which caps hits at 5,000 and aggressively throttles automated jobs), the pipeline streams all **8 Eukaryotic divisions** of official NCBI RefSeq Release (`mitochondrion`, `plastid`, `protozoa`, `fungi`, `plant`, `vertebrate_mammalian`, `invertebrate`, `vertebrate_other`) division-by-division, builds temporary multi-threaded local BLAST+ databases (`makeblastdb`), runs `blastp -max_target_seqs 500000` with a preliminary `-dbsize 50000000000` (and 3x generous E-value capture margin), records exact residue counts per shard via `blastdbcmd -info`, and cleans up each temporary database before moving to the next division.

- Once all 8 divisions complete, HSP E-values are rescaled linearly to the **exact total Eukaryota-only RefSeq protein residue count** (`evalue_exact = evalue_prelim * (exact_euk_residues / 50000000000)`) and filtered strictly at `<= 1e-3` (full) and `<= 0.5` (conserved region), avoiding search-space inflation from non-Eukaryotic (bacterial/archaeal) RefSeq sequences.
- Peak temporary disk usage stays under ~18 GB.

## Isoform Collapse vs. Paralog Preservation

- **Raw tables** retain all Eukaryotic RefSeq hits (all splice isoforms).
- **Gene-deduplicated tables (`*_gene_dedup.csv`)** map accessions to NCBI `GeneID` (via `gene2refseq.gz` + Entrez GenPept fallback) and collapse multiple splice isoforms of the same `(species_taxid, gene_id)` to the single highest-scoring isoform while **preserving distinct paralogous genes within the same species** (e.g., human `SERBP1` [GeneID: 26135] and `HABP4` [GeneID: 22927]).

## Output CSV Files

Generated in `results/<target>/` (excluded from Git via `.gitignore`, delivered via Google Drive; no aligned sequences included):

- `SERBP1_human_*` in `results/serbp1_human/` (`full_1_402`, `conserved_180_225`, `phylum_summary`)
- `STM1_yeast_*` in `results/stm1_yeast/` (`full_1_273`, `conserved_70_120`, `phylum_summary`)

Each hit table includes `accession`, `gene_id`, `gene_symbol`, `protein_title`, full taxonomic lineage (`taxid`, `species_taxid`, `species_name`, `organism_name`, `supergroup`, `kingdom`, `phylum`, `class`, `order`, `family`, `genus`), `subject_length`, union multi-HSP `query_cover_pct`, `pct_identity`, `pct_positives`, coordinates, `bit_score`, `total_bit_score`, `evalue`, and cross-query match flags (`matched_in_other_query`, `gene_matched_in_other_query`).

## Usage

```bash
# 1. Fast smoke test (verifies SERBP1+HABP4+Acanthamoeba or yeast STM1 self-hit, or custom protein + positive control)
python3 run_pipeline.py --target serbp1 --smoke-test
python3 run_pipeline.py --target stm1 --smoke-test

# 2. Full Eukaryota RefSeq Release run across all 8 divisions (preserves preset targets)
python3 run_pipeline.py --target serbp1
python3 run_pipeline.py --target stm1

# 3. Generic workflow for ANY new protein (local FASTA or Google Drive file ID; outputs CSVs + *_BLAST_parameters.md)
python3 run_pipeline.py --name MYPROT_human --fasta /path/to/myprot.fasta --conserved-range 70-120 --positive-control XP_000000001.1 --smoke-test
python3 run_pipeline.py --name MYPROT_human --fasta /path/to/myprot.fasta --conserved-range 70-120 --positive-control XP_000000001.1
python3 run_pipeline.py --name MYPROT_human --drive-id <GDRIVE_FILE_ID> --full-evalue 1e-3 --seg-evalue 0.5

# 4. Run specific divisions or 80-file chunks (checkpointed via .done markers), then export CSVs
python3 run_pipeline.py --target stm1 --blast-only --divisions vertebrate_other --chunks 0
python3 run_pipeline.py --target stm1 --blast-only --divisions vertebrate_other --chunks 1 2
python3 run_pipeline.py --target stm1 --export-only

# 4. Build persistent local 8-division Eukaryota BLAST DB (~35-40 GB, auto-detected by run_pipeline.py)
python3 build_local_db.py --divisions mitochondrion plastid protozoa fungi
python3 build_local_db.py --divisions plant
python3 build_local_db.py --divisions vertebrate_mammalian
python3 build_local_db.py --divisions invertebrate --chunks 0
python3 build_local_db.py --divisions invertebrate --chunks 1
python3 build_local_db.py --divisions vertebrate_other --chunks 0
python3 build_local_db.py --divisions vertebrate_other --chunks 1
python3 build_local_db.py --divisions vertebrate_other --chunks 2
python3 build_local_db.py --finalize
```

### Persistent Local Eukaryota BLAST DB & Output Reports

When `/home/antigravity/blastdb/refseq_eukaryota/refseq_eukaryota.pal` exists on disk, `run_pipeline.py` automatically detects and searches it directly in ~3–4 minutes without re-downloading RefSeq divisions (pass `--no-local-db` to force streaming):

- **Database documentation**: [/home/antigravity/blastdb/refseq_eukaryota/README.md](/home/antigravity/blastdb/refseq_eukaryota/README.md) (RefSeq Release 238, `2026-11-09`, `78,488,560` sequences, `48,564,777,252` aa across 8 Eukaryota divisions, 15-day retention until `2026-12-31`).
- **Outputs per run**: Gene-deduplicated and raw hit CSVs (`full_*`, optional `seg_*`, `*_phylum_summary.csv`) plus an automatically generated `<Name>_BLAST_parameters.md` run record inside the same output directory.
- **Reusable skill**: [.agents/skills/eukaryota-homolog-blast/SKILL.md](.agents/skills/eukaryota-homolog-blast/SKILL.md).


