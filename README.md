# SERBP1 Eukaryota RefSeq Protein BLAST Pipeline

Automated pipeline for identifying **SERBP1** orthologs, homologs, and paralogs (e.g., **HABP4**) across all **Eukaryota (`taxid:2759`)** in NCBI RefSeq proteins, overcoming NCBI Web BLAST's 5,000-hit limit and preparing phylum-level taxonomic summaries and gene-deduplicated CSV tables for downstream phylogenetic tree construction.

## Query Sequences

Source reference (read-only from Google Drive): `Q8NC51-2|SERBP1_HUMAN Isoform 2.fasta` (**402 aa**).

1. **Full-length (`full_1_402`, 402 aa)**
   - Program: `blastp`
   - Matrix: `BLOSUM62`, Gap costs: `11 1`
   - Low-complexity filter (`-seg`): `yes` (suppresses RGG-repeat false positives)
   - Composition-based statistics: `2`
   - E-value threshold: `<= 1e-3`
2. **Conserved region (`conserved_180_225`, 46 aa)**
   - Sequence (1-based inclusive 180–225): `GRGDGFDSRGKREFDRHSGSDRSGLKHEDKRGGSGSHNWGTVKDEL`
   - Program: `blastp`
   - Matrix: `BLOSUM45`, Gap costs: `15 2`
   - Word size: `2`
   - Low-complexity filter (`-seg`): `no`
   - Composition-based statistics: `2`
   - E-value threshold: `<= 0.5`

## Overcoming the 5,000-Hit Ceiling & Eukaryota-Only Effective Search Space

Instead of NCBI Web QBlast (which caps hits at 5,000 and aggressively throttles automated jobs), the pipeline streams all **8 Eukaryotic divisions** of official NCBI RefSeq Release (`mitochondrion`, `plastid`, `protozoa`, `fungi`, `plant`, `vertebrate_mammalian`, `invertebrate`, `vertebrate_other`) division-by-division, builds temporary multi-threaded local BLAST+ databases (`makeblastdb`), runs `blastp -max_target_seqs 500000` with a preliminary `-dbsize 50000000000` (and 3x generous E-value capture margin), records exact residue counts per shard via `blastdbcmd -info`, and cleans up each temporary database before moving to the next division.

- Once all 8 divisions complete, HSP E-values are rescaled linearly to the **exact total Eukaryota-only RefSeq protein residue count** (`evalue_exact = evalue_prelim * (exact_euk_residues / 50000000000)`) and filtered strictly at `<= 1e-3` (full) and `<= 0.5` (`180–225`), avoiding search-space inflation from non-Eukaryotic (bacterial/archaeal) RefSeq sequences.
- Peak temporary disk usage stays under ~18 GB.

## Isoform Collapse vs. Paralog Preservation

- **Raw tables** retain all Eukaryotic RefSeq hits (all splice isoforms).
- **Gene-deduplicated tables (`*_gene_dedup.csv`)** map accessions to NCBI `GeneID` (via `gene2refseq.gz` + Entrez GenPept fallback) and collapse multiple splice isoforms of the same `(species_taxid, gene_id)` to the single highest-scoring isoform while **preserving distinct paralogous genes within the same species** (e.g., human `SERBP1` [GeneID: 26135] and `HABP4` [GeneID: 22927]).

## Output CSV Files

Generated in `results/serbp1_human/` (excluded from Git via `.gitignore`, delivered via Google Drive; no aligned sequences included):

1. `SERBP1_human_full_1_402_raw.csv`
2. `SERBP1_human_full_1_402_gene_dedup.csv`
3. `SERBP1_human_conserved_180_225_raw.csv`
4. `SERBP1_human_conserved_180_225_gene_dedup.csv`
5. `SERBP1_human_phylum_summary.csv`

Each hit table includes `accession`, `gene_id`, `gene_symbol`, `protein_title`, full taxonomic lineage (`taxid`, `species_taxid`, `species_name`, `organism_name`, `supergroup`, `kingdom`, `phylum`, `class`, `order`, `family`, `genus`), `subject_length`, union multi-HSP `query_cover_pct`, `pct_identity`, `pct_positives`, coordinates, `bit_score`, `total_bit_score`, `evalue`, and cross-query match flags (`matched_in_other_query`, `gene_matched_in_other_query`).

## Usage

```bash
# 1. Fast Homo sapiens smoke test (verifies SERBP1 + HABP4 paralog retention & isoform collapse)
python3 run_pipeline.py --smoke-test

# 2. Full Eukaryota RefSeq Release run across all 8 divisions
python3 run_pipeline.py

# 3. Run specific divisions or 80-file chunks (checkpointed via .done markers), then export CSVs
python3 run_pipeline.py --blast-only --divisions vertebrate_other --chunks 0
python3 run_pipeline.py --blast-only --divisions vertebrate_other --chunks 1 2
python3 run_pipeline.py --export-only
```

