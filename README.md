# Scripts for Ongoing Gene Erosion in *Burkholderia mallei*

This repository contains the custom Python and R scripts used for comparative genomic, phylogenetic, parsimony, and chromosomal analyses of 32 publicly available *Burkholderia mallei* genomes using 5,431 single-copy genes conserved across 178 complete *Burkholderia pseudomallei* genomes as an ancestral reference.

The accompanying supporting datasets (`Supporting_Data.zip`) are archived on Zenodo (`https://doi.org/10.5281/zenodo.25080048`).

## Scripts

| File | Language | Description |
| :--- | :---: | :--- |
| `orf_start_stop_identification.py` | Python | Identifies valid start/stop codon pairs and evaluates open reading frame (ORF) integrity in synteny-validated *B. mallei* genomic blocks relative to the reference *B. pseudomallei* coding sequence. |
| `pairwise_alignment_indel_metrics.py` | Python | Performs global pairwise nucleotide alignment (Biopython `PairwiseAligner`) between inferred *B. mallei* and reference *B. pseudomallei* coding sequences and extracts indel counts, sizes, frame-shift status, and concise indel signatures. |
| `fitch_parsimony_and_ci.R` | R | Computes unweighted binary Fitch parsimony (`s`, `CI`, `H`, and monophyletic/homoplastic/singleton classification) for the 570 ORF modification-only and 830 regional sequence loss-only loci, and unordered multistate Fitch parsimony for the 128 universally modified polymorphic loci. |
| `terminal_branch_correlation.R` | R | Extracts tip terminal branch lengths from the rooted core-gene phylogeny, evaluates Spearman's rank correlations with per-genome strain-specific singleton counts, and optionally generates the two-panel scatter plot. |
| `chromosomal_clustering.py` | Python | Summarizes chromosomal locus distributions across *B. pseudomallei* K96243 Chromosomes 1 and 2 and groups adjacent regional sequence loss and mixed eroded loci into position-contiguous regions and same-strain contiguous segments. |

## Requirements

- **Python** (>= 3.10): `biopython` (v1.83)
- **R** (v4.4.0): `ape` (v5.8.1), `phangorn` (v2.12.1)
- **Optional (for plotting in `terminal_branch_correlation.R`)**: `ggplot2` (v4.0.3), `patchwork`

## Usage Examples

After extracting `Supporting_Data.zip` from Zenodo:

```bash
# 1. Binary and multistate Fitch parsimony and consistency index (CI)
Rscript fitch_parsimony_and_ci.R \
  Supporting_Data/04_core_gene_ML_tree_32Bm_1Bp.nwk \
  Supporting_Data/05_binary_parsimony_570_ORFmod_830_seqloss.csv \
  Supporting_Data/06_multistate_parsimony_128_universally_modified.csv

# 2. Terminal branch length vs. strain-specific singleton correlations (optional JPEG output)
Rscript terminal_branch_correlation.R \
  Supporting_Data/04_core_gene_ML_tree_32Bm_1Bp.nwk \
  Supporting_Data/07_terminal_branch_lengths_and_singletons_32strains.csv \
  terminal_branch_correlation.jpg

# 3. Chromosomal distribution and contiguous deletion clustering
python chromosomal_clustering.py \
  Supporting_Data/01_reference_loci_K96243_5431.csv \
  Supporting_Data/02_gene_erosion_states_and_indels_5431x32.csv
```
