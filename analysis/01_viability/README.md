# 01_viability — Viability Assay NGS Analysis

Quantifies cell fitness effects for each CRISPR perturbation from NGS-based proliferation assays (amplicon sequencing of guide barcodes at day 0 and day 14).

---

## `01_viability_NGS_analysis.ipynb`

Computes log fold-change (LFC) fitness scores from guide barcode count data and evaluates replicate concordance.

**Inputs:**
- `datasets/viability/HeLa_combo_screen_info.csv` — sample metadata (sample IDs, timepoints, replicates)
- `datasets/BK_HeLa_enrichment_counts_filt.20241023-135444.csv` — per-guide barcode read counts across samples

**Operations:**
1. Load read counts for day 0 (gDNA_day0) and day 14 (gDNA_day14_r1/r2/r3) samples
2. Add pseudocount of 1; convert to frequency (fraction of total reads per sample)
3. Filter guides below minimum frequency threshold in day 0 plasmid library
4. Compute log₂ fold-change (LFC) per guide: log₂(day14_freq / day0_freq) per replicate
5. Assess replicate concordance with scatter plots and Pearson correlation
6. Average LFC across replicates; compute per-gene and per-combination fitness scores
7. ROC analysis for synthetic lethal classification

**Dependencies:** pandas, numpy, scipy, sklearn, matplotlib, seaborn
