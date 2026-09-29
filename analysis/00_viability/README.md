# 00_viability — Viability Assay NGS Analysis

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

---

## `02_viability_LFC_replicate_comparison.ipynb`

Pairwise replicate LFC concordance (jointplot + Pearson r) per construct and per gene, across three
screens in `datasets/viability/processed_NGS_counts/`: A549 CRISPRko, RPE1 CRISPRi, and the HeLa GI
screen. These files ship with LFC precomputed, so no re-normalization from raw counts happens here.

---

## `03_DKO_predicted_performance.ipynb`

Estimates the **technical** DKO hit rate from single-KO guide reliability (TPR/FPR at a given LFC
cutoff), assuming the two guides on a construct behave independently. Essentiality ground truth is
DepMap CRISPR gene effect at `depmap_cutoff = -0.5`.

Not a genetic-interaction or additivity model — it only asks what fraction of DKO constructs would
register as hits for purely technical reasons.
