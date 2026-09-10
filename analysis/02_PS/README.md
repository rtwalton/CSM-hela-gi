# 02_PS — Perturb-seq Transcriptomic Analysis

Differential gene expression testing, visualization, and pathway enrichment analysis for single and combination CRISPR perturbations.

---

## `01_Perturbseq_DGE_edger_parallel.py`

Parallelized differential gene expression analysis using edgeR (via rpy2) for all perturbation targets.

**Inputs:**
- Per-perturbation single-cell h5ad files
- Intergenic control cells for baseline normalization

**Key functions:**

| Function | Description |
|---|---|
| `pseudobulk_aggregate()` | Sums raw counts by guide RNA construct; filters to constructs with ≥10 cells |
| `run_edger_qlf()` | edgeR quasi-likelihood F-test (glmQLFTest); TMM normalization; contrast: target vs. CONTROL; outputs logFC, logCPM, F-stat, p-value, FDR |
| `volcano_plot()` | Saves logFC vs. −log₁₀(FDR) volcano plot per target |

**Processing notes:**
- Skips targets with <2 pseudobulk replicates
- Filters genes containing any NaN values
- Runs with `Pool(cpu_count // 2)` workers in parallel

**Outputs:**
- `per_perturbation/DGE/<TARGET>.csv` — full DGE table
- `figures/DGE_volcano/<TARGET>.pdf` — volcano plot

**Dependencies:** pandas, numpy, anndata, rpy2, edgeR (R), matplotlib, multiprocessing

---

## `02_Perturbseq_DGE_comparison.ipynb`

Compares DEG sets across perturbations to identify transcriptomic signatures unique to double knockouts (genetic interaction signatures).

**Inputs:** Per-perturbation edgeR DGE result CSVs

**Operations:**
1. Load all DGE results; filter to significant DEGs (adj. p < 0.05, |log₂FC| > 0.5)
2. Venn diagram comparison of DEG sets: single KO1 ∩ KO2 vs. DKO
3. Identify genes uniquely dysregulated in DKO (non-overlapping with singles)
4. Gene set enrichment analysis (GSEA) on DKO-unique signature

**Outputs:**
- `figures/DGE_combo/<COMBO>_DEG_venn.pdf`
- `figures/DGE_combo/<COMBO>_DEG_nonoverlapping_GSEA.pdf`

---

## `03_perturbseq_single_cell_visualization_and_GSEA.ipynb`

Single-cell visualization and pathway enrichment for individual Perturb-seq targets.

**Operations:**
1. Load per-perturbation single-cell h5ad
2. PCA on z-scored gene expression
3. UMAP/PHATE embedding
4. GSEA using DEG rankings
5. Overlay pathway activity scores onto embeddings

---

## `03B_perturbseq_single_cell_visualization_and_GSEA_GI.ipynb`

Genetic interaction-focused extension of `03_perturbseq_single_cell_visualization_and_GSEA.ipynb`. Large notebook (~101k lines).

**Specializations vs. 03:**
- Loads DKO + single KO + control cells simultaneously
- Compares transcriptomes between DKO and single KO conditions
- GSEA on genes uniquely dysregulated in DKO
- Visualizes condition-specific pathway activations on joint embeddings

**Dependencies:** pandas, numpy, scanpy, anndata, phate, matplotlib, decoupler or gseapy

---

## `05_guide_umi_cell_table.py`

Builds the per-cell arm-resolved guide-dose table used to test why dual-guide calls
(`single_guide=='False'`) outperform single-guide calls (`num_features==1`) in `04_DGE_guide_call_comparison.ipynb`. Reads `../ps_guide_dose.py` (arm map, UMI parsing, knockdown readouts).

**Inputs:** per-target h5ads for the 13 gold-standard DKOs (`ps_guide_dose.GOLD_STANDARD_DKOS`); `HeLa_combo_library_design.20240624-115737.csv`; pooled `INTERGENIC_CONTROL-*` h5ads for the per-gene control baseline.

**Operations:**
1. Validate the (construct_id, arm) -> gene map against `feature_reference.csv` by iBAR sequence (gate: all 12,000 arms must resolve)
2. Compute a GEM-matched control baseline in depth-normalized log2CPTT for every targeted gene
3. Build one row per cell: guide UMI per arm (`umi_max`/`umi_min`/`umi_total`), knockdown of each arm's own target gene on both log2CPTT and z-scored `X`, and the detected/undetected arm split for single-guide cells

**Outputs:** `/mnt/disks/ps1/guide_dose/tables/guide_dose_cell_table.parquet` (out-of-repo; ps1 has room, ops1/hela-gi/PerturbSeq is guard-protected while `run_dual_guide_pipeline.sh` is active)

**Dependencies:** pandas, numpy, anndata, scanpy (via `ps_guide_dose`)

---

## `06_guide_umi_matched_comparison` / `07_guide_expression_dose_response` (ad hoc, not checked in as notebooks)

Test 1 (is the dual>single gap explained by guide UMI depth?) and Test 2 (guide expression vs.
perturbation effect) were run directly against `guide_dose_cell_table.parquet` using
`ps_guide_dose.stratum_weighted_difference`, `permutation_test`, `cluster_bootstrap`, and
`within_cell_arm_pairs`. Outputs (`/mnt/disks/ps1/guide_dose/tables/test1_*.csv`,
`test2_*.csv`, `/mnt/disks/ps1/guide_dose/figures/*.pdf`) reproduce as:
`test1_matched_summary.csv` (matched estimator vs. unmatched, with permutation p and bootstrap
CI), `test1_contamination_fraction.csv` (per-DKO mixture fraction), `test2_paired_arm_results.csv`
(within-cell guide-dose slope, confound-free), `test2_shape_model_comparison.csv` (linear vs.
threshold AIC).

**Headline result:** matching on guide UMI does not close the dual>single gap (matched
estimate -0.070 vs. unmatched -0.062, permutation p=0.0005); a small but real per-arm causal
effect of guide UMI on efficacy exists (within-cell paired slope significant, p<0.001) but is
**only visible on the depth-normalized log2CPTT readout, not on z-scored `X`** (p=0.41) — report
both when reusing this result.
