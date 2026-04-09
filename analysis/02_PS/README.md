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
