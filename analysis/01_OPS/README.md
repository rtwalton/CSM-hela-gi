# 01_OPS — OPS Morphological Analysis & Visualization

Downstream analysis of Optical Pooled Screening morphological feature data. Produces volcano plots, scatter plots, ECDF distributions, PHATE embeddings, dotplots, and montages for single and combination perturbations.

---

## `01_OPS_comparison_to_Funk.ipynb`

Validates OPS perturbation phenotype calls against the Funk et al. published reference dataset.

**Operations:**
- Loads OPS-derived morphological phenotype scores
- Cross-references against Funk et al. benchmark dataset
- Assesses consistency of phenotype calls across datasets

---

## `02_OPS_volcano_plots.ipynb`

Generates volcano plots showing morphological feature changes for each perturbation relative to intergenic controls.

**Inputs:** Per-perturbation OPS z-scored features and p-values from control comparisons

**Output:** Interactive (plotly) and static (matplotlib) volcano plots — feature effect size vs. −log₁₀(p-value)

---

## `03_OPS_scatterplots.ipynb`

Creates 2D/3D scatter plots comparing morphological feature measurements across perturbations.

**Output:** Interactive scatter plots for manual phenotype inspection and comparison

---

## `04_OPS_single_cell_ecdf_plots.ipynb`

Plots empirical cumulative distribution functions (ECDFs) of morphological features at single-cell resolution.

**Operations:**
- Loads per-perturbation single-cell feature distributions
- Overlays ECDF curves for target vs. control cells per feature
- Enables quantitative visualization of phenotypic shifts

---

## `05_OPS_genetic_interaction_montage.ipynb`

Visualizes genetic interactions in OPS data using cell montages and dimensionality reduction.

**Operations:**
1. Load OPS single-cell data by combination target (DKO + singles + controls)
2. PCA → PHATE dimensionality reduction
3. Highlight cells by genetic background (DKO, single KO, control)
4. Compose multi-panel montage figures

**Output:** High-resolution montage figures visualizing GI phenotypes

---

## `06_OPS_microscopy_profile_dotplots.ipynb`

Generates clustered dotplots of OPS morphological feature profiles.

**Operations:**
- Calls `utils.OPS_dotplot()` for single-gene and combination targets
- Dot color = z-score (feature magnitude); dot size = significance (p-value)
- Hierarchical clustering of gene targets by Spearman correlation of feature profiles

**Output:** `figures/OPS_dotplot/<COMBO>.pdf`, `figures/OPS_dotplot/<GENE>.pdf`

---

## `07_OPS_single_cell_visualization.ipynb`

Visualizes OPS single-cell data in reduced-dimensional space.

**Operations:**
1. Load per-perturbation OPS parquet data
2. PCA (50 components)
3. PHATE embedding via `utils.run_phate()`
4. Color by perturbation target, morphological features, or metadata

**Output:** Static and interactive 2D PHATE/UMAP embeddings

---

## `07B_OPS_single_cell_visualization_GI.ipynb`

Genetic interaction-focused extension of `07_OPS_single_cell_visualization.ipynb`. Very large notebook (~455k lines).

**Specializations vs. 07:**
- Loads DKO + single KO + control cells together per combination
- Colors PHATE embeddings by genetic background (DKO vs. KO1 vs. KO2 vs. control)
- Highlights cells where both guides are detected (true double-knockout)

**Output:** PHATE embeddings per combination colored by genetic interaction status

**Dependencies:** pandas, numpy, scanpy, anndata, phate, matplotlib, plotly

---

## `08_OPS_cell_coverage_histograms.ipynb`

Distribution of cells recovered per perturbation in the optical pooled screen, at both the
construct and gene-target level, split into single-gene targets, combination targets, and controls.

**Inputs:** `datasets/cell_count_summaries/OPS_cell_counts_per_{construct,gene}.csv`

**Outputs:**
- `figures/cell_coverage/OPS_cell_coverage_histogram.pdf`
- `figures/cell_coverage/OPS_cell_coverage_histogram_per_construct.pdf`

**Dependencies:** pandas, numpy, matplotlib, seaborn
