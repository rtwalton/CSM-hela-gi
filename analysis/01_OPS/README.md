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

## `07C_OPS_distance_from_control.py`

**marimo** notebook (not Jupyter — run with `marimo edit`). Interactive per-combination view of
single-cell distance from control in PCA space: dropdown selects the GI combination, a second
widget sets how many control constructs to sample as the comparison baseline.

---

## `08_OPS_cell_coverage_histograms.ipynb`

Distribution of cells recovered per perturbation in the optical pooled screen, at both the
construct and gene-target level, split into single-gene targets, combination targets, and controls.

**Inputs:** `datasets/cell_count_summaries/OPS_cell_counts_per_{construct,gene}.csv`
(built by `09_OPS_cell_count_summaries.py`)

**Outputs:**
- `figures/cell_coverage/OPS_cell_coverage_histogram.pdf`
- `figures/cell_coverage/OPS_cell_coverage_histogram_per_construct.pdf`

**Dependencies:** pandas, numpy, matplotlib, seaborn

---

## `09_OPS_cell_count_summaries.py`

Builds the OPS cell count summary tables the coverage histograms read. Counts come from the
`cell_count` column of the brieflow `CeCl-all` aggregate feature tables (the unfiltered cell
class); only the id and count columns are read, as the full tables are ~500M each.

Each control spacer is kept as its own construct rather than pooled: brieflow labels the
olfactory controls with 29 `olfactory_receptors_pseudogene_NN` pools (115 barcodes) and the
nontargeting/intergenic controls with 50 more, so the design file is joined on
`iBAR_2 == construct_barcode` (exact 5995/5995 match) to recover each spacer's real target.
`OR4F29` is in the library both as a screened gene and as an OR control spacer; the control
copy is suffixed `_OR_CONTROL` to keep the two from summing together. Gene-level counts are
cross-checked against brieflow's own `features_genes.tsv` on all 1,441 shared perturbations.

Also carries the design file's `category` column through to both tables, so downstream
plotting identifies controls from that rather than by pattern-matching perturbation names.

**Inputs:**
- `datasets/OPS/brieflow_output/aggregate/tsvs/CeCl-all_*__features_{constructs,genes}.tsv`
- `datasets/HeLa_combo_library_design.20240624-115737.csv`

**Outputs:** `datasets/cell_count_summaries/OPS_cell_counts_per_{construct,gene}.csv`
(5,995 constructs / 1,442 perturbations, 3,718,861 cells)

**Dependencies:** pandas
