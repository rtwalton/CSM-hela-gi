# 03_integrated_OPS_PS — Cross-Modality Integration & GI Quantification

Integrates OPS morphological profiles, Perturb-seq transcriptomics, and viability measurements to quantify genetic interactions (GI) and generate per-combination summary figures.

---

## `01_OPS_perturbseq_viability_integration.ipynb`

Merges all three data modalities into a unified per-perturbation feature matrix. Largest notebook in the pipeline (~579k lines).

**Inputs:**
- OPS per-perturbation data (PCA coordinates + z-scored morphological features)
- Perturb-seq per-perturbation data (z-scored gene expression)
- Viability measurements (cell proliferation / survival for DKOs)

**Operations:**
1. Load and format OPS z-scored features
2. Load and format Perturb-seq z-scored GEX
3. Align perturbation nomenclature across modalities
4. Scale modalities to comparable ranges
5. Concatenate into a combined feature matrix keyed by perturbation ID
6. Annotate with viability metadata (fitness scores, GI labels)

**Output:** Merged AnnData object combining all three modalities

---

## `02_dimensionality_reduction.ipynb`

Applies dimensionality reduction to the integrated OPS + Perturb-seq feature matrix.

**Methods:** PCA, PHATE

**Output:** Embedding coordinates stored in AnnData `.obsm` for downstream visualization

---

## `03_predict_viability_from_high_content.ipynb`

Trains machine learning models to predict cell viability from OPS or Perturb-seq profiles.

**Approach:**
1. Use OPS / PS feature vectors as predictors; viability LFC as target
2. Train linear models and RandomForest regressors with cross-validation
3. Evaluate with R² and Pearson correlation

**Output:** Model performance

---

## `04_genetic_interaction_quantification.ipynb`

Quantifies genetic interaction strength across OPS, Perturb-seq, and viability modalities.

**Output:**
- `figures/GI_quantification_combo/<COMBO>.pdf`
- GI quantification tables
- Comparison with literature-curated GI labels

Null model: 100 random triplets of **intergenic controls**, permuted into pseudo A/B/AB combos.

---

## `04_genetic_interaction_quantification_no_viability_interaction_null.ipynb` / `04_genetic_interaction_quantification_olfactory_null.ipynb`

Same raw GI metrics as `04`, differing only in the null distribution the z-scores are computed
against — the 83 real gene-pair combos with no reported viability interaction, and the olfactory
receptor pseudogene controls, respectively.

---

## `04B_genetic_interaction_norman_model.ipynb`

Additive model from [Norman et al. 2019](https://github.com/thomasmaxwellnorman/Perturbseq_GI),
applied in **PC space**: fits `v_AB ≈ c1·v_A + c2·v_B` by OLS across 50 PCs with no intercept (PCs
are centered on intergenic controls); the GI is the residual. Run over OPS, Perturb-seq, and
combined embeddings.

---

## `04B_SL_stripplot.py`

**marimo** notebook (not Jupyter — run with `marimo edit`). Interactive stripplots of GI metrics by
synthetic-lethal category. **Output:** `figures/GI_quantification/`

---

## `04C_construct_target_reproducibility.ipynb`

Reproducibility of GI metrics across the multiple constructs targeting the same gene pair —
whether a called interaction holds up across guide variants.

---

## `04D_inter_construct_cosine_similarity.ipynb`

Pairwise cosine similarity between per-construct PCA profile vectors (OPS, PS, combined), compared
across construct categories with Kruskal-Wallis + Holm-corrected pairwise Mann-Whitney U.

**Gotcha:** the `Gene Target Type` labels in this dataset are swapped — `'Combinatorial Target'`
rows are single-gene constructs and `'Single Gene Target'` rows are the combinations. Disambiguate
via `df_design['GI_version']` (`A` / `B` / `AB`), never the label.

---

## `04E_compare_GI_null_models.ipynb`

Compares z-scored GI metrics between the intergenic-control null (`04`) and the
no-viability-interaction null, to show which hit calls are null-model dependent.

---

## `04B_genetic_interaction_quantification_per_construct.ipynb`

Repeats the GI quantification from `04_genetic_interaction_quantification.ipynb` at construct (guide RNA) granularity rather than gene-level, to assess consistency across guide variants.

**Construct mapping:** 8 combination constructs (v1–v8) map to 4 single-gene construct versions per gene (v1–v4) via a fixed pairing table.

**Inputs:** `datasets/combined_dimensionality_reduction_by_construct.h5ad` — AnnData aggregated at construct level with OPS, PS, and combined PCA embeddings

**Operations:**
1. Load top 50 PCs per dataset at construct resolution
2. Compute GI metrics (distances, cosine similarities) per construct pair
3. Aggregate across constructs targeting the same gene combination
4. Assess within-combination consistency as a data quality metric

**Output:** Per-construct GI quantification tables; consistency plots across guide variants

---

## `05_genetic_interaction_cosine_similarity_clustermap.ipynb`

Generates cosine similarity heatmaps and clustermaps of phenotypic profiles across gene combinations.

**Operations:**
1. Compute pairwise cosine similarity between perturbation profile vectors
2. Hierarchical clustering with dendrograms
3. Separate maps for OPS, Perturb-seq, and combined modalities

**Outputs:**
- `figures/cosine_heatmap/<COMBO>_OPS_cosine_heatmap.pdf`
- `figures/cosine_heatmap/<COMBO>_PS_cosine_heatmap.pdf`
- `figures/cosine_heatmap/<COMBO>_combined_cosine_heatmap.pdf`

---

## `06_PHATE_plots.ipynb`

PHATE visualizations of integrated OPS + Perturb-seq single-cell data per combination.

**Output:** `figures/PHATE_combo/<COMBO>_PHATE.pdf`
