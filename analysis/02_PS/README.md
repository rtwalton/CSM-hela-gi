# 02_PS — Perturb-seq Transcriptomic Analysis

Differential gene expression testing, visualization, and pathway enrichment analysis for single
and combination CRISPR perturbations, plus the dual-guide vs. single-guide guide-call
investigation.

**Numbering:** integer steps run in order; a letter suffix (`01a`, `03a`, `07a`–`07c`) marks a
variant of, or a helper script belonging to, the preceding integer step. Numbers are contiguous.
Three files that previously occupied numbers in this range were removed from this branch and the
remainder renumbered around them — `06_guide_umi_matched_comparison.ipynb`,
`08_guide_expression_dose_response.ipynb`, and `09_recombinant_paired_kd_test.py`. All three are
recoverable from git history (`git log --diff-filter=D -- analysis/02_PS`); the guide-UMI results
from the first two are summarized under `07_library_wide_...` below.

| # | File | Kind |
|---|---|---|
| 01 | `01_Perturbseq_DGE_edger_parallel.py` | edgeR pseudobulk DGE, all targets |
| 01a | `01a_Perturbseq_DGE_edger_both_guide_only.py` | wrapper: gold-standard DKOs only |
| 01b | `01b_Perturbseq_DGE_scanpy.py` | scanpy per-cell Wilcoxon DGE, same cells/controls as 01 (method comparison) |
| 02 | `02_Perturbseq_DGE_comparison.ipynb` | cross-perturbation DEG-set comparison (GI signatures) |
| 03 | `03_perturbseq_single_cell_visualization_and_GSEA.ipynb` | single-cell embeddings + GSEA |
| 03a | `03a_perturbseq_single_cell_visualization_and_GSEA_GI.ipynb` | GI-focused extension of 03 |
| 03C | `03C_perturbseq_distance_from_control.py` | marimo: interactive per-combination distance from control |
| 04 | `04_DGE_guide_call_comparison.ipynb` | dual- vs. single-guide DEG counts, 13 gold-standard DKOs |
| 05 | `05_guide_umi_cell_table.py` | per-cell arm-resolved guide-dose table (gold-standard DKOs) |
| 06 | `06_essential_gene_DGE_guide_call_comparison.ipynb` | same comparison, essential single-gene KOs |
| 07 | `07_library_wide_on_target_knockdown_guide_call_comparison.ipynb` | library-wide on-target knockdown + guide dose |
| 07a | `07a_build_library_wide_arm_knockdown_table.py` | builds the arm-knockdown table for 07 |
| 07b | `07b_build_library_wide_guide_dose_table.py` | builds the library-wide guide-dose table for 07 |
| 07c | `07c_compute_matched_umi_stats.py` | precomputes matched-UMI statistics for 07 |

The dual- vs. single-guide thread runs 04 → 05 → 06 → 07: gold-standard DKOs, then the guide-dose
table, then essential single-gene KOs, then the whole library.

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

## `01a_Perturbseq_DGE_edger_both_guide_only.py`

Convenience entry point that runs `01_Perturbseq_DGE_edger_parallel.py` with `--targets` set to the
13 gold-standard synthetic-lethal DKO controls; extra arguments pass through (e.g. `--sequential`,
`--overwrite`).

Superseded on the `PS-dual-guide-only` branch by `01_Perturbseq_DGE_edger_parallel.py` itself,
which applies the dual-guide filter to every target **and** to the pooled intergenic controls
(this script's original version filtered the DKO cells only).

---

## `01b_Perturbseq_DGE_scanpy.py`

scanpy `rank_genes_groups` (per-cell Wilcoxon) DGE, deliberately matched to step 01's cells and
controls so the two methods can be compared directly. Written to remove the edgeR-vs-scanpy confound
from the HeLa-vs-NPC GSK3A/B comparison in `analysis/04_GSK3AB_HeLa_vs_NPC/` (NPC data is
scanpy-derived); that directory is this script's only consumer.

Runs on `sc_env4` — no rpy2/R needed, unlike step 01.

**Matched to 01:** dual-guide cells only (via `ps_config.load_cells()`), the 100
`INTERGENIC_CONTROL-*` targets pooled as one `CONTROL` group (no NONTARGETING), the `counts` layer,
and `min_cells=10` per construct on the target.

**Differs from 01 unavoidably:** tests per *cell* (496 vs 14,381 for the GSK3 DKO) rather than per
*construct* pseudobulk (8 vs 100) — this is what makes it comparable to the NPC data; and applies no
`filterByExpr`, so it tests ~2.1x more genes (23,532 vs 10,996).

**Gotcha this script documents:** `.X` in these h5ad files is scaled/regressed data with NaNs
(8,295 genes), negatives and infs — unusable for DGE. Both 01 and 01b read the `counts` layer.

**Outputs:** `{PS_OUT_ROOT}/per_perturbation/DGE_scanpy/<TARGET>.csv`, plus
`<TARGET>.downsampled.csv` when `--downsample-controls N` is given (controls outnumber a target
~29:1; downsampling confirms calls are not an imbalance artifact), and `_run_summary.csv`.

Defaults to the GSK3 DKO and both singles: `--targets GSK3B_GSK3A GSK3A GSK3B`. Note the DKO's repo
name is `GSK3B_GSK3A`; the NPC data calls the same perturbation `GSK3A_B`.

---

## `02_Perturbseq_DGE_comparison.ipynb`

Compares DEG sets across perturbations to identify transcriptomic signatures unique to double
knockouts (genetic interaction signatures).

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

## `03a_perturbseq_single_cell_visualization_and_GSEA_GI.ipynb`

Genetic interaction-focused extension of `03_perturbseq_single_cell_visualization_and_GSEA.ipynb`.
Large notebook (~101k lines). Run by `analysis/run_dual_guide_pipeline.sh` stage 3.

**Specializations vs. 03:**
- Loads DKO + single KO + control cells simultaneously
- Compares transcriptomes between DKO and single KO conditions
- GSEA on genes uniquely dysregulated in DKO
- Visualizes condition-specific pathway activations on joint embeddings

**Dependencies:** pandas, numpy, scanpy, anndata, phate, matplotlib, decoupler or gseapy

---

## `03C_perturbseq_distance_from_control.py`

**marimo** notebook (not Jupyter — run with `marimo edit`). Perturb-seq counterpart to
`analysis/01_OPS/07C_OPS_distance_from_control.py`: dropdown selects the GI combination, a second
widget sets how many control constructs to sample as the comparison baseline.

---

## `04_DGE_guide_call_comparison.ipynb`

For the 13 gold-standard synthetic-lethal DKO controls, compares the number of DEGs (edgeR
pseudobulk QLF vs. INTERGENIC control) detected when pseudobulking:

- **both-guide cells only** — `single_guide == 'False'` (both sgRNA_1 and sgRNA_2 feature-called)
- **both + single-guide cells** — all cells assigned to the DKO's per-perturbation file, i.e. the
  standard `01_Perturbseq_DGE_edger_parallel.py` output (single-guide calls come from cells where
  only one of the two guides in the dual-guide vector was detected, but the cell was still
  assigned to this construct)

Opens the dual- vs. single-guide thread continued by 05–07.

---

## `05_guide_umi_cell_table.py`

Builds the per-cell arm-resolved guide-dose table used to test why dual-guide calls
(`single_guide=='False'`) outperform single-guide calls (`num_features==1`) in
`04_DGE_guide_call_comparison.ipynb`. Reads `../ps_guide_dose.py` (arm map, UMI parsing, knockdown
readouts).

**Inputs:** per-target h5ads for the 13 gold-standard DKOs (`ps_guide_dose.GOLD_STANDARD_DKOS`);
`HeLa_combo_library_design.20240624-115737.csv`; pooled `INTERGENIC_CONTROL-*` h5ads for the
per-gene control baseline.

**Operations:**
1. Validate the (construct_id, arm) -> gene map against `feature_reference.csv` by iBAR sequence (gate: all 12,000 arms must resolve)
2. Compute a GEM-matched control baseline in depth-normalized log2CPTT for every targeted gene
3. Build one row per cell: guide UMI per arm (`umi_max`/`umi_min`/`umi_total`), knockdown of each arm's own target gene on both log2CPTT and z-scored `X`, and the detected/undetected arm split for single-guide cells

**Outputs:** `/mnt/disks/ps1/guide_dose/tables/guide_dose_cell_table.parquet` (out-of-repo; ps1 has
room, ops1/hela-gi/PerturbSeq is guard-protected while `run_dual_guide_pipeline.sh` is active)

**Run:** `/mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/05_guide_umi_cell_table.py`

**Dependencies:** pandas, numpy, anndata, scanpy (via `ps_guide_dose`)

---

## `06_essential_gene_DGE_guide_call_comparison.ipynb`

Companion to `04_DGE_guide_call_comparison.ipynb`, asking the same dual- vs. single-guide question
for **individually essential single-gene knockout constructs** rather than double knockouts: does
restricting to dual-guide cells change the number of DEGs detected, for genes independently known
to be essential?

**Essential-gene selection:** DepMap `CRISPRGeneEffect.csv` mean Chronos score across all ~1,100
cell lines `< -0.5` (same cutoff and loading convention as
`analysis/00_viability/03_DKO_predicted_performance.ipynb`), intersected with the library's 360
single-gene targets. All genes passing the cutoff with DGE results in both cell-inclusion
strategies are used (no manual curation), maximizing power for the DEG-count comparison.

---

## `07_library_wide_on_target_knockdown_guide_call_comparison.ipynb`

Library-wide companion to `04_DGE_guide_call_comparison.ipynb` (13 gold-standard DKOs) and
`06_essential_gene_DGE_guide_call_comparison.ipynb` (222 essential single-gene KOs), covering
**every target with DGE results and per-cell data available** — single-gene knockouts and
double-knockout (combination) constructs, with no essentiality or single-vs-combo restriction.
Asks:

1. Does restricting to dual-guide cells (`single_guide == 'False'`) change the number of DEGs detected relative to including single-guide-call cells?
2. For single-guide cells, does on-target knockdown of a construct's gene(s) depend on whether that gene's *own* arm was actually observed?
3. Does guide (CRISPR) UMI dose predict knockdown strength, and is the dose-response shape linear or saturating?

Every construct in this library is a dual-guide vector: two arms, each carrying one spacer.
Single-gene constructs carry one gene-targeting spacer and one inert intergenic-control spacer
(`targeting_spacer` / `control_spacer` + `target_spacer_pos` in the design file). Combination
constructs carry two gene-targeting spacers (`spacer_1_target` / `spacer_2_target`), and **which
arm carries which gene is randomized per construct version — never inferable from the
`GENE1_GENE2` name order**. A single-guide cell therefore always has exactly one unobserved arm,
and what that arm targeted determines whether the cell is a real perturbation of that gene.

Both DGE result sets come from the same edgeR pseudobulk pipeline (pseudobulk = sum of
`layers['counts']` by `construct_id`, `min_cells=10`, target vs. pooled INTERGENIC controls,
filterByExpr → TMM → estimateDisp(robust) → glmQLFit(robust) → glmQLFTest):

- **both + single-guide** — `01_Perturbseq_DGE_edger_parallel.py`'s original master run (all cells assigned to each construct, regardless of guide-call status)
- **both-guide only** — the same script re-run on the `PS-dual-guide-only` branch with the dual-guide filter applied uniformly to targets and pooled controls (`analysis/run_dual_guide_pipeline.sh` stage 2)

**Consumes:** `07a` (arm-knockdown table), `07b` (library-wide guide-dose table), `07c`
(precomputed matched-UMI statistics).

### Guide-UMI results inherited from the removed notebooks

`06_guide_umi_matched_comparison.ipynb` (Test 1 — is the dual>single gap explained by guide UMI
depth?) and `08_guide_expression_dose_response.ipynb` (Test 2 — guide expression vs. perturbation
effect) built these analyses for the 13 gold-standard DKOs. Both were removed from this branch
(recoverable from git history); notebook 07 generalizes them library-wide. They ran against
`guide_dose_cell_table.parquet` via `ps_guide_dose.stratum_weighted_difference`,
`permutation_test`, `cluster_bootstrap`, and `within_cell_arm_pairs`, writing
`/mnt/disks/ps1/guide_dose/tables/test1_*.csv`, `test2_*.csv` and
`/mnt/disks/ps1/guide_dose/figures/*.pdf`: `test1_matched_summary.csv` (matched vs. unmatched
estimator, with permutation p and bootstrap CI), `test1_contamination_fraction.csv` (per-DKO
mixture fraction), `test2_paired_arm_results.csv` (within-cell guide-dose slope, confound-free),
`test2_shape_model_comparison.csv` (linear vs. threshold AIC).

**Headline result:** matching on guide UMI does **not** close the dual>single gap (matched estimate
−0.070 vs. unmatched −0.062, permutation p=0.0005). A small but real per-arm causal effect of guide
UMI on efficacy does exist (within-cell paired slope significant, p<0.001) but is **only visible on
the depth-normalized log2CPTT readout, not on z-scored `X`** (p=0.41) — report both when reusing
this result.

---

## `07a_build_library_wide_arm_knockdown_table.py`

Builds the per-cell, per-target-gene arm-resolved knockdown table for the full library (single-gene
**and** combination constructs) consumed by `07_library_wide_...ipynb`.

For each library target: loads all cells (both + single-guide), resolves `feature_call` to the set
of observed arms, and — for **each** gene the construct targets (one for single-gene constructs,
two for combos) — labels whether that gene's own arm was observed, then computes that gene's
own-transcript knockdown on both readouts (depth-normalized log2CPTT and the pipeline's z-scored
`X`) relative to a GEM-matched control baseline. A dual-guide cell contributes one row per targeted
gene (both always observed); a single-guide cell contributes one row per targeted gene, each
independently labeled by whether that gene's specific arm was the one detected.

**Outputs:** `figures/DGE_guide_call_comparison_library_wide/own_arm_observed_knockdown_percell.csv.gz`

**Run:** `/mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07a_build_library_wide_arm_knockdown_table.py`

---

## `07b_build_library_wide_guide_dose_table.py`

Library-wide, construct-resolved guide-dose cell table for `07_library_wide_...ipynb`'s
matched-UMI-count section. Library-wide analog of `05_guide_umi_cell_table.py` (which covers only
the 13 gold-standard DKOs via `ps_guide_dose.build_cell_table`): same per-arm schema (guide UMIs,
log2CPTT + z-scored `X` knockdown of each arm's own target gene, control-centered deltas,
detected/undetected-arm columns for single-guide cells), but over every single-gene **and**
combination target in the design file, and keeping `construct_id` so the
`(target, construct_id, umi_bin)` stratification used by
`ps_guide_dose.stratum_weighted_difference` is available library-wide.

**Outputs:** `{ps_guide_dose.TABLE_DIR}/guide_dose_cell_table_library_wide.parquet`

**Run:** `/mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07b_build_library_wide_guide_dose_table.py`

---

## `07c_compute_matched_umi_stats.py`

Precomputes the expensive matched-UMI-count statistics for the library-wide guide-dose section of
`07_library_wide_...ipynb`. The permutation test, cluster bootstrap, and clustered-SE OLS
regression over `guide_dose_cell_table_library_wide.parquet` (420k cells, 3,687 construct
clusters) take a few minutes combined — too slow to re-run every time the notebook is opened. This
script runs them all once and writes every result the notebook needs to
`figures/DGE_guide_call_comparison_library_wide/guide_umi_matched_*`, so the notebook just reads
the files back.

**Run:** `/mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07c_compute_matched_umi_stats.py`
Re-run only if `guide_dose_cell_table_library_wide.parquet` changes (i.e. after re-running
`07b_build_library_wide_guide_dose_table.py`).
