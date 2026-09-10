# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Analysis pipeline (not a software package/library) for a multi-modal genetic interaction (GI) screen in HeLa cells. Each combination perturbation (double knockout, DKO) is profiled against its two single knockouts and intergenic controls across three modalities:

- **OPS** — Optical Pooled Screening morphological profiling (image features)
- **Perturb-seq (PS)** — single-cell transcriptomics
- **Viability** — NGS-based proliferation/fitness assay

The codebase is almost entirely Jupyter notebooks plus a handful of parallelized `.py` scripts, organized as a numbered pipeline under `analysis/`. There is no build, lint, or test suite — this is research code, run interactively and iterated on notebook-by-notebook.

`git worktree` is used for parallel branches of this analysis: `/mnt/disks/ops1/CSM-hela-gi-dual-guide` is a worktree of this repo on branch `PS-dual-guide-only` (dual-guide-only re-run of the PS pipeline). Do not confuse this repo with the sibling `/mnt/disks/ops1/hela-gi` directory — that is a separate, earlier git repository, not a subdirectory or worktree of this one.

## Environments

No single env runs the whole pipeline — most notebooks/scripts require a specific one. Check the top of the file (kernelspec metadata, or `os.environ['R_HOME']` for R-dependent scripts) before running.

| Env path | Use for | Notes |
|---|---|---|
| `/mnt/disks/ops1/sc_env4/bin/python3` | **Default.** Most notebooks: scanpy, anndata, phate, scperturb, sklearn, seaborn | Python 3.12.9. Use this unless a script says otherwise. |
| `/mnt/disks/ops1/sc_env_edger/bin/python3` | `02_PS/01_Perturbseq_DGE_edger_parallel.py` (rpy2 + R/edgeR) | Sets `R_HOME` to this env's R. rpy2 is imported inside worker processes (post-fork), not at module level, to avoid R fork-safety deadlocks — preserve that pattern if editing. |
| `/mnt/disks/ops1/pertpy_env/bin/python3` | Mixscale / pertpy per-cell perturbation scoring analyses | Not installed in `sc_env4`. |

Run notebooks non-interactively with the matching env's `jupyter`/`nbconvert`, e.g.:
```
/mnt/disks/ops1/sc_env4/bin/jupyter nbconvert --to notebook --execute --inplace <notebook>.ipynb
```

## Pipeline structure (`analysis/`)

Numeric prefixes encode pipeline order and are meaningful; suffix letters (A/B/C/E) denote variant or follow-up analyses of the same numbered step (e.g. `04_genetic_interaction_quantification.ipynb` vs. `04B_..._per_construct.ipynb` vs `04_..._olfactory_null.ipynb`, alternate null models for GI significance). See `analysis/README.md` and each subdirectory's own `README.md` for full input/output documentation per notebook — read those before adding new notebooks/scripts, and update them when adding a step.

```
analysis/
├── 00_OPS_preprocessing/    OPS image feature loading, per-perturbation splitting, energy distance
├── 00_PS_preprocessing/     Perturb-seq QC, demux, normalization, per-perturbation splitting
├── 00_viability/            Viability NGS LFC fitness scoring (was analysis/01_viability; see below)
├── 01_OPS/                  OPS morphological analysis: volcano/scatter/ECDF plots, PHATE, dotplots, montages
├── 02_PS/                   Perturb-seq DGE (edgeR via rpy2), DEG comparison/GSEA, single-cell visualization
├── 03_integrated_OPS_PS/    Cross-modality integration, dimensionality reduction, GI quantification, cosine similarity, PHATE
├── utils.py                 Shared helpers: run_phate, OPS_dotplot, volcano_plot, bootstrap AUROC comparison, fix_combination
└── assemble_summary_figures.py   Composites per-combination figures from all stages into one summary PDF
```

Note: `git status` currently shows `analysis/01_viability/` as deleted (renamed to `analysis/00_viability/` on disk, not yet staged/committed) — treat `00_viability` as current.

### Key architectural pattern: gene-pair combination naming

Combination targets are named `"GENE_A_GENE_B"`. Order is not canonical — the design file (`datasets/HeLa_combo_library_design.20240624-115737.csv`, filtered to `GI_version == 'AB'`) defines the valid ordering, and the two single genes in a pair may map to either arm depending on construct version. Always resolve combination names through `utils.fix_combination()` (which checks/flips against `all_combinations` from the design file) rather than parsing/reordering the string yourself.

### Key architectural pattern: single vs. pseudobulk vs. per-construct granularity

Data flows through three granularities that most `03_integrated_OPS_PS` notebooks juggle simultaneously:
- **single-cell** — per-cell features/expression, split into `per_perturbation/<TARGET>/...` files by the `00_*_preprocessing` steps
- **construct** — pseudobulk per guide-RNA construct (there are multiple construct versions per gene; 8 combination constructs map to 4 single-gene construct versions per gene via a fixed pairing table used in `04B_genetic_interaction_quantification_per_construct.ipynb`)
- **gene** — averaged across constructs targeting the same gene

`datasets/combined_dimensionality_reduction.h5ad` (gene-level) and `datasets/combined_dimensionality_reduction_by_construct.h5ad` (construct-level) are the merged, multi-modality outputs most downstream GI-quantification notebooks load directly rather than re-deriving.

### Key architectural pattern: everything compares to intergenic controls

Every modality's phenotype score (energy distance, DGE log-fold-change, GI metrics) is computed relative to pooled intergenic control cells, not to an untreated baseline. When adding new analyses, follow the existing pattern of pooling all intergenic controls into a single `CONTROL` group before comparison (see `00_PS_preprocessing/06_Perturbseq_energy_distance.ipynb` and `02_PS/01_Perturbseq_DGE_edger_parallel.py`).

## Data layout (`datasets/`, `figures/`)

- `datasets/` holds both small tracked CSVs (design files, GI quantification tables) and large untracked derived artifacts (`.h5ad` AnnData objects, per-perturbation splits, `brieflow_output/` — the raw OPS pipeline output). There is no `.gitignore`; large outputs simply aren't `git add`ed. Check `git status` before assuming a file is tracked/reproducible from the repo alone.
- `figures/` is organized by figure type (`DGE_volcano/`, `OPS_dotplot/`, `PHATE_combo/`, `cosine_heatmap/`, `GI_quantification_*/`, `summary_figures/`, `montages/`), populated by the corresponding numbered notebooks and consumed by `assemble_summary_figures.py` for the final per-combination summary PDFs.
- `manuel/` contains a collaborator's standalone exploratory notebook/outputs (GSK3A/GSK3B DEG comparison) — not part of the numbered pipeline.
