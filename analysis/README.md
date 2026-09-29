# CSM HeLa Genetic Interaction Screen — Analysis Pipeline

Multi-modal genetic interaction screen in HeLa cells combining Optical Pooled Screening (OPS) morphological profiling and Perturb-seq transcriptomics. Each combination perturbation (DKO) is profiled against single knockouts and intergenic controls.

## Directory Structure

```
analysis/
├── 00_OPS_preprocessing/       OPS image feature preprocessing
├── 00_PS_preprocessing/        Perturb-seq preprocessing
├── 00_viability/               Viability assay NGS analysis
├── 01_OPS/                     OPS morphological analysis & visualization
├── 02_PS/                      Perturb-seq DGE and visualization
├── 03_integrated_OPS_PS/       Cross-modality integration and GI quantification
├── 04_GSK3AB_HeLa_vs_NPC/      GSK3A/B DKO compared across HeLa and NPC contexts
├── utils.py                    Shared utility functions
├── ps_config.py                Shared Perturb-seq paths + dual-guide cell filter
├── ps_guide_dose.py            Guide-dose / guide-call analysis helpers
├── run_dual_guide_pipeline.sh  Dual-guide-only re-run of the PS downstream pipeline
├── guard_dual_guide.sh         Snapshot/verify guard for the dual-guide re-run
└── assemble_summary_figures.py Per-combination summary PDF assembly
```

## Root-Level Files

### `assemble_summary_figures.py`

Assembles one-page summary PDFs per gene combination by compositing figures from all analysis stages into a grid layout.

**Inputs:** Pre-generated PDFs from:
- `figures/OPS_dotplot/` — morphological profiles
- `figures/DGE_volcano/` — differential expression volcano plots
- `figures/PHATE_combo/` — PHATE single-cell embeddings
- `figures/cosine_heatmap/` — cosine similarity heatmaps
- `figures/GI_quantification_combo/` — GI scoring figures

**Output:** `figures/summary_figures/<GENE1_GENE2>_summary.pdf`

**Dependencies:** fitz (PyMuPDF), argparse, pathlib, math

---

### `ps_config.py`

Shared Perturb-seq paths and the dual-guide cell filter (`load_cells()`) used across `02_PS`.
Stdlib-only at import so it loads in both `sc_env4` and `sc_env_edger`; anndata is imported lazily.

---

### `ps_guide_dose.py`

Helpers for the guide-dose / guide-call thread (`02_PS` 05–07): arm→gene map, UMI parsing,
knockdown readouts, and the matched/permutation/bootstrap estimators.

**Gotchas its docstring records:** `obs['num_umis']` is a pipe-joined *string*; arm→gene
**alternates by construct version** and must be joined from the design file, never inferred from
the `GENE1_GENE2` name order.

---

### `run_dual_guide_pipeline.sh` / `guard_dual_guide.sh`

Re-runs the PS downstream pipeline on dual-guide cells only, inside the `PS-dual-guide-only`
worktree (full run ~4–6 h; `--smoke`, `--from N`, `--force` supported). `guard_dual_guide.sh
snapshot` / `verify` proves the re-run never wrote to the master checkout's outputs.

---