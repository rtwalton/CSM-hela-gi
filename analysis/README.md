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