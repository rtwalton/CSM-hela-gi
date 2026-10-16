# CSM-hela-gi

Multi-modal genetic interaction screen in HeLa cells. Each double knockout (DKO) is profiled
against its two single knockouts and pooled intergenic controls across three modalities: **OPS**
(optical pooled screening morphology), **Perturb-seq** (single-cell transcriptomics), and
**viability** (NGS fitness).

Research code — numbered notebooks and scripts, run interactively. No build or test suite.

## Purpose of this repository

This repo exists primarily to **document the analysis**: it records the notebooks, scripts, and
parameters used to go from processed data to the results and figures in the paper. It is not a
self-contained, one-command reproduction package.

The `datasets/` folder includes only small files (library design files, viability count tables,
GI quantification tables, and similar). The large data needed to run the full analysis — raw and
processed Perturb-seq data, OPS image features and pipeline outputs, and the merged/combined
`.h5ad` objects — are too big for GitHub and must be downloaded from their respective data
repositories (see the paper for links). Place downloaded files in `datasets/` following the paths
the notebooks expect before running those steps.

```
analysis/    numbered pipeline (see analysis/README.md and each subfolder's README)
datasets/    design files and small derived tables only; large Perturb-seq and OPS data must be
             obtained from their respective repositories (see the paper for links)
figures/     regenerated outputs
```

## Setup

Default environment is `sc_env4` (Python 3.12.9):

```
pip install -r requirements.txt
```

Some steps need a different env — `02_PS/01_Perturbseq_DGE_edger_parallel.py` needs rpy2 + R/edgeR
(`sc_env_edger`), Mixscale analyses need pertpy (`pertpy_env`). Check the top of a file before
running it.

Run a notebook non-interactively with:

```
/mnt/disks/ops1/sc_env4/bin/jupyter nbconvert --to notebook --execute --inplace <notebook>.ipynb
```

See `CLAUDE.md` for pipeline conventions and the gotchas worth knowing before editing.
