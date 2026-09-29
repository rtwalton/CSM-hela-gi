# CSM-hela-gi

Multi-modal genetic interaction screen in HeLa cells. Each double knockout (DKO) is profiled
against its two single knockouts and pooled intergenic controls across three modalities: **OPS**
(optical pooled screening morphology), **Perturb-seq** (single-cell transcriptomics), and
**viability** (NGS fitness).

Research code — numbered notebooks and scripts, run interactively. No build or test suite.

```
analysis/    numbered pipeline (see analysis/README.md and each subfolder's README)
datasets/    design files and small derived tables; for large files relating to Perturb-seq and OPS, see the paper for links to the appropriate repositories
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
