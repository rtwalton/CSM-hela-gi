"""Shared Perturb-seq paths and the dual-guide cell filter for the PS-dual-guide-only branch.

Stdlib-only at import so it loads in both sc_env4 and sc_env_edger; anndata is imported lazily.
"""
import fnmatch
import os
import subprocess
from glob import glob

PS_CELLS_DIR = '/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells'
PS_OUT_ROOT = '/mnt/disks/ops1/hela-gi/PerturbSeq_dual_guide'
DGE_DIR = f'{PS_OUT_ROOT}/per_perturbation/DGE'
CONSTRUCT_AVG_DIR = f'{PS_OUT_ROOT}/per_perturbation/construct_averaged'
MASTER_DGE_DIR = '/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/DGE'

DUAL_GUIDE_ONLY = True

# Optional allowlist (one target per line) used by the pipeline runner's --smoke mode.
TARGETS_FILE_ENV = 'PS_TARGETS_FILE'


def gitdir():
    here = os.path.dirname(os.path.abspath(__file__))
    return subprocess.run(
        ['git', '-C', here, 'rev-parse', '--show-toplevel'],
        capture_output=True, text=True, check=True,
    ).stdout.strip()


def cells_path(target):
    return f'{PS_CELLS_DIR}/target.{target}.h5ad'


def _target_from_path(path):
    return os.path.basename(path)[len('target.'):-len('.h5ad')]


def list_targets(kind='all'):
    targets = sorted(_target_from_path(p) for p in glob(f'{PS_CELLS_DIR}/target.*.h5ad'))

    subset_file = os.environ.get(TARGETS_FILE_ENV)
    if subset_file:
        with open(subset_file) as fh:
            allowed = {line.strip() for line in fh if line.strip()}
        targets = [t for t in targets if t in allowed]

    intergenic = [t for t in targets if t.startswith('INTERGENIC_CONTROL-')]
    nontargeting = [t for t in targets if t.startswith('NONTARGETING_CONTROL-')]
    olfactory = [t for t in targets if fnmatch.fnmatch(t, 'OR*-v1')]
    controls = set(intergenic + nontargeting + olfactory)

    kinds = {
        'all': targets,
        'intergenic': intergenic,
        'nontargeting': nontargeting,
        'or': olfactory,
        'controls': sorted(controls),
        'perturbations': [t for t in targets if t not in controls],
    }
    return kinds[kind]


def dual_guide_mask(adata):
    # single_guide is a categorical of the strings 'False'/'True', not a bool column
    return (adata.obs['single_guide'].astype(str) == 'False').to_numpy()


def load_cells(target, dual_guide_only=DUAL_GUIDE_ONLY):
    import anndata as ad

    adata = ad.read_h5ad(cells_path(target))
    if dual_guide_only:
        adata = adata[dual_guide_mask(adata)].copy()
    return adata
