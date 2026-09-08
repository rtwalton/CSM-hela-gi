"""
Recompute edgeR pseudobulk DGE for the 13 gold-standard synthetic-lethal DKO
controls, restricted to cells where BOTH guides were called (single_guide ==
'False'). Mirrors 01_Perturbseq_DGE_edger_parallel.py exactly (same
pseudobulk_aggregate/run_edger_qlf/min_cells/normalization), differing only
in the cell subset going into pseudobulk_aggregate.

Must be run with the sc_env_edger interpreter (rpy2/edgeR):
    /mnt/disks/ops1/sc_env_edger/bin/python3 01B_Perturbseq_DGE_edger_both_guide_only.py

Outputs (consumed by 04_DGE_guide_call_comparison.ipynb under sc_env4):
    per_perturbation/DGE_both_guide_only/<TARGET>.csv
"""
import os
os.environ['R_HOME'] = '/mnt/disks/ops1/sc_env_edger/lib/R'

import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad
import scipy.sparse
from glob import glob
from tqdm import tqdm

from importlib import import_module
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
base = import_module('01_Perturbseq_DGE_edger_parallel'.replace('.py', ''))

PS_data_dir = base.PS_data_dir
out_dir = os.path.join(PS_data_dir, 'per_perturbation', 'DGE_both_guide_only')
os.makedirs(out_dir, exist_ok=True)

GOLD_STANDARD_DKOS = sorted([
    'CNOT8_CNOT7',
    'PITPNA_PITPNB',
    'TIAL1_TIA1',
    'SAR1A_SAR1B',
    'PTP4A1_PTP4A2',
    'GSK3B_GSK3A',
    'CSNK2A1_CSNK2A2',
    'CSNK1D_CSNK1E',
    'MAPK3_MAPK1',
    'ARFGEF1_ARFGEF2',
    'HDAC1_HDAC2',
    'ASF1A_ASF1B',
    'SLC25A28_SLC25A37',
])

# --------------------------------------------------------------------------
# Load control cells (module-level load in the base script already did this,
# reuse adata_ctrl so we don't reload from disk)
# --------------------------------------------------------------------------
adata_ctrl = base.adata_ctrl


def run_DGE_both_guide_only(target, overwrite=False, min_cells=10):
    out_path = os.path.join(out_dir, f'{target}.csv')
    if not overwrite and os.path.exists(out_path):
        return None

    adata_target = sc.read_h5ad(
        os.path.join(PS_data_dir, f'per_perturbation/cells/target.{target}.h5ad'))

    # restrict to cells with BOTH guides called
    both_mask = adata_target.obs['single_guide'].astype(str) == 'False'
    adata_target = adata_target[both_mask].copy()

    adata = ad.concat([adata_target, adata_ctrl])

    X = adata.layers['counts']
    if scipy.sparse.issparse(X):
        X = X.toarray()
    adata = adata[:, ~np.isnan(X).any(axis=0)]

    counts_matrix, meta_df = base.pseudobulk_aggregate(
        adata, sample_col='construct_id', layer='counts', min_cells=min_cells)

    if counts_matrix is None:
        print(f'  {target}: no pseudobulk samples after min_cells filter')
        return None

    n_treat = (meta_df['target'] == target).sum()
    if n_treat < 2:
        print(f'  {target}: only {n_treat} guide RNA pseudobulk(s), skipping')
        return None

    try:
        results_df = base.run_edger_qlf(counts_matrix, meta_df, target, adata.var_names)
    except Exception as e:
        print(f'  {target}: edgeR error — {e}')
        return None

    results_df.to_csv(out_path)
    return None


if __name__ == '__main__':
    from rpy2.robjects.packages import importr
    importr('edgeR')

    print(f'Running both-guide-only DGE for {len(GOLD_STANDARD_DKOS)} gold-standard DKOs')
    # sequential, single R session — no multiprocessing: rpy2's embedded R
    # interpreter deadlocked when initialized concurrently across forked
    # Pool workers (each worker's first importr('edgeR') call after fork
    # hung indefinitely with zero CPU activity). 13 targets is fast enough
    # to run one at a time.
    for target in tqdm(GOLD_STANDARD_DKOS, desc='gold-standard DKOs'):
        run_DGE_both_guide_only(target)
