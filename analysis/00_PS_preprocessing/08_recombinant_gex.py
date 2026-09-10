"""Stage 4d/4e: recover GEX for recombined cells and run the within-spacer paired KD test.

Streams filtered_feature_bc_matrix.h5 one sample at a time from GCS (deleting the download
after use, so peak disk stays small), applies the ORIGINAL preprocessing transforms
(filter_on_GEX_quality -> normalize_GEX_to_internal_control -> zscore_GEX_on_internal_control,
from 00_PS_preprocessing/03_perturbseq_preprocessing.ipynb) so recombinants are on the same
scale as the shipped per-target h5ads.

Critical: the control mean/std used for z-scoring must come from DESIGNED intergenic-control
cells only, excluding recombinant ctrl+ctrl cells -- otherwise the recombinant population you're
trying to characterize also perturbs its own reference, silently offsetting every z-score.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/00_PS_preprocessing/08_recombinant_gex.py
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402

REC_TABLE_DIR = '/mnt/disks/ps1/recombination/tables'
REC_H5AD_DIR = '/mnt/disks/ps1/recombination/h5ad'
GCS_SAMPLE = 'gs://rtw-autoclass/xRW192/xRW192/{sample}/outs/filtered_feature_bc_matrix.h5'

MIN_GEX_UMI = 2000
MAX_MITO_PCT = 10
MIN_GENE_COUNT = 3

# the canonical gene set used by the existing per-target h5ads -- reindex to this so
# recombinants are directly comparable
CANONICAL_GENES_SOURCE = f'{pgd.ps_config.PS_CELLS_DIR}/target.HDAC1_HDAC2.h5ad'


def canonical_genes():
    import anndata as ad
    a = ad.read_h5ad(CANONICAL_GENES_SOURCE, backed='r')
    return a.var_names.to_numpy()


def download_sample_matrix(sample_id, tmp_dir):
    dest = os.path.join(tmp_dir, f'{sample_id}.h5')
    url = GCS_SAMPLE.format(sample=sample_id)
    subprocess.run(['gsutil', '-q', 'cp', url, dest], check=True)
    return dest


def process_sample(sample_id, calls, canonical, tmp_dir, keep_cell_ids):
    """Load one sample's filtered matrix, restrict to keep_cell_ids, apply the original QC +
    normalization + z-scoring, using control stats from DESIGNED intergenic cells in this sample.
    """
    h5_path = download_sample_matrix(sample_id, tmp_dir)
    try:
        adata = sc.read_10x_h5(h5_path)
    finally:
        os.remove(h5_path)  # stream: never keep more than one sample's matrix on disk

    adata.var_names_make_unique()
    adata.obs['sample_ID'] = sample_id
    adata.obs['cell_ID'] = sample_id + '_' + adata.obs_names.astype(str)
    adata.obs = adata.obs.set_index('cell_ID')

    sample_calls = calls[calls.sample_ID == sample_id].set_index('cell_ID')

    # designed intergenic-control cells for THIS sample: correctly-paired 2-guide cells whose
    # construct is an INTERGENIC_CONTROL construct. NOT recombinant ctrl+ctrl cells -- those are
    # exactly the population under test and must not contaminate their own reference.
    design_ctrl_ids = sample_calls.index[
        (sample_calls.guide_class == 'n2_correct')
        & sample_calls.construct1.astype(str).str.startswith('INTERGENIC_CONTROL')
    ]

    keep_ids = [c for c in keep_cell_ids if c.startswith(sample_id + '_')]
    all_ids = pd.Index(keep_ids).union(design_ctrl_ids)
    present = all_ids.intersection(adata.obs_names)
    adata = adata[present].copy()
    adata.obs['is_designed_control'] = adata.obs_names.isin(design_ctrl_ids)
    adata.obs['is_recombinant'] = adata.obs_names.isin(keep_ids)

    if adata.obs['is_designed_control'].sum() < 10:
        print(f'    [skip {sample_id}] too few designed-control cells '
              f'({int(adata.obs["is_designed_control"].sum())})')
        return None

    # ---- filter_on_GEX_quality (verbatim logic from 03_perturbseq_preprocessing.ipynb) ----
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))
    adata.var['hb'] = adata.var_names.str.contains('^HB[^(P)]')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt', 'ribo', 'hb'], inplace=True, log1p=True)

    adata = adata[adata.obs['pct_counts_mt'] < MAX_MITO_PCT].copy()
    sc.pp.filter_cells(adata, min_counts=MIN_GEX_UMI)
    sc.pp.filter_genes(adata, min_counts=MIN_GENE_COUNT)

    n_ctrl_after = int(adata.obs['is_designed_control'].sum())
    n_rec_after = int(adata.obs['is_recombinant'].sum())
    if n_ctrl_after < 10 or n_rec_after == 0:
        print(f'    [skip {sample_id}] after QC: {n_ctrl_after} controls, {n_rec_after} recombinants')
        return None

    # ---- normalize_GEX_to_internal_control, using ONLY designed controls for the reference ----
    import scipy.sparse as sp
    X = adata.X
    Xd = np.asarray(X.todense()) if sp.issparse(X) else np.asarray(X)
    adata.layers['counts'] = X.copy()

    ctrl_mask = adata.obs['is_designed_control'].to_numpy()
    reads_per_cell = Xd.sum(axis=1)
    reads_per_control_cell = Xd[ctrl_mask].sum(axis=1)
    median_reads_per_control = np.median(reads_per_control_cell)
    scaling = median_reads_per_control / reads_per_cell
    m = Xd.astype(np.float64) * scaling[:, None]
    adata.X = m

    # ---- zscore_GEX_on_internal_control, same designed-control-only reference ----
    adata.layers['adjusted_counts'] = adata.X.copy()
    c_m = adata.X[ctrl_mask]
    control_mean = c_m.mean(axis=0)
    control_std = c_m.std(axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        adata.X = (adata.X - control_mean) / control_std

    # ---- reindex to the canonical gene set (23,580 genes) ----
    present_genes = [g for g in canonical if g in adata.var_names]
    adata = adata[:, present_genes].copy()

    return adata[adata.obs['is_recombinant']].copy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genotype-classes', nargs='*',
                    default=['single-gene', 'ctrl+ctrl', 'two-gene'])
    ap.add_argument('--max-per-class-per-sample', type=int, default=None,
                    help='optional cap, for a faster smoke run')
    args = ap.parse_args()

    os.makedirs(REC_H5AD_DIR, exist_ok=True)
    rec = pd.read_parquet(f'{REC_TABLE_DIR}/recombinant_genotypes.parquet')
    rec = rec[rec['genotype_class'].isin(args.genotype_classes)]
    if args.max_per_class_per_sample:
        rec = (rec.groupby(['sample_ID', 'genotype_class'], group_keys=False)
               .apply(lambda g: g.sample(min(len(g), args.max_per_class_per_sample), random_state=0)))
    calls = pd.read_parquet(f'{REC_TABLE_DIR}/guide_calls_all_cells.parquet')
    canonical = canonical_genes()
    print(f'canonical gene set: {len(canonical)} genes')
    print(f'recombinant cells to recover: {len(rec)} across {rec.sample_ID.nunique()} samples')

    keep_ids = set(rec['cell_ID'])
    samples = sorted(rec['sample_ID'].unique())
    meta = rec.set_index('cell_ID')[['gene1', 'gene2', 'genotype_class', 'genotype_key',
                                     'construct1', 'construct2', 'arm1', 'arm2']]

    # checkpoint PER SAMPLE to disk and drop the AnnData from memory immediately -- holding all
    # 24 samples' recombinant subsets (up to ~141k cells total) in a Python list at once is what
    # drove RAM past free capacity in the first attempt.
    per_sample_paths = []
    with tempfile.TemporaryDirectory(dir='/mnt/disks/ps1/recombination') as tmp:
        for si, s in enumerate(samples, 1):
            print(f'\n=== {s} ({si}/{len(samples)}) ===', flush=True)
            out = process_sample(s, calls, canonical, tmp, keep_ids)
            if out is None:
                continue
            out.obs = out.obs.join(meta, how='left')
            p = f'{REC_H5AD_DIR}/_checkpoint_{s}.h5ad'
            out.write_h5ad(p)
            per_sample_paths.append(p)
            print(f'  recovered {out.n_obs} recombinant cells with GEX -> {p}', flush=True)
            del out

    if not per_sample_paths:
        raise SystemExit('no samples yielded recombinant GEX')

    # NOTE: this needs ~60-75GB peak RAM to hold all 24 checkpoints' dense X + 2 layers at once
    # (confirmed empirically: killed at 32GB RSS and still climbing after 12/24 files on a 62GB
    # box). Only run this once enough RAM is available -- see analysis notes for the pairwise
    # float32 fold alternative (~2.8GB/sample incremental) if a smaller-memory path is needed
    # instead of more RAM.
    import anndata as ad
    print('\nconcatenating per-sample checkpoints...', flush=True)
    combined = ad.concat([ad.read_h5ad(p) for p in per_sample_paths], join='outer')
    out_path = f'{REC_H5AD_DIR}/recombinants_all.h5ad'
    combined.write_h5ad(out_path)
    print(f'\nwrote {out_path}: {combined.n_obs} cells x {combined.n_vars} genes', flush=True)
    print(combined.obs['genotype_class'].value_counts().to_string())

    for p in per_sample_paths:
        os.remove(p)


if __name__ == '__main__':
    main()
