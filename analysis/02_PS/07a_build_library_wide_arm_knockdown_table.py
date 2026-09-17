"""Build the per-cell, per-target-gene arm-resolved knockdown table for the full library
(single-gene AND combination constructs), consumed by
`07_library_wide_on_target_knockdown_guide_call_comparison.ipynb`.

For each library target: loads ALL cells (both + single-guide), resolves `feature_call` to the
set of observed arms, and -- for EACH gene the construct targets (one for single-gene constructs,
two for combos) -- labels whether that gene's own arm was observed, then computes that gene's
own-transcript knockdown on both readouts (depth-normalized log2CPTT and the pipeline's z-scored
X) relative to a GEM-matched control baseline. A dual-guide cell contributes one row per targeted
gene (both always "observed"); a single-guide cell contributes one row per targeted gene, each
independently labeled by whether that gene's specific arm was the one detected.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07a_build_library_wide_arm_knockdown_table.py
"""
import os
from glob import glob

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from natsort import natsorted
from tqdm import tqdm

from analysis.ps_config import PS_CELLS_DIR

DESIGN_CSV = 'datasets/HeLa_combo_library_design.20240624-115737.csv'
CONTROL_GENE = 'ctrl'
FIGURE_DIR = 'figures/DGE_guide_call_comparison_library_wide'
OUT_PATH = os.path.join(FIGURE_DIR, 'own_arm_observed_knockdown_percell.csv.gz')


def load_arm_gene_map(design_csv=DESIGN_CSV):
    """(construct_id, arm) -> gene targeted by that arm, for ALL targets (single-gene + combo).

    construct_id here matches the design file's own convention ({target}_v{target_version});
    the per-perturbation h5ads' obs['construct_id'] is {target}_v{V}_{V} (doubled suffix), so
    callers must strip the doubled suffix before joining.

    Single-gene rows resolve via targeting_spacer/control_spacer + target_spacer_pos
    (spacer_1_target/spacer_2_target are NaN for all Gene_Set=='SINGLE' rows). Combination rows
    resolve via spacer_1_target/spacer_2_target, which arm carries which gene alternates by
    target_version -- never infer the arm's gene from the GENE1_GENE2 name order.
    """
    des = pd.read_csv(design_csv, index_col=0)
    des = des[des['category'] != 'OR_CONTROL'].copy()  # OR4F29_v1_1 / OR4F4_v1_1 collide otherwise
    des['construct_id'] = des['target'].astype(str) + '_v' + des['target_version'].astype(str)

    single = des[des['Gene_Set'] == 'SINGLE'].copy()
    rows = []
    for arm in (1, 2):
        gene = np.where(single['target_spacer_pos'].astype(float) == arm, single['target'], CONTROL_GENE)
        rows.append(pd.DataFrame({
            'construct_id': single['construct_id'].to_numpy(),
            'arm': arm,
            'gene': gene,
        }))

    combo = des[des['Gene_Set'].astype(str).str.startswith('(') & des['target'].str.contains('_')].copy()
    rows.append(pd.DataFrame({
        'construct_id': combo['construct_id'].to_numpy(),
        'arm': 1,
        'gene': combo['spacer_1_target'].to_numpy(),
    }))
    rows.append(pd.DataFrame({
        'construct_id': combo['construct_id'].to_numpy(),
        'arm': 2,
        'gene': combo['spacer_2_target'].to_numpy(),
    }))

    return pd.concat(rows, ignore_index=True)


def log2cptt_for_genes(adata, genes, layer='counts'):
    M = adata.layers[layer]
    rowsum = np.asarray(M.sum(axis=1)).ravel() if sp.issparse(M) else np.asarray(M.sum(axis=1))
    rowsum = np.where(rowsum > 0, rowsum, np.nan)

    present = [g for g in genes if g in adata.var_names]
    if not present:
        return pd.DataFrame(index=adata.obs_names)
    gene_pos = adata.var_names.get_indexer(present)
    block = M[:, gene_pos]
    block = np.asarray(block.todense()) if sp.issparse(block) else np.asarray(block)
    vals = np.log2(block / rowsum[:, None] * 1e4 + 1.0)
    return pd.DataFrame({g: vals[:, i] for i, g in enumerate(present)}, index=adata.obs_names)


def zscored_for_genes(adata, genes):
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return pd.DataFrame(index=adata.obs_names)
    return pd.DataFrame(
        {g: np.asarray(adata[:, g].X).ravel() for g in present},
        index=adata.obs_names,
    )


def control_baseline_log2cptt(genes, n_constructs=30, seed=0):
    """Mean log2CPTT per (sample_ID, gene), pooled across a random subset of INTERGENIC_CONTROL
    constructs -- a GEM-matched control baseline (mirrors the GEM-internal-control convention
    used to build the pipeline's z-scored X, kept explicit here for the depth-normalized scale).
    """
    paths = sorted(glob(f'{PS_CELLS_DIR}/target.INTERGENIC_CONTROL-*.h5ad'))
    rng = np.random.default_rng(seed)
    paths = list(rng.choice(paths, size=min(n_constructs, len(paths)), replace=False))

    frames = []
    for p in paths:
        a = sc.read_h5ad(p)
        lc = log2cptt_for_genes(a, genes)
        if lc.empty:
            continue
        lc['sample_ID'] = a.obs['sample_ID'].astype(str).to_numpy()
        frames.append(lc)
        del a

    allc = pd.concat(frames, ignore_index=True)
    per_sample = allc.groupby('sample_ID').mean(numeric_only=True)
    overall = allc.drop(columns='sample_ID').mean(numeric_only=True)
    return per_sample, overall


def observed_arms(obs):
    """For each cell, the set of arms (1 and/or 2) whose feature was called.

    feature_call is '<construct>-sgRNA_1', '<construct>-sgRNA_2', or both pipe-joined; the
    construct_id in these h5ads is {target}_v{V}_{V} (doubled suffix).
    """
    calls = obs['feature_call'].astype(str).str.split('|')
    return calls.apply(lambda parts: {int(p.rsplit('_', 1)[-1]) for p in parts})


def guide_umi_max(obs):
    """Max guide UMI count across the called arm(s) -- the like-for-like dose scale: for a
    single-guide cell the sole value IS its max, for a dual-guide cell it's the larger of the two
    pipe-joined num_umis values."""
    umis = obs['num_umis'].astype(str).str.split('|')
    return umis.apply(lambda parts: max(float(u) for u in parts))


def main():
    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)
    os.makedirs(FIGURE_DIR, exist_ok=True)

    df_design = pd.read_csv(DESIGN_CSV, index_col=0)
    single_genes = sorted(df_design.query("Gene_Set == 'SINGLE'")['target'].unique())
    combo_mask = df_design['Gene_Set'].astype(str).str.startswith('(')
    combo_targets = sorted(
        df_design.loc[combo_mask & df_design['target'].str.contains('_'), 'target'].unique()
    )
    all_targets = natsorted(single_genes + combo_targets)
    combo_targets_set = set(combo_targets)

    arm_map = load_arm_gene_map()
    arm_map['key'] = arm_map['construct_id'] + '_arm' + arm_map['arm'].astype(str)
    arm_gene_lookup = arm_map.set_index('key')['gene'].to_dict()
    print(f'{len(arm_map)} arms resolved across {arm_map.construct_id.nunique()} constructs '
          f'(single-gene + combination)')

    all_target_genes = sorted(set(arm_map.loc[arm_map['gene'] != CONTROL_GENE, 'gene'].unique()))
    baseline_per_sample, baseline_overall = control_baseline_log2cptt(all_target_genes, n_constructs=30)
    print(f'{len(all_target_genes)} distinct genes targeted anywhere in the library')

    records = []

    for target in tqdm(all_targets, desc='per-cell, per-target-gene arm-resolved knockdown'):
        cells_path = f'{PS_CELLS_DIR}/target.{target}.h5ad'
        if not os.path.exists(cells_path):
            continue
        adata = sc.read_h5ad(cells_path)

        obs = adata.obs.copy()
        obs['construct_id_stripped'] = obs['construct_id'].astype(str).str.rsplit('_', n=1).str[0]
        arms = observed_arms(obs)
        obs['umi_max'] = guide_umi_max(obs)

        # this construct's arm -> gene assignment (may include CONTROL_GENE for single-gene arms)
        construct_ids_here = obs['construct_id_stripped'].unique()
        genes_arm1 = {cid: arm_gene_lookup.get(f'{cid}_arm1') for cid in construct_ids_here}
        genes_arm2 = {cid: arm_gene_lookup.get(f'{cid}_arm2') for cid in construct_ids_here}

        target_genes = sorted({g for g in list(genes_arm1.values()) + list(genes_arm2.values())
                                if g is not None and g != CONTROL_GENE})
        if not target_genes:
            continue

        log2cptt_df = log2cptt_for_genes(adata, target_genes)
        zscore_df = zscored_for_genes(adata, target_genes)

        X = adata.layers['counts']
        total_counts = np.asarray(X.sum(axis=1)).ravel() if sp.issparse(X) else np.asarray(X.sum(axis=1))
        log_depth = pd.Series(np.log2(np.where(total_counts > 0, total_counts, np.nan)), index=obs.index)

        is_dual = obs['single_guide'].astype(str) == 'False'

        for gene in target_genes:
            if gene not in log2cptt_df.columns:
                continue
            baseline_kd = obs['sample_ID'].astype(str).map(baseline_per_sample[gene]).fillna(baseline_overall[gene])

            # which arm carries THIS gene, per this cell's construct
            gene_arm = obs['construct_id_stripped'].map(
                lambda cid: (1 if genes_arm1.get(cid) == gene else 2 if genes_arm2.get(cid) == gene else np.nan)
            )
            own_arm_observed = pd.Series(
                [(a in s) if pd.notna(a) else False for a, s in zip(gene_arm, arms)],
                index=obs.index,
            )
            # a construct only counts for this gene if this gene is actually one of its targets
            applies = gene_arm.notna()
            if not applies.any():
                continue

            sub_idx = obs.index[applies]
            for cell_id in sub_idx:
                records.append({
                    'target': target,
                    'is_combo': target in combo_targets_set,
                    'gene': gene,
                    'gene_arm': int(gene_arm.loc[cell_id]),
                    'is_dual': bool(is_dual.loc[cell_id]),
                    'own_arm_observed': bool(own_arm_observed.loc[cell_id]),
                    'umi_max': obs.loc[cell_id, 'umi_max'],
                    'log_depth': log_depth.loc[cell_id],
                    'log2cptt': log2cptt_df.loc[cell_id, gene],
                    'log2cptt_delta_vs_control': log2cptt_df.loc[cell_id, gene] - baseline_kd.loc[cell_id],
                    'zscore_X': zscore_df.loc[cell_id, gene] if gene in zscore_df.columns else np.nan,
                })
        del adata

    df_arm_kd = pd.DataFrame(records)
    df_arm_kd.to_csv(OUT_PATH, index=False, compression='gzip')
    print(f'{len(df_arm_kd)} (cell, targeted-gene) rows across {df_arm_kd.target.nunique()} targets, '
          f'{df_arm_kd.gene.nunique()} distinct genes')
    print(f'wrote {OUT_PATH}')
    print(df_arm_kd.groupby(['is_dual', 'own_arm_observed']).size())


if __name__ == '__main__':
    main()
