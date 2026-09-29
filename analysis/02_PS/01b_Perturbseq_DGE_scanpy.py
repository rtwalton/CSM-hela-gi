"""scanpy rank_genes_groups DGE (target vs pooled INTERGENIC controls), dual-guide cells only.

Motivation: the HeLa-vs-NPC GSK3A/B comparison had HeLa from edgeR and NPC
from scanpy rank_genes_groups. This produces a scanpy-based HeLa table so 
HeLa and NPC are method-matched.

"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

GITDIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, GITDIR)
from analysis import ps_config  # noqa: E402

OUT_DIR = f'{ps_config.PS_OUT_ROOT}/per_perturbation/DGE_scanpy'

# scanpy's rank_genes_groups output columns -> the canonical names used downstream
CANON = ['names', 'scores', 'logfoldchanges', 'pvals', 'pvals_adj']

TARGET_SUM = 1e4      # counts-per-10k, then log1p -- scanpy's standard
MIN_CELLS_PER_CONSTRUCT = 10   # matches edgeR's min_cells, applied to the target only


def load_control_cells(target_genes=None, verbose=True):
    """Pool all 100 INTERGENIC_CONTROL-* targets (dual-guide cells) into one AnnData.

    Only the `counts` layer is kept -- `.X` in these files is scaled data with NaNs.
    """
    import anndata as ad

    blocks = []
    controls = ps_config.list_targets('intergenic')
    for i, ctrl in enumerate(controls, 1):
        a = ps_config.load_cells(ctrl)
        if a.n_obs == 0:
            continue
        b = ad.AnnData(
            X=a.layers['counts'].copy(),
            obs=a.obs[['construct_id']].copy(),
            var=pd.DataFrame(index=a.var_names.copy()),
        )
        b.obs['target'] = 'CONTROL'
        blocks.append(b)
        if verbose and i % 25 == 0:
            print(f'  loaded {i}/{len(controls)} control targets', flush=True)
        del a
    # inner join on genes, like the edgeR script's ad.concat default
    ctrl = ad.concat(blocks, join='inner', index_unique=None)
    del blocks
    if target_genes is not None:
        keep = [g for g in ctrl.var_names if g in set(target_genes)]
        ctrl = ctrl[:, keep].copy()
    return ctrl


def load_target_cells(target, min_cells=MIN_CELLS_PER_CONSTRUCT):
    """Dual-guide cells for one target, counts layer only, constructs with >= min_cells."""
    import anndata as ad

    a = ps_config.load_cells(target)
    if a.n_obs == 0:
        return None
    vc = a.obs['construct_id'].value_counts()
    keep_constructs = set(vc[vc >= min_cells].index)
    mask = a.obs['construct_id'].isin(keep_constructs).to_numpy()
    if mask.sum() == 0:
        return None
    a = a[mask]
    b = ad.AnnData(
        X=a.layers['counts'].copy(),
        obs=a.obs[['construct_id']].copy(),
        var=pd.DataFrame(index=a.var_names.copy()),
    )
    b.obs['target'] = target
    return b


def run_scanpy_dge(target_ad, ctrl_ad, target, method='wilcoxon', seed=0,
                   downsample_controls=None):
    """rank_genes_groups: target vs pooled CONTROL, per cell.

    Returns (result_df indexed by gene, info dict).
    """
    import anndata as ad
    import scanpy as sc

    ctrl = ctrl_ad
    if downsample_controls is not None and ctrl.n_obs > downsample_controls:
        rng = np.random.default_rng(seed)
        idx = rng.choice(ctrl.n_obs, size=downsample_controls, replace=False)
        # sort so the subset stays in a deterministic order
        ctrl = ctrl[np.sort(idx)].copy()

    common = [g for g in target_ad.var_names if g in set(ctrl.var_names)]
    comb = ad.concat(
        [target_ad[:, common].copy(), ctrl[:, common].copy()],
        join='inner', index_unique=None,
    )
    comb.obs['group'] = pd.Categorical(
        np.where(comb.obs['target'].astype(str) == 'CONTROL', 'CONTROL', target),
        categories=[target, 'CONTROL'],
    )

    # drop genes with zero counts in BOTH groups -- they carry no information and scanpy would
    # emit nan/0 LFCs for them
    X = comb.X
    tot = np.asarray(X.sum(axis=0)).ravel() if sp.issparse(X) else np.asarray(X).sum(axis=0)
    comb = comb[:, tot > 0].copy()

    sc.pp.normalize_total(comb, target_sum=TARGET_SUM)
    sc.pp.log1p(comb)

    sc.tl.rank_genes_groups(
        comb,
        groupby='group',
        groups=[target],
        reference='CONTROL',
        method=method,
        pts=True,
    )
    res = sc.get.rank_genes_groups_df(comb, group=target)
    res = res.rename(columns={'pvals_adj': 'pvals_adj'})
    res = res.set_index('names')
    res.index.name = 'names'

    info = {
        'n_cells_target': int(target_ad.n_obs),
        'n_cells_control': int(ctrl.n_obs),
        'n_constructs_target': int(target_ad.obs['construct_id'].nunique()),
        'n_genes_tested': int(res.shape[0]),
        'method': method,
    }
    return res, info


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('--targets', nargs='*', default=['GSK3B_GSK3A', 'GSK3A', 'GSK3B'],
                    help='targets to run (default: the GSK3 DKO and its two singles)')
    ap.add_argument('--method', default='wilcoxon', choices=['wilcoxon', 't-test', 't-test_overestim_var'])
    ap.add_argument('--downsample-controls', type=int, default=None,
                    help='also write a run with controls downsampled to N cells')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--overwrite', action='store_true')
    args = ap.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)

    todo = []
    for t in args.targets:
        out = os.path.join(OUT_DIR, f'{t}.csv')
        if os.path.exists(out) and not args.overwrite:
            print(f'{t}: exists, skipping (use --overwrite)')
            continue
        todo.append(t)
    if not todo:
        print('nothing to do')
        return

    # load each target first so controls can be restricted to the shared gene set once
    targets_ad = {}
    for t in todo:
        a = load_target_cells(t)
        if a is None:
            print(f'{t}: no dual-guide cells with >= {MIN_CELLS_PER_CONSTRUCT} per construct -- skipping')
            continue
        targets_ad[t] = a
        print(f'{t}: {a.n_obs} dual-guide cells, {a.obs["construct_id"].nunique()} constructs')
    if not targets_ad:
        print('no runnable targets')
        return

    print(f'\npooling {len(ps_config.list_targets("intergenic"))} INTERGENIC control targets '
          '(dual-guide cells)...', flush=True)
    ctrl = load_control_cells()
    print(f'controls: {ctrl.n_obs} cells, {ctrl.obs["construct_id"].nunique()} constructs, '
          f'{ctrl.n_vars} genes')

    rows = []
    for t, tad in targets_ad.items():
        print(f'\n=== {t} ===', flush=True)
        res, info = run_scanpy_dge(tad, ctrl, t, method=args.method, seed=args.seed)
        out = os.path.join(OUT_DIR, f'{t}.csv')
        res.to_csv(out)
        n_sig = ((res['pvals_adj'] < 0.05) & (res['logfoldchanges'].abs() > 1)).sum()
        print(f'  {info}  -> {out}')
        print(f'  DEGs (|LFC|>1, padj<0.05): {n_sig}')
        rows.append({'target': t, 'run': 'full_controls', **info, 'n_DEG': int(n_sig)})

        if args.downsample_controls:
            res_d, info_d = run_scanpy_dge(
                tad, ctrl, t, method=args.method, seed=args.seed,
                downsample_controls=args.downsample_controls,
            )
            out_d = os.path.join(OUT_DIR, f'{t}.downsampled.csv')
            res_d.to_csv(out_d)
            n_sig_d = ((res_d['pvals_adj'] < 0.05) & (res_d['logfoldchanges'].abs() > 1)).sum()
            print(f'  downsampled: {info_d} -> {out_d}')
            print(f'  DEGs downsampled: {n_sig_d}')
            rows.append({'target': t, 'run': f'controls_n={args.downsample_controls}',
                         **info_d, 'n_DEG': int(n_sig_d)})

    summary = pd.DataFrame(rows)
    summary_path = os.path.join(OUT_DIR, '_run_summary.csv')
    summary.to_csv(summary_path, index=False)
    print(f'\nsummary -> {summary_path}')
    print(summary.to_string(index=False))


if __name__ == '__main__':
    main()
