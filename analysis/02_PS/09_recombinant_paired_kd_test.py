"""Stage 4e: within-spacer paired knockdown test.

For each spacer used by a single-gene recombinant (targeting + control-spacer combination),
compare knockdown of the targeted gene in:
  (a) the recombinant context (this exact construct's targeting arm, paired with an unrelated
      recombination partner instead of its designed control-spacer partner)
  (b) the DESIGNED context (the same construct_id's dual-guide cells in the existing
      per-perturbation h5ads -- both arms detected, correct_pair)

If the same spacer knocks its gene down equally well in both contexts (slope ~ 1, intercept ~ 0
in a KD_recomb ~ KD_designed regression), recombinants are functionally equivalent perturbations
mis-filed under the wrong genotype label -- i.e. genuine contamination of downstream analyses,
not inert artifacts.

Only single-gene recombinants are used here (Stage 4e "main test" in the plan): each has exactly
one construct/arm whose targeting spacer is unambiguous and comparable to the SAME construct's
designed dual-guide cells.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/09_recombinant_paired_kd_test.py
"""
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402

REC_PATH = '/mnt/disks/ps1/recombination/h5ad/recombinants_all.h5ad'
OUT_DIR = '/mnt/disks/ps1/recombination/tables'
MIN_CELLS_PER_SPACER = 5


def load_recombinant_side():
    rec = ad.read_h5ad(REC_PATH)
    o = rec.obs.copy()
    sg_mask = (o['genotype_class'] == 'single-gene').to_numpy()
    o = o[sg_mask].copy()
    o['target_gene'] = np.where(o['gene1'] != 'ctrl', o['gene1'], o['gene2']).astype(str)
    o['target_construct'] = np.where(o['gene1'] != 'ctrl', o['construct1'], o['construct2']).astype(str)

    genes_needed = sorted(set(o['target_gene'].unique()) & set(rec.var_names))
    # vectorized: pull all needed gene columns in ONE fancy-index operation (not one AnnData
    # slice per gene -- rec[:, g] rebuilds a full view/copy of obs/var/uns each call, which for
    # ~740 genes dominated the runtime here, confirmed: killed at 190s with no output).
    gene_pos = rec.var_names.get_indexer(genes_needed)
    Xg = np.asarray(rec.X[:, gene_pos])[sg_mask]  # cells x genes_needed, restricted to single-gene rows
    lc_full, _ = pgd.log2cptt(rec, genes_needed)
    LCg = lc_full.to_numpy()[sg_mask] if len(lc_full.columns) else np.full((sg_mask.sum(), len(genes_needed)), np.nan)
    gene_col = {g: i for i, g in enumerate(genes_needed)}

    # group once by (gene, construct) instead of nested groupby -- a single groupby-agg pass
    o = o.reset_index(drop=False)  # keep cell_ID as a column so positions align with Xg rows
    o['row_pos'] = np.arange(len(o))
    o['gene_idx'] = o['target_gene'].map(gene_col)
    o = o.dropna(subset=['gene_idx'])  # target_gene not in rec.var_names (dropped from genes_needed)

    rows = []
    for (gene, construct), grp in o.groupby(['target_gene', 'target_construct'], observed=True, sort=False):
        if len(grp) < MIN_CELLS_PER_SPACER:
            continue
        gi = int(grp['gene_idx'].iloc[0])
        pos = grp['row_pos'].to_numpy()
        zv = Xg[pos, gi]
        lcv = LCg[pos, gi] if gi < LCg.shape[1] else np.full(len(pos), np.nan)
        rows.append(dict(
            gene=gene, construct_id=construct, n_cells_recomb=len(pos),
            z_recomb_mean=np.nanmean(zv), z_recomb_median=np.nanmedian(zv),
            lc_recomb_mean=np.nanmean(lcv),
        ))
    return pd.DataFrame(rows)


def designed_side(recomb_df, arm_map):
    """For each (gene, construct_id) needed, get the designed dual-guide cells' KD of that gene
    from the existing per-perturbation h5ad, restricted to single_guide == 'False'."""
    cid2target = arm_map.drop_duplicates('construct_id').set_index('construct_id')['target'].to_dict()
    recomb_df = recomb_df.copy()
    recomb_df['target_label'] = recomb_df['construct_id'].map(cid2target)
    missing = recomb_df['target_label'].isna().sum()
    if missing:
        print(f'  WARNING: {missing} constructs have no target_label; dropping', flush=True)
        recomb_df = recomb_df.dropna(subset=['target_label'])

    out_rows = []
    targets = sorted(recomb_df['target_label'].unique())
    print(f'  {len(targets)} designed target h5ads to scan', flush=True)

    for ti, t in enumerate(targets, 1):
        path = pgd.ps_config.cells_path(t)
        if not os.path.exists(path):
            continue
        sub = recomb_df[recomb_df['target_label'] == t]
        genes_needed = sub['gene'].unique().tolist()

        a = ad.read_h5ad(path)
        o = a.obs
        is_dual = (o['single_guide'].astype(str) == 'False').to_numpy()
        cid = o['construct_id'].astype(str).to_numpy()

        present_genes = [g for g in genes_needed if g in a.var_names]
        if not present_genes:
            del a
            continue
        lc, _ = pgd.log2cptt(a, present_genes)
        # vectorized: one fancy-index pull of all needed columns, not one a[:, g] slice per gene
        # (each such slice rebuilds a full AnnData view -- negligible for 1-2 genes/file but adds
        # up over 1141 files, and .iterrows() below is itself slow for the same reason).
        gene_pos = a.var_names.get_indexer(present_genes)
        Zg = np.asarray(a.X[:, gene_pos])
        LCg = lc.to_numpy() if len(lc.columns) else np.full((a.n_obs, len(present_genes)), np.nan)
        gcol = {g: i for i, g in enumerate(present_genes)}

        for row in sub.itertuples(index=False):
            g, c = row.gene, row.construct_id
            if g not in gcol:
                continue
            mask = is_dual & (cid == c)
            n = int(mask.sum())
            if n < MIN_CELLS_PER_SPACER:
                continue
            gi = gcol[g]
            zv = Zg[mask, gi]
            lcv = LCg[mask, gi] if gi < LCg.shape[1] else np.full(n, np.nan)
            out_rows.append(dict(
                gene=g, construct_id=c, n_cells_designed=n,
                z_designed_mean=float(np.nanmean(zv)),
                z_designed_median=float(np.nanmedian(zv)),
                lc_designed_mean=float(np.nanmean(lcv)),
            ))
        del a
        if ti % 100 == 0:
            print(f'    scanned {ti}/{len(targets)} targets', flush=True)

    return pd.DataFrame(out_rows)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print('=== recombinant side (single-gene genotype class) ===', flush=True)
    recomb_df = load_recombinant_side()
    print(f'  {len(recomb_df)} (gene, construct_id) spacer entries with >= {MIN_CELLS_PER_SPACER} cells', flush=True)

    print('\n=== arm map (for construct_id -> target label) ===', flush=True)
    arm_map = pgd.load_arm_map()

    print('\n=== designed side (per-perturbation h5ads, dual-guide cells only) ===', flush=True)
    designed_df = designed_side(recomb_df, arm_map)
    print(f'  {len(designed_df)} matched designed spacer entries', flush=True)

    paired = recomb_df.merge(designed_df, on=['gene', 'construct_id'], how='inner')
    print(f'\n=== paired (both sides present): {len(paired)} spacers ===', flush=True)

    paired['delta_z'] = paired['z_recomb_mean'] - paired['z_designed_mean']
    paired['delta_lc'] = paired['lc_recomb_mean'] - paired['lc_designed_mean']

    out_path = f'{OUT_DIR}/recombinant_paired_kd_test.csv'
    paired.to_csv(out_path, index=False)
    print(f'wrote {out_path}', flush=True)

    print('\n=== summary ===')
    print(f"median z: recomb={paired['z_recomb_mean'].median():.4f}  "
          f"designed={paired['z_designed_mean'].median():.4f}  "
          f"delta={paired['delta_z'].median():+.4f}")
    print(f"median log2CPTT: recomb={paired['lc_recomb_mean'].median():.4f}  "
          f"designed={paired['lc_designed_mean'].median():.4f}  "
          f"delta={paired['delta_lc'].median():+.4f}")


if __name__ == '__main__':
    main()
