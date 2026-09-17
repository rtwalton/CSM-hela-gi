"""Precompute the expensive matched-UMI-count statistics for the library-wide guide-dose
section of `07_library_wide_on_target_knockdown_guide_call_comparison.ipynb`.

The permutation test, cluster bootstrap, and clustered-SE OLS regression over
`guide_dose_cell_table_library_wide.parquet` (420k cells, 3687 construct clusters) take a
few minutes combined -- too slow to re-run every time the notebook is opened. This script runs
them all ONCE and writes every result the notebook needs to
`figures/DGE_guide_call_comparison_library_wide/guide_umi_matched_*` so the notebook can just
read files back.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07c_compute_matched_umi_stats.py
Re-run only if `guide_dose_cell_table_library_wide.parquet` changes (i.e. after re-running
`07b_build_library_wide_guide_dose_table.py`).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import chi2

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402

FIGURE_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), '..', '..',
    'figures', 'DGE_guide_call_comparison_library_wide',
)
READOUT = 'kd_delta_mean'
STRATA = ('target', 'construct_id', 'umi_bin')
MIN_CELLS_PER_BIN_DR = 30
MIN_CELLS_PER_ARM_MIX = 5


def main():
    os.makedirs(FIGURE_DIR, exist_ok=True)

    tbl = pd.read_parquet(f'{pgd.TABLE_DIR}/guide_dose_cell_table_library_wide.parquet')
    tbl['is_dual'] = tbl['is_dual'].astype(bool)
    print(f'{len(tbl)} cells, {tbl.target.nunique()} targets')

    tbl_b = pgd.add_umi_bins(tbl, col='umi_max')

    # --- unmatched gap (baseline) ---------------------------------------------------------
    unmatched = {}
    for col in ['kd_delta_mean', 'z_arm1']:
        d = tbl.dropna(subset=[col])
        d = d[np.isfinite(d[col])]  # a handful of z_arm1/z_arm2 rows are +/-inf (source z-score div-by-zero)
        a = d.loc[d.is_dual, col]
        b = d.loc[~d.is_dual, col]
        unmatched[col] = dict(mean_dual=float(a.mean()), mean_single=float(b.mean()),
                              diff=float(a.mean() - b.mean()), n_dual=int(len(a)), n_single=int(len(b)))
    unmatched_diff = unmatched[READOUT]['diff']
    print(f'unmatched diff ({READOUT}): {unmatched_diff:+.4f}')

    # --- matched estimator: stratum-weighted difference ----------------------------------
    est, per_stratum = pgd.stratum_weighted_difference(tbl_b, READOUT, strata=STRATA)
    print(f'matched (stratum-weighted) estimate: {est:+.4f}  (n_strata={len(per_stratum)})')
    per_stratum.to_csv(f'{FIGURE_DIR}/guide_umi_matched_per_stratum.csv', index=False)

    # --- permutation test ------------------------------------------------------------------
    obs_est, p_perm, null = pgd.permutation_test(tbl_b, READOUT, strata=STRATA, n_perm=2000, seed=0)
    print(f'permutation test: obs={obs_est:+.4f}  p={p_perm:.4g}  (n_perm={len(null)})')

    # --- cluster bootstrap CI ---------------------------------------------------------------
    # 3687 unique construct_id clusters library-wide (vs. a few hundred for the 13-DKO version
    # in the removed 06_guide_umi_matched_comparison.ipynb, see git history) makes each resample's concat expensive; 200
    # boots is enough for a stable 95% CI at this scale and takes a couple of minutes.
    def stat_fn(boot):
        return pgd.stratum_weighted_difference_fast(boot, READOUT, strata=STRATA)

    boot_ests = pgd.cluster_bootstrap(tbl_b, stat_fn, cluster_col='construct_id', n_boot=200, seed=0)
    boot_ests = boot_ests[np.isfinite(boot_ests)]
    ci_lo, ci_hi = np.percentile(boot_ests, [2.5, 97.5])
    print(f'cluster bootstrap 95% CI: [{ci_lo:+.4f}, {ci_hi:+.4f}]  (n_boot={len(boot_ests)})')

    # --- sensitivity: symmetric matched subsample + umi_total matching --------------------
    matched_cells = pgd.matched_subsample(tbl_b, strata=STRATA, seed=0)
    a_sub = matched_cells.loc[matched_cells.is_dual, READOUT]
    b_sub = matched_cells.loc[~matched_cells.is_dual, READOUT]
    matched_subsample_diff = float(a_sub.mean() - b_sub.mean())
    print(f'symmetric matched subsample: n_dual={len(a_sub)} n_single={len(b_sub)}  '
          f'diff={matched_subsample_diff:+.4f}')

    tbl_tot = pgd.add_umi_bins(tbl, col='umi_total')
    est_tot, _ = pgd.stratum_weighted_difference(tbl_tot, READOUT, strata=STRATA)
    print(f'sensitivity (umi_total matching): {est_tot:+.4f}')

    # --- balance check -----------------------------------------------------------------------
    balance_before = pgd.standardized_mean_diff(tbl_b, ['log_depth', 'n_genes_by_counts', 'pct_counts_mt'])
    balance_after = pgd.standardized_mean_diff(matched_cells, ['log_depth', 'n_genes_by_counts', 'pct_counts_mt'])
    balance = balance_before.merge(balance_after, on='covariate', suffixes=('_before', '_after'))
    balance.to_csv(f'{FIGURE_DIR}/guide_umi_matched_balance_table.csv', index=False)

    # --- dose-response superimposition (binned curves) --------------------------------------
    d_dr = tbl_b.dropna(subset=[READOUT, 'log2_umi_max']).copy()
    bins_dr = np.arange(2, 15, 1)

    def se(x):
        x = x.dropna()
        return x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan

    def build_arm_dose_response_curve(arm1_col, arm2_col, detected_col, undetected_col):
        """Per-arm/per-guide long table: each guide's own UMI count paired with its own gene's
        knockdown, rather than a single per-cell umi_max/kd_delta_mean point. Dual-guide cells
        contribute one row per arm (their own guide observed for both); single-guide cells
        contribute one row for the detected arm's own gene (guide observed) and one row for the
        undetected arm's gene (no guide observed for THAT arm) -- binned against the SAME x
        (the single-guide cell's one observed UMI value, umi_max) since that's the only dose
        measurement the cell has. A handful of z_arm1/z_arm2/z_detected/z_undetected rows are
        +/-inf (division by zero in the source z-scoring); dropped along with the ordinary NaNs.
        """
        dual_rows = pd.concat([
            pd.DataFrame({
                'group': 'dual-guide',
                'umi': tbl_b.loc[tbl_b.is_dual, 'umi_arm1'],
                'kd': tbl_b.loc[tbl_b.is_dual, arm1_col],
            }),
            pd.DataFrame({
                'group': 'dual-guide',
                'umi': tbl_b.loc[tbl_b.is_dual, 'umi_arm2'],
                'kd': tbl_b.loc[tbl_b.is_dual, arm2_col],
            }),
        ], ignore_index=True)
        single_rows = pd.concat([
            pd.DataFrame({
                'group': 'single-guide, own gene (detected)',
                'umi': tbl_b.loc[~tbl_b.is_dual, 'umi_max'],
                'kd': tbl_b.loc[~tbl_b.is_dual, detected_col],
            }),
            pd.DataFrame({
                'group': 'single-guide, other gene (undetected)',
                'umi': tbl_b.loc[~tbl_b.is_dual, 'umi_max'],
                'kd': tbl_b.loc[~tbl_b.is_dual, undetected_col],
            }),
        ], ignore_index=True)
        d_arm = pd.concat([dual_rows, single_rows], ignore_index=True).dropna(subset=['umi', 'kd'])
        d_arm = d_arm[np.isfinite(d_arm['kd']) & (d_arm['umi'] > 0)]
        d_arm['log2_umi'] = np.log2(d_arm['umi'])
        d_arm['bin'] = pd.cut(d_arm['log2_umi'], bins=bins_dr)

        curve = d_arm.groupby(['group', 'bin'], observed=True)['kd'].agg(['mean', se, 'count']).reset_index()
        curve.columns = ['group', 'bin', 'mean', 'sem', 'n']
        curve['bin_mid'] = curve['bin'].apply(lambda b: b.mid).astype(float)
        curve['bin_left'] = curve['bin'].apply(lambda b: b.left).astype(float)
        curve['bin_right'] = curve['bin'].apply(lambda b: b.right).astype(float)
        return curve.drop(columns='bin')

    curve_all = build_arm_dose_response_curve('kd_delta_arm1', 'kd_delta_arm2',
                                               'kd_delta_detected', 'kd_delta_undetected')
    curve_all.to_csv(f'{FIGURE_DIR}/guide_umi_matched_dose_response_curves.csv', index=False)

    curve_all_z = build_arm_dose_response_curve('z_arm1', 'z_arm2', 'z_detected', 'z_undetected')
    curve_all_z.to_csv(f'{FIGURE_DIR}/guide_umi_matched_dose_response_curves_zscore.csv', index=False)

    # --- regression test: vertical-offset vs shape (interaction) --------------------------
    # C(construct_id) fixed effects (thousands of levels) are impractical for a dense OLS
    # design matrix library-wide, unlike the 13-DKO version; C(target) + construct-clustered
    # SEs captures the same within-construct correlation without materializing per-construct
    # dummy columns.
    dreg = d_dr.copy()
    dreg['is_dual'] = dreg['is_dual'].astype(int)
    dreg['log_depth'] = dreg['log_depth'].fillna(dreg['log_depth'].median())
    dreg['u1'] = dreg['log2_umi_max']
    dreg['u2'] = dreg['log2_umi_max'] ** 2
    dreg['u3'] = dreg['log2_umi_max'] ** 3

    model_main = smf.ols(
        f'{READOUT} ~ is_dual + u1 + u2 + u3 + log_depth + C(target)',
        data=dreg).fit(cov_type='cluster', cov_kwds={'groups': dreg['construct_id']})
    model_inter = smf.ols(
        f'{READOUT} ~ is_dual * (u1 + u2 + u3) + log_depth + C(target)',
        data=dreg).fit(cov_type='cluster', cov_kwds={'groups': dreg['construct_id']})

    lr_stat = 2 * (model_inter.llf - model_main.llf)
    lr_df = model_inter.df_model - model_main.df_model
    lr_p = chi2.sf(lr_stat, lr_df)
    print(f"is_dual coefficient: {model_main.params['is_dual']:+.4f}  "
          f"(SE {model_main.bse['is_dual']:.4f}, p={model_main.pvalues['is_dual']:.4g})")
    print(f'LR test for is_dual x UMI-shape interaction: stat={lr_stat:.2f}, df={lr_df:.0f}, p={lr_p:.4g}')

    regression_result = dict(
        is_dual_coef=float(model_main.params['is_dual']),
        is_dual_se=float(model_main.bse['is_dual']),
        is_dual_p=float(model_main.pvalues['is_dual']),
        is_dual_ci_lo=float(model_main.conf_int().loc['is_dual', 0]),
        is_dual_ci_hi=float(model_main.conf_int().loc['is_dual', 1]),
        lr_stat=float(lr_stat), lr_df=float(lr_df), lr_p=float(lr_p),
        n_obs=int(model_main.nobs),
    )

    # --- mixture / contamination fraction, library-wide ------------------------------------
    rows = []
    for t, g in tbl_b.groupby('target'):
        n_dual, n_single = int(g.is_dual.sum()), int((~g.is_dual).sum())
        if n_dual < MIN_CELLS_PER_ARM_MIX or n_single < MIN_CELLS_PER_ARM_MIX:
            continue
        kd_dual = g.loc[g.is_dual, READOUT].mean()
        kd_single = g.loc[~g.is_dual, READOUT].mean()
        f = pgd.mixture_fraction(kd_single, kd_dual, kd_control=0.0)
        rows.append(dict(target=t, kd_dual=kd_dual, kd_single=kd_single, mixture_fraction=f,
                         n_dual=n_dual, n_single=n_single))
    mix = pd.DataFrame(rows).sort_values('mixture_fraction')
    mix.to_csv(f'{FIGURE_DIR}/guide_umi_matched_contamination_fraction.csv', index=False)

    pooled_f = pgd.mixture_fraction(
        tbl_b.loc[~tbl_b.is_dual, READOUT].mean(), tbl_b.loc[tbl_b.is_dual, READOUT].mean(), 0.0)

    # --- summary table -----------------------------------------------------------------------
    matched_summary = pd.DataFrame([
        dict(estimator='unmatched', value=unmatched_diff, ci_lo=np.nan, ci_hi=np.nan, p=np.nan),
        dict(estimator='matched (stratum-weighted)', value=est, ci_lo=ci_lo, ci_hi=ci_hi, p=p_perm),
        dict(estimator='matched (umi_total sensitivity)', value=est_tot, ci_lo=np.nan, ci_hi=np.nan, p=np.nan),
        dict(estimator='symmetric matched subsample', value=matched_subsample_diff,
             ci_lo=np.nan, ci_hi=np.nan, p=np.nan),
        dict(estimator='regression-adjusted is_dual coef', value=regression_result['is_dual_coef'],
             ci_lo=regression_result['is_dual_ci_lo'], ci_hi=regression_result['is_dual_ci_hi'],
             p=regression_result['is_dual_p']),
    ])
    matched_summary['fraction_of_unmatched_gap'] = 1 - matched_summary['value'] / unmatched_diff
    matched_summary.to_csv(f'{FIGURE_DIR}/guide_umi_matched_summary.csv', index=False)

    # --- everything else the notebook needs, bundled as scalars/small tables --------------
    scalars = dict(
        n_cells=int(len(tbl)), n_targets=int(tbl.target.nunique()),
        n_dual=int(tbl.is_dual.sum()), n_single=int((~tbl.is_dual).sum()),
        unmatched=unmatched, unmatched_diff=float(unmatched_diff),
        matched_estimate=float(est), n_strata=int(len(per_stratum)),
        permutation_obs=float(obs_est), permutation_p=float(p_perm), n_perm=int(len(null)),
        bootstrap_ci_lo=float(ci_lo), bootstrap_ci_hi=float(ci_hi), n_boot=int(len(boot_ests)),
        umi_total_sensitivity=float(est_tot),
        matched_subsample_diff=matched_subsample_diff,
        matched_subsample_n_dual=int(len(a_sub)), matched_subsample_n_single=int(len(b_sub)),
        regression=regression_result,
        pooled_mixture_fraction=float(pooled_f),
        n_targets_with_mixture_fraction=int(len(mix)),
        median_mixture_fraction=float(mix['mixture_fraction'].median()),
        gold_standard_dkos=pgd.GOLD_STANDARD_DKOS,
    )
    with open(f'{FIGURE_DIR}/guide_umi_matched_scalars.json', 'w') as fh:
        json.dump(scalars, fh, indent=2)

    print(f'\nwrote all results to {FIGURE_DIR}/guide_umi_matched_*')


if __name__ == '__main__':
    main()
