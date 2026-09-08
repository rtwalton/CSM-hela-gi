import warnings
import os
import itertools
import numpy as np
import pandas as pd
import phate
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')

df_design = pd.read_csv(os.path.join(gitdir, 'datasets/HeLa_combo_library_design.20240624-115737.csv'), index_col=0)
all_combinations = df_design.query("GI_version == 'AB'").target.unique()

def fix_combination(gAB):
    
    if '_' not in gAB:
        # it's not a combination
        return gAB
        
    gBA = gAB.split('_')[1] + '_' + gAB.split('_')[0]
    if gAB in all_combinations:
        return gAB
    elif gBA in all_combinations:
        warnings.warn(f'Combination {gAB} is identified as {gBA}')
        return gBA
    else: raise ValueError(f'{gAB} is not a valid combination')
    
    
def run_phate(
    adata, pca_key = 'X_pca', phate_key='X_phate',
    n_pca=100, knn=15, knn_dist='euclidean', **kwargs
    ):
    
    p = phate.PHATE(
            random_state=0,
            n_jobs=-1,
            knn=knn,
            knn_dist=knn_dist,
            verbose=False,
            n_pca=n_pca,
            **kwargs,
        )

    adata.obsm[phate_key] = p.fit_transform(adata.obsm[pca_key])
    

    
def OPS_dotplot(adata, pvals, feature_cols, filename=None, cluster=True, show=True):
    
    warnings.filterwarnings(
        "ignore",
        message="Use obs .* instead of AnnData.obs_keys",
        category=FutureWarning
    )
    dp = sc.pl.DotPlot(
        adata, 
        feature_cols,
        groupby='target', 
        dot_size_df = (-np.log10(pvals[feature_cols])/4).clip(0,1),
        cmap='RdBu', vcenter=0, 
        vmin=-1, 
        vmax=1, 
        expression_cutoff=-np.inf,
        )
    
    if cluster:
        sc.tl.dendrogram(
            adata,
            groupby='target',
            var_names=feature_cols,
            # use_raw=True,
            cor_method='spearman',
            linkage_method='ward',
            optimal_ordering=True,
            inplace=True, 
            )
        dp.add_dendrogram(size=2)

    dp.color_legend_title ="z-score"

    # format the size-scale
    dp.size_title = "-log10 FDR\n(vs intergenic controls)"
    dp.smallest_dot = 20
    size_legend_ax = dp.get_axes()['size_legend_ax']
    size_legend_ax.set_xticks(np.arange(0,5,1)+0.5)
    size_legend_ax.set_xticklabels(np.arange(0,5,1))
    
    if filename != None:
        os.makedirs(os.path.dirname(filename), exist_ok=True)
        plt.savefig(f'{filename}.pdf', bbox_inches='tight')
        plt.savefig(f'{filename}.pdf', bbox_inches='tight')
    if show:
        plt.show()
    else:
        plt.close

# --------------------------------------------------------------------------
# AUROC bootstrap significance testing
# --------------------------------------------------------------------------
def bootstrap_auroc(df, score_col, true_col, cutoff=None, n_boot=2000, seed=0):
    """Bootstrap the AUROC of `score_col` predicting `true_col` in `df`.

    If `cutoff` is given, `true_col` is treated as continuous and binarized
    as (df[true_col] > cutoff); otherwise `true_col` is used as-is (already boolean).
    Rows where `score_col` or `true_col` is NaN are dropped.

    Returns (point_estimate, bootstrap_aucs) where bootstrap_aucs has shape (n_boot,).
    """
    rng = np.random.default_rng(seed)

    df_valid = df[[score_col, true_col]].dropna()
    y_score = df_valid[score_col].values
    y_true = df_valid[true_col].values
    if cutoff is not None:
        y_true = y_true > cutoff
    n = len(df_valid)

    point_est = roc_auc_score(y_true, y_score)

    aucs = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        y_true_bs, y_score_bs = y_true[idx], y_score[idx]
        # resample again if a bootstrap draw has only one class (AUROC undefined)
        while len(np.unique(y_true_bs)) < 2:
            idx = rng.integers(0, n, n)
            y_true_bs, y_score_bs = y_true[idx], y_score[idx]
        aucs[i] = roc_auc_score(y_true_bs, y_score_bs)

    return point_est, aucs


def bootstrap_auroc_comparison(df, group_col, score_col, true_col, cutoff=None, n_boot=2000, seed=0):
    """Bootstrap AUROC per group in `df[group_col]` and test all pairwise differences.

    See `bootstrap_auroc` for `score_col`/`true_col`/`cutoff` semantics.

    Returns (per_group_df, pairwise_df):
      per_group_df: one row per group with columns
        [group_col, 'n', 'auc', 'ci_lo', 'ci_hi']
      pairwise_df: one row per group pair with columns
        ['group_1', 'group_2', 'auc_diff', 'ci_lo', 'ci_hi', 'p_value', 'p_value_fdr_bh']
        (p_value_fdr_bh is the Benjamini-Hochberg FDR-corrected p-value across all pairs)
    """
    all_groups = df[group_col].dropna().unique()

    point_ests = {}
    boot_aucs = {}
    groups = []
    for group in all_groups:
        df_group = df[df[group_col] == group]
        df_valid = df_group[[score_col, true_col]].dropna()
        y_true = df_valid[true_col].values
        if cutoff is not None:
            y_true = y_true > cutoff
        if len(np.unique(y_true)) < 2:
            warnings.warn(
                f"Skipping group {group!r}: only one class present in {true_col} "
                f"(n={len(df_valid)}) so AUROC is undefined."
            )
            continue
        groups.append(group)
        point_ests[group], boot_aucs[group] = bootstrap_auroc(
            df_group, score_col, true_col, cutoff=cutoff, n_boot=n_boot, seed=seed,
        )

    per_group_df = pd.DataFrame([
        {
            group_col: group,
            'n': (df[df[group_col] == group][[score_col, true_col]].dropna()).shape[0],
            'auc': point_ests[group],
            'ci_lo': np.percentile(boot_aucs[group], 2.5),
            'ci_hi': np.percentile(boot_aucs[group], 97.5),
        }
        for group in groups
    ])

    pairwise_rows = []
    for group_1, group_2 in itertools.combinations(groups, 2):
        diffs = boot_aucs[group_1] - boot_aucs[group_2]
        p_value = min(2 * min((diffs > 0).mean(), (diffs < 0).mean()), 1.0)
        pairwise_rows.append({
            'group_1': group_1,
            'group_2': group_2,
            'auc_diff': diffs.mean(),
            'ci_lo': np.percentile(diffs, 2.5),
            'ci_hi': np.percentile(diffs, 97.5),
            'p_value': p_value,
        })
    pairwise_df = pd.DataFrame(pairwise_rows)
    if len(pairwise_df):
        pairwise_df['p_value_fdr_bh'] = multipletests(pairwise_df['p_value'], method='fdr_bh')[1]

    return per_group_df, pairwise_df


def bootstrap_auroc_comparison_multi_score(df, score_cols, true_col, cutoff=None, n_boot=2000, seed=0):
    """Bootstrap AUROC for multiple score columns predicting the same `true_col`, and
    test all pairwise differences.

    Unlike `bootstrap_auroc_comparison` (which splits rows into independent groups),
    this compares different scoring metrics computed on the same rows. Each bootstrap
    resample uses the same row indices across all `score_cols`, since the metrics are
    correlated (paired bootstrap).

    A score column can be sign-flipped by the caller before passing it in (e.g. `-df['LFC']`)
    if lower values of that metric indicate the positive class.

    See `bootstrap_auroc` for `true_col`/`cutoff` semantics.

    Returns (per_score_df, pairwise_df):
      per_score_df: one row per score column with columns
        ['score_col', 'n', 'auc', 'ci_lo', 'ci_hi']
      pairwise_df: one row per score column pair with columns
        ['score_col_1', 'score_col_2', 'auc_diff', 'ci_lo', 'ci_hi', 'p_value', 'p_value_fdr_bh']
        (p_value_fdr_bh is the Benjamini-Hochberg FDR-corrected p-value across all pairs)
    """
    rng = np.random.default_rng(seed)

    df_valid = df[score_cols + [true_col]].dropna()
    y_true = df_valid[true_col].values
    if cutoff is not None:
        y_true = y_true > cutoff
    n = len(df_valid)

    if len(np.unique(y_true)) < 2:
        raise ValueError(f"Only one class present in {true_col}; AUROC is undefined.")

    point_ests = {}
    boot_aucs = {}
    for score_col in score_cols:
        y_score = df_valid[score_col].values
        point_ests[score_col] = roc_auc_score(y_true, y_score)

        aucs = np.empty(n_boot)
        for i in range(n_boot):
            idx = rng.integers(0, n, n)
            y_true_bs = y_true[idx]
            # resample again if a bootstrap draw has only one class (AUROC undefined)
            while len(np.unique(y_true_bs)) < 2:
                idx = rng.integers(0, n, n)
                y_true_bs = y_true[idx]
            aucs[i] = roc_auc_score(y_true_bs, y_score[idx])
        boot_aucs[score_col] = aucs

    per_score_df = pd.DataFrame([
        {
            'score_col': score_col,
            'n': n,
            'auc': point_ests[score_col],
            'ci_lo': np.percentile(boot_aucs[score_col], 2.5),
            'ci_hi': np.percentile(boot_aucs[score_col], 97.5),
        }
        for score_col in score_cols
    ])

    pairwise_rows = []
    for score_col_1, score_col_2 in itertools.combinations(score_cols, 2):
        diffs = boot_aucs[score_col_1] - boot_aucs[score_col_2]
        p_value = min(2 * min((diffs > 0).mean(), (diffs < 0).mean()), 1.0)
        pairwise_rows.append({
            'score_col_1': score_col_1,
            'score_col_2': score_col_2,
            'auc_diff': diffs.mean(),
            'ci_lo': np.percentile(diffs, 2.5),
            'ci_hi': np.percentile(diffs, 97.5),
            'p_value': p_value,
        })
    pairwise_df = pd.DataFrame(pairwise_rows)
    if len(pairwise_df):
        pairwise_df['p_value_fdr_bh'] = multipletests(pairwise_df['p_value'], method='fdr_bh')[1]

    return per_score_df, pairwise_df


# --------------------------------------------------------------------------
# DGE Volcano plot (minimal, no decoupler dependency)
# --------------------------------------------------------------------------
def volcano_plot(results_df, title, out_path, top=10,
                 lfc_col='logFC', fdr_col='FDR', LFC_threshold=0.5, FDR_threshold=0.05):
    fig, ax = plt.subplots(figsize=(3.5, 3.5))

    log10fdr = -np.log10(results_df[fdr_col].clip(lower=1e-300))
    lfc = results_df[lfc_col]
    sig = results_df[fdr_col] < FDR_threshold
    up   = sig & (lfc > 0)
    down = sig & (lfc < 0)

    ax.scatter(lfc[~sig], log10fdr[~sig], s=4, alpha=0.4, color='grey', linewidths=0)
    ax.scatter(lfc[up],   log10fdr[up],   s=6, alpha=0.7, color='steelblue', linewidths=0)
    ax.scatter(lfc[down], log10fdr[down], s=6, alpha=0.7, color='firebrick',  linewidths=0)

    # Label top up- and down-regulated genes by FDR, restricted to genes passing both cutoffs
    sig_dge = results_df[(results_df[fdr_col] < FDR_threshold) & (results_df[lfc_col].abs() > LFC_threshold)]
    top_genes = pd.concat([
        sig_dge[sig_dge[lfc_col] > 0].nsmallest(top, fdr_col),
        sig_dge[sig_dge[lfc_col] < 0].nsmallest(top, fdr_col),
    ]).index
    for gene in top_genes:
        ax.annotate(gene, xy=(lfc[gene], log10fdr[gene]),
                    fontsize=5, ha='center', va='bottom')

    ax.axhline(-np.log10(FDR_threshold), color='black', linestyle='--', linewidth=0.5)
    ax.axvline(-LFC_threshold, color='black', linestyle='--', linewidth=0.5)
    ax.axvline(LFC_threshold, color='black', linestyle='--', linewidth=0.5)
    ax.set_xlabel('log2 Fold Change')
    ax.set_ylabel('-log10(FDR)')
    ax.set_title(title, fontsize=8)
    plt.tight_layout()
    plt.savefig(out_path)
    plt.close()
