import warnings
import os
import numpy as np
import pandas as pd
import phate
import scanpy as sc
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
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
