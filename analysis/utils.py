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
