import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import anndata as ad
import os
from glob import glob
from natsort import natsorted
import scipy.stats
from tqdm import tqdm
import phate

import decoupler as dc
from pydeseq2.dds import DeseqDataSet, DefaultInference
from pydeseq2.ds import DeseqStats
import gseapy as gp
import hotspot

from multiprocessing import Pool

import IPython.display
from matplotlib_inline.backend_inline import set_matplotlib_formats
IPython.display.set_matplotlib_formats = set_matplotlib_formats


# set path to top level of git directory
gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
os.chdir(gitdir)

# search for controls
controls = [f.split('/')[-1].split('.')[1] for f in glob(
    f'PerturbSeq/per_perturbation/cells/target.INTERGENIC_CONTROL-*.h5ad')]

# search for samples
samples = [f.split('/')[-1].split('.')[1] for f in sorted(glob(
    f'PerturbSeq/per_perturbation/cells/target.*.h5ad'))]
samples = [s for s in samples if not s in controls]

# subset controls and format dataset
rng = np.random.default_rng(seed=0)
n_control_constructs = 20
controls = [str(x) for x in list(rng.choice(controls, n_control_constructs, replace=False))]
for target in tqdm(controls, desc='loading controls'):
    if target == controls[0]:
        adata_ctrl = sc.read_h5ad(f'PerturbSeq/per_perturbation/cells/target.{target}.h5ad')
    else:
        adata_ctrl = ad.concat([
            adata_ctrl, 
            sc.read_h5ad(f'PerturbSeq/per_perturbation/cells/target.{target}.h5ad')
        ])
adata_ctrl.X = adata_ctrl.layers['counts'].todense()
adata_ctrl.obs['target'] = adata_ctrl.obs['target'].cat.add_categories('CONTROL')
adata_ctrl.obs['target'] = 'CONTROL'


def run_DGE(target, overwrite = False):
    
    
    if (not overwrite) & os.path.exists(f'PerturbSeq/per_perturbation/DGE/{target}.csv'):
        print(f'target {target} already completed')
        return None
    elif target in ['SEPHS2_SEPHS1','TLN1','TRAPPC6B_TRAPPC6A']: # problem with a couple samples...
        return None
    else:
        print(f"processing {target}")
    adata_target = sc.read_h5ad(f'PerturbSeq/per_perturbation/cells/target.{target}.h5ad')
    adata_target.X = adata_target.layers['counts'].todense()
    
    adata = ad.concat([adata_target, adata_ctrl])
    # drop any column with nan values
    adata = adata[:,~np.isnan(adata.X).any(axis=0)]
    
    # set up DGE
    inference = DefaultInference(n_cpus=os.cpu_count())
    dds = DeseqDataSet(
        adata=adata,
        design_factors=["target"],
        refit_cooks=True,
        inference=inference,
    )
    # Compute LFCs
    dds.deseq2()
    # Extract contrast between conditions
    stat_res = DeseqStats(
        dds, contrast=["target", target, "CONTROL"], inference=inference,
        quiet=True)
    # Compute Wald test
    stat_res.summary()
    
    results_df = stat_res.results_df
    results_df.to_csv(f'PerturbSeq/per_perturbation/DGE/{target}.csv')
    
    dc.pl.volcano(results_df, x="log2FoldChange", y="pvalue", top=10, figsize=(3.5,3.5))
    plt.title(f"{target} vs ctrl")
    plt.savefig(f'figures/DGE_volcano/{target}.pdf')
    # plt.show()
    return None
    
    
    # # GSEA for upregulated
    # dges = list(results_df.query("log2FoldChange < -0.5").query("pvalue < 0.05").index)
    # enr_res = gp.enrichr(
    #     gene_list=dges,
    #     gene_sets=gene_sets,
    #     organism='Human',
    # )        
    # try:
    #     fig, ax = plt.subplots(figsize=(3,3)) 
    #     gp.barplot(enr_res.results, title=f'{target} - DOWN - GO terms', ax=ax)
    #     plt.grid()
    #     plt.show()
    # except:
    #     plt.close()

    # # GSEA for downregulated
    # dges = list(results_df.query("log2FoldChange > 0.5").query("pvalue < 0.05").index)
    # enr_res = gp.enrichr(
    #     gene_list=dges,
    #     gene_sets=gene_sets,
    #     organism='Human',
    # )        
    # try:
    #     fig, ax = plt.subplots(figsize=(3,3)) 
    #     gp.barplot(enr_res.results, title=f'{target} - UP - GO terms', ax=ax)
    #     plt.grid()
    #     plt.show()
    # except:
    #     plt.close()
        
for target in tqdm(samples, desc='perturbations'):
    run_DGE(target)
