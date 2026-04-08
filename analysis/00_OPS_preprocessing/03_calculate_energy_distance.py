import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import anndata as ad
import os
from glob import glob
from sklearn.decomposition import PCA
from tqdm import tqdm

import IPython.display
from matplotlib_inline.backend_inline import set_matplotlib_formats
IPython.display.set_matplotlib_formats = set_matplotlib_formats

sc.set_figure_params(figsize=(5,5))

# set path to top level of git directory
gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
os.chdir(gitdir)

import scperturb


"""
some notes on our implementation here...
- given the heterogeneity distributions of quantified microscopy features, features are are uniformly z-scored vs cutting controls
- for a more direct comparison to OPS, we will use normalized GEX counts that have been z-scored against cutting controls for the Perturb-seq analysis

"""

print('loading design file')
# load design file
# reformat some values in design dataframe to match IDs from 10X feature reference
df_design = pd.read_csv('datasets/BK_HeLa_enrichment_counts_filt.20241023-135444.csv')
df_design['construct_id'] = df_design['target'].astype(str) + '_v' + df_design['target_version'].astype(str)
if not df_design['construct_id'].is_unique:
    # add another indexer to force all IDs to be unique
    df_design['construct_id'] = df_design['construct_id'] + '_' + (df_design.groupby('target').cumcount()+1).astype(str)

control_categories = ['NONTARGETING_CONTROL','INTERGENIC_CONTROL','OR_CONTROL']
df_design.loc[df_design['category'].isin(control_categories), 'target'] = \
    df_design.loc[df_design['category'].isin(control_categories), 'target'] + "-v" +\
        df_design.loc[df_design['category'].isin(control_categories), 'target_version'].astype(int).astype(str)
        
        
# we'll use the same 4-construct pseudo-control-genes as the OPS dataset, so let's get those
df_ops_constructs = pd.read_table(
    'brieflow_output/aggregate/tsvs/CeCl-all_ChCo-DAPI_Ki-67_COXIV_Caspase-3_WGA_aTubulin_Vimentin_gH2AX_Phalloidin__features_constructs.tsv', 
    usecols=[x for x in range(0,3)])
# now we can use barcode to map gene IDs
barcode_to_gene_dict = df_ops_constructs.set_index(['cell_barcode_0'])['gene_symbol_0'].to_dict()

# now map from ops labels
df_design['OPS_gene'] = df_design['iBAR_2'].map(barcode_to_gene_dict)
## and finally, we can use this dict to map perturb-seq construct id to genes with control pseudogenes
map_construct_to_gene = df_design.set_index('construct_id')['OPS_gene'].to_dict()

## should take ~3 minutes to load
## you'll want ~500 GB of RAM
print('loading OPS data')
df = pd.read_parquet(
    '/mnt/disks/ops1/hela-gi/brieflow_output/aggregate/parquets/CeCl-all_ChCo-DAPI_Ki-67_COXIV_Caspase-3_WGA_aTubulin_Vimentin_gH2AX_Phalloidin__features_singlecell.parquet'
)

print('formatting as anndata')
# convert to anndata object
# another ~4 min
feature_start = df.columns.to_list().index('nucleus_DAPI_int') # name of the first feature column
adata = ad.AnnData(df.iloc[:,feature_start:], 
                   obs=df.iloc[:,:feature_start], 
                   var=df.columns[feature_start:].to_frame(name='feature'))
del df # free up memory

# drop duplicates
non_duplicated_mask = ~adata.obs.index.duplicated(keep='first')
adata = adata[non_duplicated_mask, :].copy()

adata.obs['target'] = adata.obs['gene_symbol_0']

# overwrite 'target' from 'contstruct_id' to make pseudogene controls (OR, intergenic, and nontargeting control)
adata.obs['target'] = adata.obs['cell_barcode_0'].map(barcode_to_gene_dict)

# # downsample
# def equal_downsampling(adata, obs_key, N=None):
#     """
#     downsample all perturbations to a fixed number of cells
#     drop perturbations with fewer than N cells
#     for sampling-invariant stats and computational efficiency
#     """

#     counts = adata.obs[obs_key].value_counts()
#     if N is not None:
#         groups = counts.index[counts>=N]  # ignore groups with less than N cells to begin with
#     else:
#         groups=counts.index
#     # downsample such that every group has N cells after downsampling.
#     indices = [np.random.choice(adata.obs_names[adata.obs[obs_key]==group], size=N, replace=False) for group in groups]
#     selection = np.hstack(np.array(indices))
#     return adata[selection].copy()

# print('downsample cells')
# adata = equal_downsampling(adata, obs_key='target', N=200)

# finally, give our intergenic controls one name for a single normalization pool
adata.obs.loc[adata.obs['target'].str.startswith('nontargeting_intergenic_'), 'target'] = 'CONTROL'
adata.obs.value_counts('target').reset_index().rename(columns={"count":"n_cells"})

print('clip z-scores and drop nans')
# clip z-scores
adata.X = adata.X.clip(-5,5)
# drop columns with any nans
adata = adata[:,~np.isnan(adata.X).any(axis=0)]

# PCA - either batched or fit on subset before transforming all
pca_comp = 50
n_cells_estimate = 100_000

if len(adata)>n_cells_estimate:
    print('fitting PCA')
    sample_indices = np.random.choice(range(len(adata)), size=n_cells_estimate, replace=False)
    sample = adata.X[sample_indices]
    pca_estimate = PCA(n_components=pca_comp).fit(sample) # ~4 min to estimate PCA from 100k cells

    print('performing PCA transformation')
    adata.obsm['X_pca'] = PCA(n_components=pca_comp).fit_transform(adata.X)
else:
    print('performing batch pca')
    sc.tl.pca(adata, n_comps=pca_comp, chunked=True)
    
# calculate e-distances from controls
print('calculating e-distances from controls')
dist_df = scperturb.edist_to_control(adata, obs_key='target', control='CONTROL', obsm_key='X_pca', dist='sqeuclidean')
dist_df.to_csv('/mnt/disks/ops1/hela-gi/datasets/OPS_edist_from_control.csv')

###############################################################################################################
## if we haven't failed yet, move on to try and do the same for Perturb-seq
print('loading Perturb-seq data')
files = sorted(glob('PerturbSeq/per_perturbation/cells/target.*.h5ad'))
adata = ad.concat([sc.read_h5ad(f) for f in files])

# overwrite 'target' from 'contstruct_id' to make pseudogene controls (OR, intergenic, and nontargeting control)
print('formatting anndata')
adata.obs['target'] = adata.obs['construct_id'].map(map_construct_to_gene)

## downsample
# print('downsampling')
# adata = equal_downsampling(adata, obs_key='target', N=100)

# manually combine controls
# now rename all intergenics to serve as a single control reference
adata.obs['target'] = adata.obs['target'].astype(str) # sometimes there's an error if it's been stored categorically
adata.obs.loc[adata.obs.query("target.str.contains('nontargeting_intergenic_')").index, 'target'] = 'CONTROL'
adata.obs_names_make_unique()

# drop any column with nan values
adata = adata[:,~np.isnan(adata.X).any(axis=0)]

# PCA - fit on subset, then transform complete dataset
pca_comp = 50
print('performing PCA')
sc.tl.pca(adata, n_comps=pca_comp, chunked=True)

# calculate e-distances from controls
dist_df = scperturb.edist_to_control(adata, obs_key='target', control='CONTROL', obsm_key='X_pca', dist='sqeuclidean')
dist_df.to_csv('/mnt/disks/ops1/hela-gi/datasets/Perturbseq_edist_from_control.csv')
