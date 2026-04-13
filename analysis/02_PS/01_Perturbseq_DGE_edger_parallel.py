import os
os.environ['R_HOME'] = '/mnt/disks/ops1/sc_env_edger/lib/R'

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import scanpy as sc
import anndata as ad
import scipy.sparse
from glob import glob
from tqdm import tqdm
from multiprocessing import Pool

# rpy2 is NOT imported at module level — each worker initializes its own R
# session after forking, avoiding fork-safety issues with the R runtime.

gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')

PS_data_dir = '/mnt/disks/ops1/hela-gi/PerturbSeq'
figures_dir = os.path.join(gitdir, 'figures/DGE_volcano')

os.makedirs(figures_dir, exist_ok=True)

# --------------------------------------------------------------------------
# Load control cells
# --------------------------------------------------------------------------
controls = [f.split('/')[-1].split('.')[1] for f in glob(
    os.path.join(PS_data_dir, 'per_perturbation/cells/target.INTERGENIC_CONTROL-*.h5ad'))]
# we will not use nontargeting and olfactory receptor controls for DGE
nt_controls = [f.split('/')[-1].split('.')[1] for f in glob(
    os.path.join(PS_data_dir, 'per_perturbation/cells/target.NONTARGETING_CONTROL-*.h5ad'))]
or_controls = [f.split('/')[-1].split('.')[1] for f in glob(
    os.path.join(PS_data_dir, 'per_perturbation/cells/target.OR*-v1.h5ad'))]

samples = [f.split('/')[-1].split('.')[1] for f in sorted(glob(
     os.path.join(PS_data_dir, 'per_perturbation/cells/target.*.h5ad')))]
samples = [s for s in samples if s not in controls + nt_controls + or_controls]

## can subsample controls to use less memory
# rng = np.random.default_rng(seed=0)
# n_control_constructs = 20
# controls = [str(x) for x in rng.choice(controls, n_control_constructs, replace=False)]

adata_ctrl_list = []
for target in tqdm(controls, desc='loading controls'):
    adata_ctrl_list.append(sc.read_h5ad( os.path.join(PS_data_dir, f'per_perturbation/cells/target.{target}.h5ad')))
adata_ctrl = ad.concat(adata_ctrl_list)
adata_ctrl.obs['target'] = 'CONTROL'


# --------------------------------------------------------------------------
# Worker initializer — called once per worker after fork
# --------------------------------------------------------------------------
def _init_worker():
    """Initialize edgeR in this worker's fresh R session."""
    from rpy2.robjects.packages import importr
    importr('edgeR')


# --------------------------------------------------------------------------
# Pseudobulk aggregation
# --------------------------------------------------------------------------
def pseudobulk_aggregate(adata, sample_col='construct_id', layer='counts', min_cells=10):
    """
    Aggregate single cells to pseudobulk samples by summing raw counts
    within each unique value of sample_col (e.g. guide RNA construct).
    Returns:
        counts_matrix : ndarray (genes × pseudobulk_samples), int
        meta_df       : DataFrame with columns [sample_id, target, n_cells]
    """
    X = adata.layers[layer]
    if scipy.sparse.issparse(X):
        X = X.toarray()
    else:
        X = np.asarray(X, dtype=float)

    obs = adata.obs

    counts_list = []
    meta_list = []
    for s in obs[sample_col].unique():
        mask = obs[sample_col] == s
        n_cells = mask.sum()
        if n_cells < min_cells:
            continue
        counts_list.append(X[mask].sum(axis=0))
        meta_list.append({
            'sample_id': s,
            'target': obs.loc[mask, 'target'].iloc[0],
            'n_cells': int(n_cells),
        })

    if not counts_list:
        return None, None

    counts_matrix = np.vstack(counts_list).T.astype(int)   # genes × samples
    meta_df = pd.DataFrame(meta_list).reset_index(drop=True)
    return counts_matrix, meta_df


# --------------------------------------------------------------------------
# edgeR quasi-likelihood DGE via rpy2
# --------------------------------------------------------------------------
def run_edger_qlf(counts_matrix, meta_df, target_name, gene_names):
    """
    Run edgeR glmQLFTest comparing target_name vs CONTROL on pseudobulk data.

    Parameters
    ----------
    counts_matrix : ndarray (genes × samples)
    meta_df       : DataFrame with 'target' column
    target_name   : str, the perturbation being tested
    gene_names    : array-like of gene names

    Returns
    -------
    DataFrame with columns: logFC, logCPM, F, PValue, FDR
    """
    import rpy2.robjects as ro   # local import — safe after worker init

    condition = meta_df['target'].astype(str).tolist()
    genes = list(gene_names)
    n_genes, n_samples = counts_matrix.shape

    # Push count matrix into R (column-major, genes as rows)
    ro.globalenv['counts_flat'] = ro.IntVector(counts_matrix.flatten(order='F'))
    ro.globalenv['n_genes'] = ro.IntVector([n_genes])
    ro.globalenv['n_samples'] = ro.IntVector([n_samples])
    ro.globalenv['gene_names'] = ro.StrVector(genes)
    ro.globalenv['condition'] = ro.StrVector(condition)
    ro.globalenv['target_name'] = ro.StrVector([target_name])

    ro.r('''
    suppressWarnings(suppressMessages({
        counts_mat <- matrix(counts_flat, nrow=n_genes, ncol=n_samples)
        rownames(counts_mat) <- gene_names

        y <- DGEList(counts=counts_mat, group=condition)

        # Filter lowly expressed genes
        keep <- filterByExpr(y)
        y <- y[keep, , keep.lib.sizes=FALSE]

        # TMM normalization
        y <- calcNormFactors(y)

        # Design: ~ 0 + condition (no intercept, one coef per group)
        cond_factor <- factor(condition)
        design <- model.matrix(~ 0 + cond_factor)
        colnames(design) <- levels(cond_factor)

        # Dispersion estimation
        y <- estimateDisp(y, design, robust=TRUE)

        # Quasi-likelihood fit
        fit <- glmQLFit(y, design, robust=TRUE)

        # Contrast: target - CONTROL
        contrast_vec <- setNames(
            numeric(ncol(design)),
            colnames(design)
        )
        contrast_vec[target_name] <- 1
        contrast_vec["CONTROL"]   <- -1

        qlf <- glmQLFTest(fit, contrast=contrast_vec)
        result <- as.data.frame(topTags(qlf, n=Inf, sort.by="none"))
        result_rownames <- rownames(result)
    }))
    ''')

    colnames = list(ro.r('colnames(result)'))
    rnames = list(ro.globalenv['result_rownames'])
    rows = {col: list(ro.r(f'result[["{col}"]]')) for col in colnames}
    df = pd.DataFrame(rows, index=rnames)
    return df


# --------------------------------------------------------------------------
# Volcano plot (minimal, no decoupler dependency)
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


# --------------------------------------------------------------------------
# Main DGE function
# --------------------------------------------------------------------------
SKIP_TARGETS = {'SEPHS2_SEPHS1', 'TLN1', 'TRAPPC6B_TRAPPC6A'}

def run_DGE(target, overwrite=False, min_cells=10):
    out_path =  os.path.join(PS_data_dir, f'per_perturbation/DGE/{target}.csv')

    if not overwrite and os.path.exists(out_path) and os.path.exists(os.path.join(figures_dir, f'{target}.pdf')):
        return None
    if target in SKIP_TARGETS:
        return None

    adata_target = sc.read_h5ad( os.path.join(PS_data_dir, f'per_perturbation/cells/target.{target}.h5ad'))
    adata = ad.concat([adata_target, adata_ctrl])

    # Drop genes with any NaN in counts
    X = adata.layers['counts']
    if scipy.sparse.issparse(X):
        X = X.toarray()
    adata = adata[:, ~np.isnan(X).any(axis=0)]

    # Pseudobulk: aggregate cells by guide RNA construct
    counts_matrix, meta_df = pseudobulk_aggregate(
        adata, sample_col='construct_id', layer='counts', min_cells=min_cells)

    if counts_matrix is None:
        print(f'  {target}: no pseudobulk samples after min_cells filter')
        return None

    n_treat = (meta_df['target'] == target).sum()
    if n_treat < 2:
        print(f'  {target}: only {n_treat} guide RNA pseudobulk(s), skipping')
        return None

    try:
        results_df = run_edger_qlf(counts_matrix, meta_df, target, adata.var_names)
    except Exception as e:
        print(f'  {target}: edgeR error — {e}')
        return None

    results_df.to_csv(out_path)

    volcano_plot(
        results_df, title=f'{target} vs ctrl',
        out_path=os.path.join(figures_dir, f'{target}.pdf'),
    )

    return None

# --------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------
if __name__ == '__main__':
    n_workers = int(os.cpu_count()/2)
    print(f'Running DGE for {len(samples)} perturbations across {n_workers} workers')

    with Pool(n_workers, initializer=_init_worker) as pool:
        list(tqdm(
            pool.imap_unordered(run_DGE, samples),
            total=len(samples),
            desc='perturbations',
        ))
