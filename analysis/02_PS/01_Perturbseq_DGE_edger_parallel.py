"""
edgeR pseudobulk DGE (target vs pooled INTERGENIC controls) for every perturbation, on dual-guide
cells only (see analysis/ps_config.py).

Run with the sc_env_edger interpreter:
    /mnt/disks/ops1/sc_env_edger/bin/python3 analysis/02_PS/01_Perturbseq_DGE_edger_parallel.py \
        [--workers 8 | --sequential] [--targets T1 T2 ... | --targets-file F] [--overwrite]

Outputs: {ps_config.DGE_DIR}/<TARGET>.csv, figures/DGE_volcano/<TARGET>.pdf, logs/dge_status.tsv.

Design notes
- The control pseudobulk (genes x 100 intergenic constructs) is aggregated once in the parent and
  cached; workers only ever load their own target file (<= 560 MB) instead of a 14 GB control AnnData.
- Workers are started with the 'spawn' context. A fork Pool whose workers initialise the embedded R
  interpreter deadlocked (all workers asleep at 0% CPU) on 2026-09-08; spawn gives each worker a fresh
  interpreter. BLAS is pinned to one thread for the same reason.
"""
import os

for _var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_var, '1')
os.environ['R_HOME'] = '/mnt/disks/ops1/sc_env_edger/lib/R'

import argparse
import multiprocessing as mp
import sys
from functools import partial

import numpy as np
import pandas as pd
import scipy.sparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
from tqdm import tqdm

GITDIR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, GITDIR)
from analysis import ps_config  # noqa: E402

DGE_DIR = ps_config.DGE_DIR
FIGURES_DIR = os.path.join(GITDIR, 'figures', 'DGE_volcano')
LOG_DIR = os.path.join(GITDIR, 'logs')
CTRL_CACHE = os.path.join(DGE_DIR, '_control_pseudobulk.npz')

SKIP_TARGETS = {'SEPHS2_SEPHS1', 'TLN1', 'TRAPPC6B_TRAPPC6A'}

# populated per worker by _init_worker
_CTRL = {}


# --------------------------------------------------------------------------
# Pseudobulk aggregation
# --------------------------------------------------------------------------
def pseudobulk_aggregate(adata, sample_col='construct_id', layer='counts', min_cells=10):
    """
    Sum raw counts within each unique value of sample_col (e.g. guide RNA construct).
    Returns:
        counts_matrix : ndarray (genes x pseudobulk_samples), float (NaN genes dropped by caller)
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
        mask = (obs[sample_col] == s).to_numpy()
        n_cells = int(mask.sum())
        if n_cells < min_cells:
            continue
        counts_list.append(X[mask].sum(axis=0))
        meta_list.append({
            'sample_id': s,
            'target': obs.loc[mask, 'target'].iloc[0],
            'n_cells': n_cells,
        })

    if not counts_list:
        return None, None

    counts_matrix = np.vstack(counts_list).T   # genes x samples
    meta_df = pd.DataFrame(meta_list).reset_index(drop=True)
    return counts_matrix, meta_df


# --------------------------------------------------------------------------
# edgeR quasi-likelihood DGE via rpy2
# --------------------------------------------------------------------------
def run_edger_qlf(counts_matrix, meta_df, target_name, gene_names):
    """
    edgeR glmQLFTest comparing target_name vs CONTROL on pseudobulk counts (genes x samples).
    Returns DataFrame with columns: logFC, logCPM, F, PValue, FDR
    """
    import rpy2.robjects as ro   # local import — safe after worker init

    condition = meta_df['target'].astype(str).tolist()
    genes = list(gene_names)
    n_genes, n_samples = counts_matrix.shape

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

        keep <- filterByExpr(y)
        y <- y[keep, , keep.lib.sizes=FALSE]

        y <- calcNormFactors(y)

        cond_factor <- factor(condition)
        design <- model.matrix(~ 0 + cond_factor)
        colnames(design) <- levels(cond_factor)

        y <- estimateDisp(y, design, robust=TRUE)
        fit <- glmQLFit(y, design, robust=TRUE)

        contrast_vec <- setNames(numeric(ncol(design)), colnames(design))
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
    return pd.DataFrame(rows, index=rnames)


# --------------------------------------------------------------------------
# Volcano plot
# --------------------------------------------------------------------------
def volcano_plot(results_df, title, out_path, top=10,
                 lfc_col='logFC', fdr_col='FDR', LFC_threshold=0.5, FDR_threshold=0.05):
    fig, ax = plt.subplots(figsize=(3.5, 3.5))

    log10fdr = -np.log10(results_df[fdr_col].clip(lower=1e-300))
    lfc = results_df[lfc_col]
    sig = results_df[fdr_col] < FDR_threshold
    up = sig & (lfc > 0)
    down = sig & (lfc < 0)

    ax.scatter(lfc[~sig], log10fdr[~sig], s=4, alpha=0.4, color='grey', linewidths=0)
    ax.scatter(lfc[up], log10fdr[up], s=6, alpha=0.7, color='steelblue', linewidths=0)
    ax.scatter(lfc[down], log10fdr[down], s=6, alpha=0.7, color='firebrick', linewidths=0)

    sig_dge = results_df[(results_df[fdr_col] < FDR_threshold) & (results_df[lfc_col].abs() > LFC_threshold)]
    top_genes = pd.concat([
        sig_dge[sig_dge[lfc_col] > 0].nsmallest(top, fdr_col),
        sig_dge[sig_dge[lfc_col] < 0].nsmallest(top, fdr_col),
    ]).index
    for gene in top_genes:
        ax.annotate(gene, xy=(lfc[gene], log10fdr[gene]), fontsize=5, ha='center', va='bottom')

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
# Control pseudobulk (parent process, cached)
# --------------------------------------------------------------------------
def build_control_pseudobulk(cache_path, min_cells=10):
    # Gene sets differ slightly between files; like ad.concat's default inner join in the original
    # script, keep only genes present in every control (and later intersect with each target).
    counts_blocks, nan_blocks, meta_blocks = [], [], []
    controls = ps_config.list_targets('intergenic')
    for ctrl in tqdm(controls, desc='control pseudobulk'):
        adata = ps_config.load_cells(ctrl)
        X = adata.layers['counts']
        X = X.toarray() if scipy.sparse.issparse(X) else np.asarray(X, dtype=float)
        nan_blocks.append(pd.Series(np.isnan(X).any(axis=0), index=adata.var_names))
        adata.obs['target'] = 'CONTROL'
        counts, meta = pseudobulk_aggregate(adata, min_cells=min_cells)
        if counts is None:
            continue
        counts_blocks.append(pd.DataFrame(counts, index=adata.var_names, columns=meta['sample_id']))
        meta_blocks.append(meta)
        del adata, X

    counts_df = pd.concat(counts_blocks, axis=1, join='inner')
    nan_any = pd.concat(nan_blocks, axis=1, join='inner').any(axis=1).loc[counts_df.index]
    meta_df = pd.concat(meta_blocks, ignore_index=True)
    np.savez(
        cache_path,
        counts=counts_df.to_numpy(),
        sample_id=np.asarray(meta_df['sample_id'], dtype=str),
        n_cells=meta_df['n_cells'].to_numpy(),
        nan_any=nan_any.to_numpy(),
        gene_names=np.asarray(counts_df.index, dtype=str),
    )
    print(f'control pseudobulk: {len(meta_df)} constructs, {int(meta_df.n_cells.sum())} cells, '
          f'{len(counts_df)} genes shared by all controls -> {cache_path}')


def _init_worker(cache_path):
    data = np.load(cache_path, allow_pickle=False)
    _CTRL['counts'] = data['counts']
    _CTRL['nan_any'] = data['nan_any']
    _CTRL['gene_names'] = data['gene_names']
    _CTRL['meta'] = pd.DataFrame({
        'sample_id': data['sample_id'],
        'target': 'CONTROL',
        'n_cells': data['n_cells'],
    })
    from rpy2.robjects.packages import importr
    importr('edgeR')


# --------------------------------------------------------------------------
# Per-target DGE
# --------------------------------------------------------------------------
def run_DGE(target, overwrite=False, min_cells=10):
    out_csv = os.path.join(DGE_DIR, f'{target}.csv')
    out_pdf = os.path.join(FIGURES_DIR, f'{target}.pdf')
    if target in SKIP_TARGETS:
        return f'{target}\tskipped\tin SKIP_TARGETS'
    if not overwrite and os.path.exists(out_csv) and os.path.exists(out_pdf):
        return f'{target}\tskipped\toutputs exist'

    adata = ps_config.load_cells(target)
    if adata.n_obs == 0:
        return f'{target}\tskipped\tno dual-guide cells'

    X = adata.layers['counts']
    X = X.toarray() if scipy.sparse.issparse(X) else np.asarray(X, dtype=float)
    nan_target = pd.Series(np.isnan(X).any(axis=0), index=adata.var_names)
    del X

    target_counts, target_meta = pseudobulk_aggregate(adata, min_cells=min_cells)
    if target_counts is None:
        return f'{target}\tskipped\tno construct with >= {min_cells} dual-guide cells'
    n_treat = len(target_meta)
    if n_treat < 2:
        return f'{target}\tskipped\tonly {n_treat} pseudobulk construct'

    # genes present in the target and in every control (== ad.concat inner join), minus NaN genes
    ctrl_genes = _CTRL['gene_names']
    common = ctrl_genes[np.isin(ctrl_genes, adata.var_names)]
    target_df = pd.DataFrame(target_counts, index=adata.var_names).loc[common]
    ctrl_df = pd.DataFrame(_CTRL['counts'], index=ctrl_genes).loc[common]
    nan_ctrl = pd.Series(_CTRL['nan_any'], index=ctrl_genes).loc[common]
    keep = ~(nan_target.loc[common].to_numpy() | nan_ctrl.to_numpy())

    counts = np.hstack([target_df.to_numpy(), ctrl_df.to_numpy()])[keep]
    counts = np.rint(counts).astype(np.int64)
    meta_df = pd.concat([target_meta, _CTRL['meta']], ignore_index=True)
    gene_names = common[keep]

    try:
        results_df = run_edger_qlf(counts, meta_df, target, gene_names)
    except Exception as e:   # noqa: BLE001 — report and keep the pool going
        return f'{target}\terror\t{type(e).__name__}: {e}'

    results_df.to_csv(out_csv)
    volcano_plot(results_df, title=f'{target} vs ctrl', out_path=out_pdf)
    return f'{target}\tok\t{n_treat} pseudobulks, {int(target_meta.n_cells.sum())} cells'


# --------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--targets', nargs='*', help='explicit target list (default: all perturbations)')
    ap.add_argument('--targets-file', help='file with one target per line')
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--sequential', action='store_true', help='single process, single R session')
    ap.add_argument('--overwrite', action='store_true')
    ap.add_argument('--rebuild-control-cache', action='store_true')
    ap.add_argument('--min-cells', type=int, default=10)
    args = ap.parse_args()

    for d in (DGE_DIR, FIGURES_DIR, LOG_DIR):
        os.makedirs(d, exist_ok=True)

    if args.rebuild_control_cache or not os.path.exists(CTRL_CACHE):
        build_control_pseudobulk(CTRL_CACHE, min_cells=args.min_cells)

    if args.targets:
        targets = list(args.targets)
    elif args.targets_file:
        with open(args.targets_file) as fh:
            targets = [line.strip() for line in fh if line.strip()]
    else:
        targets = ps_config.list_targets('perturbations')
    targets = [t for t in targets if t not in SKIP_TARGETS]

    job = partial(run_DGE, overwrite=args.overwrite, min_cells=args.min_cells)
    mode = 'sequential' if args.sequential else f'{args.workers} spawn workers'
    print(f'DGE for {len(targets)} targets ({mode}); outputs -> {DGE_DIR}')

    status_path = os.path.join(LOG_DIR, 'dge_status.tsv')
    skipped_path = os.path.join(LOG_DIR, 'dge_skipped.tsv')
    with open(status_path, 'a') as status_fh, open(skipped_path, 'a') as skipped_fh:
        def record(line):
            status_fh.write(line + '\n')
            status_fh.flush()
            if '\tok\t' not in line and 'outputs exist' not in line:
                skipped_fh.write(line + '\n')
                skipped_fh.flush()

        if args.sequential:
            _init_worker(CTRL_CACHE)
            for target in tqdm(targets, desc='perturbations'):
                record(job(target))
        else:
            ctx = mp.get_context('spawn')
            with ctx.Pool(args.workers, initializer=_init_worker, initargs=(CTRL_CACHE,)) as pool:
                for line in tqdm(pool.imap_unordered(job, targets), total=len(targets), desc='perturbations'):
                    record(line)

    print(f'status -> {status_path}; skipped/errors -> {skipped_path}')


if __name__ == '__main__':
    main()
