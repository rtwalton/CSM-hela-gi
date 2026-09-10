import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    import seaborn as sns
    import scanpy as sc
    import anndata as ad
    import os
    from glob import glob
    from tqdm import tqdm

    sc.set_figure_params(figsize=(5, 5))

    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)

    rng = np.random.default_rng(seed=0)
    return ad, glob, mo, np, pd, plt, rng, sc, sns, tqdm


@app.cell
def _(mo):
    mo.md("""
    ## select a genetic interaction combo
    """)
    return


@app.cell
def _(pd):
    file_design = 'datasets/HeLa_combo_library_design.20240624-115737.csv'
    df_design = pd.read_csv(file_design, index_col=0)
    return (df_design,)


@app.cell
def _(df_design, mo):
    gAB_input = mo.ui.dropdown(
        options=sorted(df_design.query("GI_version == 'AB'").target.unique()),
        value='GSK3B_GSK3A',
        label='GI combination',
    )
    gAB_input
    return (gAB_input,)


@app.cell
def _(gAB_input, mo):
    n_control_constructs = mo.ui.number(
        start=1, stop=100, value=8, label='number of control constructs'
    )

    gAB = gAB_input.value
    gA, gB = gAB.split('_')

    n_control_constructs
    return gA, gAB, gB, n_control_constructs


@app.cell
def _(gA, gAB, gB, glob, n_control_constructs, rng):
    targets = [gAB, gA, gB]

    controls = [
        f.split('/')[-1].split('.')[1]
        for f in glob('/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells/target.INTERGENIC_CONTROL-*.h5ad')
    ]
    controls = [str(x) for x in rng.choice(controls, n_control_constructs.value, replace=False)]
    targets += controls
    targets
    return (targets,)


@app.cell
def _(ad, np, sc, targets, tqdm):
    for i, target in enumerate(tqdm(targets)):
        _a = sc.read_h5ad(f'/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells/target.{target}.h5ad')
        adata = _a if i == 0 else ad.concat([adata, _a])

    adata.obs['target'] = adata.obs['target'].cat.add_categories('CONTROL')
    adata.obs.loc[adata.obs.query("target.str.contains('CONTROL')").index, 'target'] = 'CONTROL'

    # drop any column with nan values
    adata = adata[:, ~np.isnan(adata.X).any(axis=0)]
    return (adata,)


@app.cell
def _(mo):
    mo.md("""
    ## dimensionality reduction (PCA on z-scored, cell-cycle-regressed GEX)
    """)
    return


@app.cell
def _(adata, sc):
    cell_cycle_genes = [x.strip() for x in open('datasets/misc/regev_lab_cell_cycle_genes.txt')]
    s_genes = cell_cycle_genes[:43]
    g2m_genes = cell_cycle_genes[43:]
    cell_cycle_genes = [x for x in cell_cycle_genes if x in adata.var_names]

    sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)
    sc.pp.regress_out(adata, ['S_score', 'G2M_score'])
    sc.pp.scale(adata)
    return


@app.cell
def _(mo):
    pca_comp = mo.ui.number(start=1, stop=200, value=50, label='number of PCs')
    pca_comp
    return (pca_comp,)


@app.cell
def _(adata, pca_comp, sc):
    sc.tl.pca(adata, n_comps=pca_comp.value)
    sc.pl.pca_variance_ratio(adata, n_pcs=pca_comp.value, log=True)
    return


@app.cell
def _(mo):
    mo.md("""
    ## euclidean distance from the control centroid
    """)
    return


@app.cell
def _(adata, np):
    pca = adata.obsm['X_pca']
    is_control = (adata.obs['target'] == 'CONTROL').values

    control_centroid = pca[is_control].mean(axis=0)
    adata.obs['distance_from_control'] = np.linalg.norm(pca - control_centroid, axis=1)
    return


@app.cell
def _(adata, gA, gAB, gB):
    # a combo target's constituent single genes also count toward that gene's distribution
    df_dist = adata.obs[['target', 'construct_id', 'distance_from_control']].copy()

    gene_rows = []
    for _target, _gene_group in [(gAB, [gAB, gA, gB]), (gA, [gA]), (gB, [gB]), ('CONTROL', ['CONTROL'])]:
        _sub = df_dist[df_dist['target'] == _target]
        for _gene in _gene_group:
            _rows = _sub.copy()
            _rows['gene'] = _gene
            gene_rows.append(_rows)

    import pandas as _pd
    df_dist_by_gene = _pd.concat(gene_rows, ignore_index=True)
    return df_dist, df_dist_by_gene


@app.cell
def _(mo):
    mo.md("""
    ### distribution of distances by gene
    """)
    return


@app.cell
def _(df_dist_by_gene, gA, gAB, gB, plt, sns):
    gene_order = [gAB, gA, gB, 'CONTROL']
    gene_palette = ['crimson', 'turquoise', 'steelblue', 'black']

    plt.figure(figsize=(4, 4))
    sns.ecdfplot(
        data=df_dist_by_gene,
        x='distance_from_control',
        hue='gene',
        hue_order=gene_order,
        palette=gene_palette,
        stat='proportion',
        linewidth=1.75,
    )
    plt.xlabel('euclidean distance from control centroid')
    plt.grid()
    fig_gene_ecdf = plt.gcf()
    fig_gene_ecdf
    return


@app.cell
def _(np):
    def ridgeline(ax, data, group_col, value_col, order, palette, n_bins=40, overlap=0.8):
        vmin, vmax = np.percentile(data[value_col], [1, 98])
        bins = np.linspace(vmin, vmax, n_bins + 1)
        bin_centers = (bins[:-1] + bins[1:]) / 2

        offsets = []
        max_density = 0
        densities = []
        for group in order:
            values = data.loc[data[group_col] == group, value_col]
            if len(values) == 0:
                counts = np.zeros(n_bins)
            else:
                counts, _ = np.histogram(values.clip(vmin, vmax), bins=bins, density=True)
            densities.append(counts)
            max_density = max(max_density, counts.max())

        step = max_density * overlap
        for row, (group, counts) in enumerate(zip(order, densities)):
            offset = row * step
            offsets.append(offset)
            color = palette[group] if isinstance(palette, dict) else palette[row]
            ax.fill_between(bin_centers, offset, counts + offset, color=color, alpha=0.8, linewidth=0)
            ax.plot(bin_centers, counts + offset, color='black', linewidth=0.75)

        ax.set_yticks(offsets)
        ax.set_yticklabels(order)
        ax.set_xlabel(value_col)
        return ax

    return (ridgeline,)


@app.cell
def _(df_dist_by_gene, gA, gAB, gB, plt, ridgeline):
    gene_order_ridge = ['CONTROL', gB, gA, gAB]
    gene_palette_ridge = {gAB: 'crimson', gA: 'turquoise', gB: 'steelblue', 'CONTROL': 'black'}

    fig_gene_ridge, ax_gene_ridge = plt.subplots(figsize=(4, 4))
    ridgeline(
        ax_gene_ridge,
        df_dist_by_gene,
        group_col='gene',
        value_col='distance_from_control',
        order=gene_order_ridge,
        palette=gene_palette_ridge,
    )
    plt.grid(axis='x', alpha=0.3)
    fig_gene_ridge
    return


@app.cell
def _(mo):
    mo.md("""
    ### distribution of distances by construct
    """)
    return


@app.cell
def _(df_dist, gA, gAB, gB, np, sns):
    def construct_shades(base_color, n, lo=0.35, hi=0.9):
        cmap = sns.light_palette(base_color, as_cmap=True)
        return [cmap(x) for x in np.linspace(hi, lo, n)]

    constructs_ab = sorted(df_dist[df_dist['target'] == gAB]['construct_id'].unique())
    constructs_a = sorted(df_dist[df_dist['target'] == gA]['construct_id'].unique())
    constructs_b = sorted(df_dist[df_dist['target'] == gB]['construct_id'].unique())
    constructs_control = sorted(df_dist[df_dist['target'] == 'CONTROL']['construct_id'].unique())

    construct_palette = {}
    construct_palette.update(dict(zip(constructs_ab, construct_shades('crimson', len(constructs_ab)))))
    construct_palette.update(dict(zip(constructs_a, construct_shades('turquoise', len(constructs_a)))))
    construct_palette.update(dict(zip(constructs_b, construct_shades('steelblue', len(constructs_b)))))
    construct_palette.update({c: 'black' for c in constructs_control})

    construct_order = constructs_control + constructs_b + constructs_a + constructs_ab
    return construct_order, construct_palette


@app.cell
def _(construct_order, construct_palette, df_dist, plt, ridgeline):
    fig_construct_ridge, ax_construct_ridge = plt.subplots(figsize=(4, construct_order.__len__() * 0.25))
    ridgeline(
        ax_construct_ridge,
        df_dist,
        group_col='construct_id',
        value_col='distance_from_control',
        order=construct_order,
        palette=construct_palette,
    )
    plt.yticks(fontsize=7)
    plt.grid(axis='x', alpha=0.3)
    fig_construct_ridge
    return


if __name__ == "__main__":
    app.run()
