import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    import seaborn as sns
    import os
    from glob import glob

    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)

    rng = np.random.default_rng(seed=0)
    return glob, mo, np, pd, plt, rng, sns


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
        start=1, stop=100, value=10, label='number of control constructs'
    )

    gAB = gAB_input.value
    gA, gB = gAB.split('_')

    n_control_constructs
    return gA, gAB, gB, n_control_constructs


@app.cell
def _(gA, gAB, gB, glob, n_control_constructs, rng):
    targets = [gAB, gA, gB]

    controls = [
        f.split('/')[-1]
        for f in glob('/mnt/disks/ops1/hela-gi/brieflow_output/aggregate/parquets/per_perturbation/nontargeting_intergenic*')
    ]
    controls = [str(x) for x in rng.choice(controls, n_control_constructs.value, replace=False)]
    targets += controls
    targets
    return controls, targets


@app.cell
def _(mo):
    mo.md("""
    ## load precomputed single-cell PCA (OPS morphology profiles are PCA'd globally upstream)
    """)
    return


@app.cell
def _(controls, glob, pd, targets):
    def load_cell_id(df):
        df = df.copy()
        df['cell_id'] = (
            'p' + df['plate'].astype(int).astype(str)
            + '-w' + df['well'].astype(str)
            + '-t' + df['tile'].astype(int).astype(str)
            + '-c' + df['cell_0'].astype(int).astype(str)
        )
        return df.set_index('cell_id', drop=True).sort_index()

    pca_files = []
    for _target in targets:
        pca_files += glob(f'/mnt/disks/ops1/hela-gi/brieflow_output/aggregate/parquets/per_perturbation/{_target}/*_aligned.parquet')

    print(f'found {len(pca_files)}/{len(targets)} principal component files')

    df_pca = pd.concat([pd.read_parquet(f) for f in pca_files])
    df_pca['target'] = df_pca['gene_symbol_0']
    df_pca.loc[df_pca['gene_symbol_0'].isin(controls), 'target'] = 'CONTROL'
    df_pca = load_cell_id(df_pca)
    return (df_pca,)


@app.cell
def _(mo):
    n_pcs = mo.ui.number(start=1, stop=200, value=50, label='number of PCs to use')
    n_pcs
    return (n_pcs,)


@app.cell
def _(df_pca, n_pcs):
    pc_cols = [c for c in df_pca.columns if c.startswith('PC_')][: n_pcs.value]
    pca = df_pca[pc_cols].values
    return (pca,)


@app.cell
def _(mo):
    mo.md("""
    ## euclidean distance from the control centroid
    """)
    return


@app.cell
def _(df_pca, np, pca):
    is_control = (df_pca['target'] == 'CONTROL').values

    control_centroid = pca[is_control].mean(axis=0)
    df_pca['distance_from_control'] = np.linalg.norm(pca - control_centroid, axis=1)
    return


@app.cell
def _(df_pca, gA, gAB, gB):
    # a combo target's constituent single genes also count toward that gene's distribution
    df_dist = df_pca[['target', 'cell_barcode_0', 'distance_from_control']].rename(
        columns={'cell_barcode_0': 'construct_id'}
    ).copy()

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
        vmin, vmax = np.percentile(data[value_col], [1, 95])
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
