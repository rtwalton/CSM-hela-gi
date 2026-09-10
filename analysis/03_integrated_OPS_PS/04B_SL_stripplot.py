import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
    import scipy.stats
    import os
    import re

    import matplotlib as mpl
    mpl.rcParams['pdf.fonttype'] = 42
    mpl.rcParams['ps.fonttype'] = 42

    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)

    FIGURE_DIR = 'figures/GI_quantification'

    def slugify(*parts):
        """turn widget values into a filesystem-safe, underscore-joined slug"""
        text = '_'.join(str(p) for p in parts)
        text = re.sub(r'\s+', '-', text.strip())
        text = re.sub(r'[^A-Za-z0-9_.-]', '', text)
        return text

    def save_figure(fig, *name_parts):
        os.makedirs(FIGURE_DIR, exist_ok=True)
        path = os.path.join(FIGURE_DIR, slugify(*name_parts) + '.pdf')
        fig.savefig(path, bbox_inches='tight')
        return path

    return mo, pd, plt, save_figure, scipy, sns


@app.cell
def _(pd):
    df_GI = pd.read_csv(
        'datasets/genetic_interaction_quantification_per_construct.csv',
        index_col=0,
    )
    df_GI = df_GI[~df_GI.index.str.startswith('CONTROL')]
    return (df_GI,)


@app.cell
def _(df_GI):
    gold_standard_combos = sorted([
        'CNOT8_CNOT7',
        'PITPNA_PITPNB',
        'TIAL1_TIA1',
        'SAR1A_SAR1B',
        'PTP4A1_PTP4A2',
        'GSK3B_GSK3A',
        'CSNK2A1_CSNK2A2',
        'CSNK1D_CSNK1E',
        'MAPK3_MAPK1',
        'ARFGEF1_ARFGEF2',
        'HDAC1_HDAC2',
        'ASF1A_ASF1B',
        'SLC25A28_SLC25A37',
    ])

    df_GI_gene = df_GI.copy()
    df_GI_gene['gene'] = df_GI_gene.index.str.split('_').str[0] + '_' + df_GI_gene.index.str.split('_').str[1]
    return df_GI_gene, gold_standard_combos


@app.cell
def _(mo):
    subset = mo.ui.radio(
        options=[
            '13 gold standard controls',
            'all 76 SL pairs',
            'all combos',
        ],
        value='all 76 SL pairs',
        label='data subset',
    )
    subset
    return (subset,)


@app.cell
def _(df_GI_gene, gold_standard_combos, subset):
    if subset.value == '13 gold standard controls':
        temp_sl = df_GI_gene[df_GI_gene['gene'].isin(gold_standard_combos)].copy()
    elif subset.value == 'all 76 SL pairs':
        temp_sl = df_GI_gene[df_GI_gene.is_synthetic_lethal == True].copy()
    else:
        temp_sl = df_GI_gene.copy()
    return (temp_sl,)


@app.cell
def _(mo):
    metric = mo.ui.dropdown(
        options=[
            'z_d_z_LFC',
            'z_OPS_GI_parallel',
            'z_PS_GI_parallel',
            'z_combined_GI_parallel',
        ],
        value='z_combined_GI_parallel',
        label='metric',
    )
    sort_by = mo.ui.radio(
        options=['effect size', 'alphabetical'],
        value='effect size',
        label='sort by',
    )
    mo.hstack([metric, sort_by])
    return metric, sort_by


@app.cell
def _(metric, plt, sns, sort_by, temp_sl):
    if sort_by.value == 'alphabetical':
        gene_order = sorted(temp_sl['gene'].unique())
    else:
        # effect size: viability (z_d_z_LFC) most negative first; all other metrics most positive first
        ascending = 'LFC' in metric.value
        gene_order = temp_sl.groupby('gene')[metric.value].mean().sort_values(ascending=ascending).index

    plt.figure(figsize=(temp_sl['gene'].nunique() * 0.3, 4))
    sns.stripplot(
        data=temp_sl,
        x='gene',
        y=temp_sl[metric.value].clip(-10, 20),
        order=gene_order,
        hue='gene',
        palette='Set2',
        legend=False,
    )
    plt.axhline(0, color='k', linewidth=1.5, zorder=0)
    plt.xticks(rotation=90, fontsize=8)
    plt.ylabel(metric.value)
    fig = plt.gcf()
    fig
    return (fig,)


@app.cell
def _(temp_sl):
    temp_sl
    return


@app.cell
def _(mo):
    save_stripplot_button = mo.ui.run_button(label='save stripplot')
    save_stripplot_button
    return (save_stripplot_button,)


@app.cell
def _(fig, metric, mo, save_figure, save_stripplot_button, sort_by, subset):
    if save_stripplot_button.value:
        stripplot_path = save_figure(
            fig, 'stripplot', subset.value, metric.value, sort_by.value
        )
        _status = mo.md(f'saved to `{stripplot_path}`')
    else:
        _status = mo.md('')
    _status
    return


@app.cell
def _(mo):
    metric_options = [
        'z_d_z_LFC',
        'z_OPS_GI_parallel',
        'z_PS_GI_parallel',
        'z_combined_GI_parallel',
    ]
    metric_x = mo.ui.dropdown(
        options=metric_options,
        value='z_OPS_GI_parallel',
        label='x metric',
    )
    metric_y = mo.ui.dropdown(
        options=metric_options,
        value='z_PS_GI_parallel',
        label='y metric',
    )
    mo.hstack([metric_x, metric_y])
    return metric_x, metric_y


@app.cell
def _(metric_x, metric_y, plt, scipy, sns, temp_sl):
    _x = temp_sl[metric_x.value]
    _y = temp_sl[metric_y.value]
    _r, _ = scipy.stats.pearsonr(_x, _y)

    plt.figure(figsize=(3, 3))
    sns.scatterplot(x=_x, y=_y, s=10, alpha=0.5, linewidth=0, color='k')

    # Add quadrant lines and calculate percentages
    plt.axhline(0, color='gray', linewidth=0.8, linestyle='--', alpha=0.5)
    plt.axvline(0, color='gray', linewidth=0.8, linestyle='--', alpha=0.5)

    q1 = ((_x > 0) & (_y > 0)).sum() / len(_x) * 100
    q2 = ((_x < 0) & (_y > 0)).sum() / len(_x) * 100
    q3 = ((_x < 0) & (_y < 0)).sum() / len(_x) * 100
    q4 = ((_x > 0) & (_y < 0)).sum() / len(_x) * 100

    # Add quadrant labels
    ax = plt.gca()
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    plt.text(xlim[1]*0.7, ylim[1]*0.7, f'{q1:.1f}%', ha='center', fontsize=9, color='gray')
    plt.text(xlim[0]*0.7, ylim[1]*0.7, f'{q2:.1f}%', ha='center', fontsize=9, color='gray')
    plt.text(xlim[0]*0.7, ylim[0]*0.7, f'{q3:.1f}%', ha='center', fontsize=9, color='gray')
    plt.text(xlim[1]*0.7, ylim[0]*0.7, f'{q4:.1f}%', ha='center', fontsize=9, color='gray')

    plt.grid(alpha=0.3)
    fig2 = plt.gcf()
    fig2
    return (fig2,)


@app.cell
def _(mo):
    save_scatter_button = mo.ui.run_button(label='save scatterplot')
    save_scatter_button
    return (save_scatter_button,)


@app.cell
def _(fig2, metric_x, metric_y, mo, save_figure, save_scatter_button, subset):
    if save_scatter_button.value:
        scatter_path = save_figure(
            fig2, 'scatter', subset.value, metric_x.value, metric_y.value
        )
        _status = mo.md(f'saved to `{scatter_path}`')
    else:
        _status = mo.md('')
    _status
    return


if __name__ == "__main__":
    app.run()
