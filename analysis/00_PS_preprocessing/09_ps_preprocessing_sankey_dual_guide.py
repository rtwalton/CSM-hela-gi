"""
Sankey diagram for the dual-guide-only preprocessing branch, matching the visual
style of the master checkout's figures/PS_preprocessing_QC/ps_preprocessing_sankey.pdf
(plotly go.Sankey with a light background, dark-blue "retained" nodes/links, grey
"dropped" links, bold count/label banners above nodes, and a text footnote).

Node values are read from ps_preprocessing_sankey_dual_guide_data.csv, written by
09b_ps_preprocessing_sankey_dual_guide_table.py (run that first).

Run: /mnt/disks/ops1/sc_env4/bin/python3 analysis/00_PS_preprocessing/09_ps_preprocessing_sankey_dual_guide.py
"""
import os

import pandas as pd
import plotly.graph_objects as go

FIGURE_DIR = 'figures/PS_preprocessing_QC'
data_path = os.path.join(FIGURE_DIR, 'ps_preprocessing_sankey_dual_guide_data.csv')
df = pd.read_csv(data_path).set_index('node')

RETAINED = '#5b8fc9'
RETAINED_DARK = '#0d3b73'
DROPPED = '#d8d5cc'
DROPPED_DARK = '#8c8a83'
BG = '#fbfaf8'

N_ROOT = int(df.loc['CellRanger called cells (root)', 'cells'])

# ---- node order (index) and x/y placement, four columns matching the master figure ----
nodes = [
    'CellRanger called cells (root)',   # 0  col 0
    'Exactly 2 guides',                 # 1  col 1 (retained)
    'Exactly 1 guide (singlet)',        # 2  col 1 (dropped)
    '3+ guides (multiplet)',            # 3  col 1 (dropped)
    '0 guides detected',                # 4  col 1 (dropped)
    'Correctly paired (same construct)',# 5  col 2 (retained)
    'Recombined (mismatched pair)',     # 6  col 2 (dropped)
    'Final dataset (dual-guide only)',  # 7  col 3 (retained)
    'GEX quality filter loss',          # 8  col 3 (dropped)
]
idx = {name: i for i, name in enumerate(nodes)}

X = [0.001, 0.34, 0.34, 0.34, 0.34, 0.67, 0.67, 0.96, 0.96]
# y placed so the retained band stays flush at the top of the sankey's own
# domain through every column (domain top is 0.14, leaving room above it for
# the bold banner text), and each dropped branch gets its own vertical slot
Y = [0.001, 0.001, 0.58, 0.76, 0.94, 0.001, 0.66, 0.001, 0.62]

node_colors = [
    RETAINED_DARK,  # root
    RETAINED_DARK,  # 2 guides
    DROPPED_DARK,   # 1 guide
    DROPPED_DARK,   # 3+
    DROPPED_DARK,   # 0 guides
    RETAINED_DARK,  # correctly paired
    DROPPED_DARK,   # recombined
    RETAINED_DARK,  # final
    DROPPED_DARK,   # gex loss
]


# ---- links: (source, target, value, color) ----
N_2GUIDE = int(df.loc['Exactly 2 guides', 'cells'])
N_2GUIDE_CORRECT = int(df.loc['Correctly paired (same construct)', 'cells'])

links = [
    dict(source='CellRanger called cells (root)', target='Exactly 2 guides', color=RETAINED),
    dict(source='CellRanger called cells (root)', target='Exactly 1 guide (singlet)', color=DROPPED),
    dict(source='CellRanger called cells (root)', target='3+ guides (multiplet)', color=DROPPED),
    dict(source='CellRanger called cells (root)', target='0 guides detected', color=DROPPED),
    dict(source='Exactly 2 guides', target='Correctly paired (same construct)', color=RETAINED),
    dict(source='Exactly 2 guides', target='Recombined (mismatched pair)', color=DROPPED),
    dict(source='Correctly paired (same construct)', target='Final dataset (dual-guide only)', color=RETAINED),
    dict(source='Correctly paired (same construct)', target='GEX quality filter loss', color=DROPPED),
]

link_source = [idx[l['source']] for l in links]
link_target = [idx[l['target']] for l in links]
link_value = [df.loc[l['target'], 'cells'] for l in links]
link_color = [l['color'] for l in links]

fig = go.Figure(go.Sankey(
    arrangement='snap',
    domain=dict(x=[0.0, 1.0], y=[0.27, 0.85]),
    node=dict(
        pad=28,
        thickness=9,
        line=dict(width=0),
        label=[''] * len(nodes),
        color=node_colors,
        x=X,
        y=Y,
        align='left',
        hoverinfo='skip',
    ),
    link=dict(
        source=link_source,
        target=link_target,
        value=link_value,
        color=link_color,
        hoverinfo='skip',
    ),
    textfont=dict(size=12, color='#222222', family='Arial'),
))

N_FINAL_DUAL = int(df.loc['Final dataset (dual-guide only)', 'cells'])
overall_pct = 100 * N_FINAL_DUAL / N_ROOT

SANKEY_Y_DOMAIN = (0.27, 0.85)  # must match the domain passed to go.Sankey above


def to_paper_y(y_frac):
    """Map a Sankey node y (0=top of its domain) to a paper y fraction (0=bottom)."""
    dom_lo, dom_hi = SANKEY_Y_DOMAIN
    return dom_hi - y_frac * (dom_hi - dom_lo)


# ---- manual annotations: bold count/label banner above each retained node,
# muted grey count+label beside each dropped node (matching the master figure) ----
retained_nodes = {
    'CellRanger called cells (root)': 'CellRanger<br>called cells',
    'Exactly 2 guides': 'Exactly 2 guides',
    'Correctly paired (same construct)': 'Correctly paired<br>(same construct)',
    'Final dataset (dual-guide only)': 'Final dataset<br>(dual-guide only)',
}
dropped_nodes = {
    'Exactly 1 guide (singlet)': 'Exactly 1 guide (singlet, dropped)',
    '3+ guides (multiplet)': '3+ guides (multiplet, dropped)',
    '0 guides detected': '0 guides detected (dropped)',
    'Recombined (mismatched pair)': 'Recombined (mismatched pair, dropped)',
    'GEX quality filter loss': 'GEX quality filter loss',
}

for name, label in retained_nodes.items():
    i = idx[name]
    cells = int(df.loc[name, 'cells'])
    pct = df.loc[name, 'pct_of_total']
    fig.add_annotation(
        x=X[i], y=to_paper_y(Y[i]), xref='paper', yref='paper', xanchor='left', yanchor='bottom',
        text=f"<b>{cells:,}</b><br>{label}<br>{pct:.1f}% of total",
        showarrow=False, align='left', font=dict(size=11.5, color='#111111'),
        yshift=14,
    )

for name, label in dropped_nodes.items():
    i = idx[name]
    cells = int(df.loc[name, 'cells'])
    if name == 'Recombined (mismatched pair)':
        pct_text = f"{100 * cells / N_2GUIDE:.1f}% of 2-guide cells"
    elif name == 'GEX quality filter loss':
        pct_text = f"{100 * cells / N_2GUIDE_CORRECT:.2f}% of correctly-paired"
    else:
        pct_text = f"{100 * cells / N_ROOT:.1f}% of total"
    fig.add_annotation(
        x=X[i], y=to_paper_y(Y[i]), xref='paper', yref='paper', xanchor='left', yanchor='top',
        text=f"{label}<br>{cells:,} ({pct_text})",
        showarrow=False, align='left', font=dict(size=10.5, color='#666666'),
        yshift=-10,
    )

fig.update_layout(
    title=dict(
        text=(
            "Where cells are lost: xRW192 Perturb-seq preprocessing, dual-guide-only<br>"
            f"<span style='font-size:13px;color:#666'>{N_ROOT:,} CellRanger-called cells &#8594; "
            f"{N_FINAL_DUAL:,} dual-guide cells in the final dataset "
            f"({overall_pct:.1f}% overall retention)</span>"
        ),
        x=0.02, y=0.98, xanchor='left', yanchor='top', font=dict(size=18, family='Arial', color='#111111'),
    ),
    font=dict(family='Arial'),
    paper_bgcolor=BG,
    plot_bgcolor=BG,
    width=1300,
    height=950,
    margin=dict(l=40, r=110, t=10, b=10),
)

# legend swatches (plotly go.Sankey has no native legend, so draw two small
# rectangles + labels beneath the plot, matching the master figure's legend)
LEGEND_Y = 0.20
fig.add_shape(type='rect', xref='paper', yref='paper',
              x0=0.30, x1=0.315, y0=LEGEND_Y - 0.008, y1=LEGEND_Y + 0.008,
              line=dict(width=0), fillcolor=RETAINED)
fig.add_shape(type='rect', xref='paper', yref='paper',
              x0=0.53, x1=0.545, y0=LEGEND_Y - 0.008, y1=LEGEND_Y + 0.008,
              line=dict(width=0), fillcolor=DROPPED)
fig.add_annotation(xref='paper', yref='paper', x=0.322, y=LEGEND_Y, xanchor='left', yanchor='middle',
                    text='Cells retained / passed this step', showarrow=False,
                    font=dict(size=11.5, color='#333333'))
fig.add_annotation(xref='paper', yref='paper', x=0.552, y=LEGEND_Y, xanchor='left', yanchor='middle',
                    text='Cells removed / branch does not continue', showarrow=False,
                    font=dict(size=11.5, color='#333333'))

footnote = (
    "Source: node values through the pair-correctness split reproduced from the master checkout's "
    "figures/PS_preprocessing_QC/ps_preprocessing_sankey_data.md (NB02 guide-call QC; unchanged by<br>"
    "this branch). Unlike the master figure, singlets (exactly 1 guide called) are a discard branch here, "
    "not passed through to the final dataset — this branch requires both designed sgRNAs to be<br>"
    f"called. Final dataset count ({N_FINAL_DUAL:,}) counted per cell over the per-target h5ads in "
    "/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells<br>with "
    "obs['single_guide'].astype(str) == 'False', matching the cell coverage histogram tables. "
    "The implied GEX-quality-filter loss among correctly-paired cells<br>(0.41%) is consistent "
    "with the master pipeline's independently measured 0.4% GEX-QC loss rate."
)
fig.add_annotation(xref='paper', yref='paper', x=0.0, y=0.16, xanchor='left', yanchor='top',
                    text=footnote, showarrow=False, align='left',
                    font=dict(size=9.5, color='#777777'))

out_pdf = os.path.join(FIGURE_DIR, 'ps_preprocessing_sankey_dual_guide.pdf')
out_png = os.path.join(FIGURE_DIR, 'ps_preprocessing_sankey_dual_guide.png')
fig.write_image(out_pdf)
fig.write_image(out_png, scale=2)
print(f'wrote {out_pdf}')
print(f'wrote {out_png}')
