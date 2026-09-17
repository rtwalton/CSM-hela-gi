"""
Tabulates the node values plotted by 11_ps_preprocessing_sankey_dual_guide.py
(figures/PS_preprocessing_QC/ps_preprocessing_sankey_dual_guide.pdf) into a CSV,
mirroring the master checkout's ps_preprocessing_sankey_data.md.

Run: /mnt/disks/ops1/sc_env4/bin/python3 analysis/00_PS_preprocessing/11b_ps_preprocessing_sankey_dual_guide_table.py
"""
import os

import pandas as pd

FIGURE_DIR = 'figures/PS_preprocessing_QC'
os.makedirs(FIGURE_DIR, exist_ok=True)

# ---- node values reproduced from the master figure's data file ----
N_ROOT = 1_279_404
N_0GUIDE = 77_141
N_1GUIDE = 141_336
N_2GUIDE = 789_208
N_2GUIDE_CORRECT = 648_041
N_2GUIDE_RECOMB = 141_167
N_3PLUS = 271_719

# ---- dual-guide-only terminal count, measured on this branch ----
# Counted per cell, not per surviving pseudobulk row. This was previously 645,353, taken from
# datasets/PS/construct_averaged.h5ad obs['cell_count'].sum(); that object has no row for
# PRELID3B_PRELID3A_v6_6, whose single dual-guide cell cannot form a pseudobulk profile, so
# aggregation dropped it. The cell is real and correctly paired, so it belongs in a cell-flow
# diagram. Matches the cell coverage histogram tables
# (datasets/cell_count_summaries/PerturbSeq_cell_counts_per_construct.csv, built by
# analysis/00_PS_preprocessing/10_perturbseq_cell_count_summaries.py); all 5,974 constructs
# shared with construct_averaged.h5ad agree exactly.
N_FINAL_DUAL = 645_354
N_GEX_QC_LOSS_DUAL = N_2GUIDE_CORRECT - N_FINAL_DUAL

assert N_0GUIDE + N_1GUIDE + N_2GUIDE + N_3PLUS == N_ROOT
assert N_2GUIDE_CORRECT + N_2GUIDE_RECOMB == N_2GUIDE

rows = [
    dict(node='CellRanger called cells (root)', cells=N_ROOT,
         pct_of_total=100 * N_ROOT / N_ROOT, pct_of_parent=None, parent=None,
         branch='retained',
         source='NB02 cell 13, ad.concat across 24 samples (unchanged from master checkout)'),
    dict(node='0 guides detected', cells=N_0GUIDE,
         pct_of_total=100 * N_0GUIDE / N_ROOT, pct_of_parent=None, parent='root',
         branch='dropped',
         source='ps_preprocessing_sankey_data.md (NB02 cell 9, mean fraction x n_cells)'),
    dict(node='Exactly 1 guide (singlet)', cells=N_1GUIDE,
         pct_of_total=100 * N_1GUIDE / N_ROOT, pct_of_parent=None, parent='root',
         branch='dropped (dual-guide-only branch)',
         source='ps_preprocessing_sankey_data.md; passed guide QC in the master pipeline, '
                'but dropped here since this branch requires both designed sgRNAs called'),
    dict(node='Exactly 2 guides', cells=N_2GUIDE,
         pct_of_total=100 * N_2GUIDE / N_ROOT, pct_of_parent=None, parent='root',
         branch='retained',
         source='ps_preprocessing_sankey_data.md (NB02 cell 9, mean fraction x n_cells)'),
    dict(node='3+ guides (multiplet)', cells=N_3PLUS,
         pct_of_total=100 * N_3PLUS / N_ROOT, pct_of_parent=None, parent='root',
         branch='dropped',
         source='ps_preprocessing_sankey_data.md (NB02 cell 9, mean fraction x n_cells)'),
    dict(node='Correctly paired (same construct)', cells=N_2GUIDE_CORRECT,
         pct_of_total=100 * N_2GUIDE_CORRECT / N_ROOT,
         pct_of_parent=100 * N_2GUIDE_CORRECT / N_2GUIDE, parent='Exactly 2 guides',
         branch='retained',
         source='ps_preprocessing_sankey_data.md (NB02 describe(), mean fraction 0.821124)'),
    dict(node='Recombined (mismatched pair)', cells=N_2GUIDE_RECOMB,
         pct_of_total=100 * N_2GUIDE_RECOMB / N_ROOT,
         pct_of_parent=100 * N_2GUIDE_RECOMB / N_2GUIDE, parent='Exactly 2 guides',
         branch='dropped',
         source='ps_preprocessing_sankey_data.md (NB02 describe(), mean fraction 0.178876)'),
    dict(node='GEX quality filter loss', cells=N_GEX_QC_LOSS_DUAL,
         pct_of_total=100 * N_GEX_QC_LOSS_DUAL / N_ROOT,
         pct_of_parent=100 * N_GEX_QC_LOSS_DUAL / N_2GUIDE_CORRECT,
         parent='Correctly paired (same construct)', branch='dropped',
         source=f'derived: {N_2GUIDE_CORRECT:,} - {N_FINAL_DUAL:,}; consistent with the '
                "master pipeline's independently measured 0.4% GEX-QC loss rate"),
    dict(node='Final dataset (dual-guide only)', cells=N_FINAL_DUAL,
         pct_of_total=100 * N_FINAL_DUAL / N_ROOT,
         pct_of_parent=100 * N_FINAL_DUAL / N_2GUIDE_CORRECT,
         parent='Correctly paired (same construct)', branch='retained',
         source="measured directly on this branch: per-cell count over the per-target h5ads "
                "in /mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells with "
                "obs['single_guide'].astype(str) == 'False'; matches "
                'datasets/cell_count_summaries/PerturbSeq_cell_counts_per_construct.csv'),
]

df = pd.DataFrame(rows)
out_path = os.path.join(FIGURE_DIR, 'ps_preprocessing_sankey_dual_guide_data.csv')
df.to_csv(out_path, index=False)
print(f'wrote {out_path}')
print(df.to_string(index=False))
