"""Build the library-wide, construct-resolved guide-dose cell table, consumed by
`07_library_wide_on_target_knockdown_guide_call_comparison.ipynb`'s matched-UMI-count section.

Library-wide analog of `05_guide_umi_cell_table.py` (which covers only the 13 gold-standard
DKOs via `ps_guide_dose.build_cell_table`): same per-arm schema (guide UMIs, log2CPTT + z-scored
X knockdown of each arm's own target gene, control-centered deltas, detected/undetected-arm
columns for single-guide cells), but over every single-gene AND combination target in the
design file, and keeping `construct_id` so the `(target, construct_id, umi_bin)` stratification
used by `ps_guide_dose.stratum_weighted_difference` etc. is available library-wide.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/07b_build_library_wide_guide_dose_table.py
"""
import os
import sys

import numpy as np
import pandas as pd
from natsort import natsorted
from tqdm import tqdm

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402

DESIGN_CSV = '/mnt/disks/ops1/CSM-hela-gi/datasets/HeLa_combo_library_design.20240624-115737.csv'
OUT_PATH = f'{pgd.TABLE_DIR}/guide_dose_cell_table_library_wide.parquet'


def library_wide_targets(design_csv=DESIGN_CSV):
    des = pd.read_csv(design_csv, index_col=0)
    single_genes = sorted(des.query("Gene_Set == 'SINGLE'")['target'].unique())
    combo_mask = des['Gene_Set'].astype(str).str.startswith('(')
    combo_targets = sorted(des.loc[combo_mask & des['target'].str.contains('_'), 'target'].unique())
    return natsorted(single_genes + combo_targets)


def main():
    pgd.ensure_dirs()
    targets = library_wide_targets()
    print(f'{len(targets)} library-wide targets (single-gene + combination)')

    print('\n=== arm map ===')
    arm_map = pgd.load_arm_map()
    gate = pgd.validate_arm_map(arm_map)
    print('  ' + ', '.join(f'{k}={v}' for k, v in gate.items()))
    if gate['n_unjoined'] or gate['n_sequence_mismatch']:
        raise SystemExit('arm-map gate FAILED: see counts above')
    print('  gate passed: all arms resolved and iBAR-consistent')

    want = arm_map[arm_map['target'].isin(targets) & (arm_map['gene'] != pgd.CONTROL_GENE)]
    genes = sorted(want['gene'].unique())
    print(f'\n=== control baseline for {len(genes)} genes (30 intergenic constructs) ===')
    per_sample, overall = pgd.control_baseline(genes, n_constructs=30)
    print(f'  baseline over {per_sample.shape[0]} GEM groups, {per_sample.shape[1]} genes')

    print(f'\n=== cell table over {len(targets)} targets ===')
    frames = []
    for t in tqdm(targets, desc='building library-wide guide-dose table'):
        try:
            tbl = pgd.build_cell_table([t], arm_map=arm_map,
                                       baseline_per_sample=per_sample, baseline_overall=overall)
        except Exception as e:
            print(f'  [skip] {t}: {e}')
            continue
        frames.append(tbl)

    tbl = pd.concat(frames)
    tbl = pgd.add_umi_bins(tbl, col='umi_max')

    tbl['umi_bin'] = tbl['umi_bin'].astype('float')
    for c in ('arm_called', 'detected_gene', 'undetected_gene',
              'arm1_gene', 'arm2_gene', 'arm1_spacer', 'arm2_spacer'):
        if c in tbl.columns:
            tbl[c] = tbl[c].astype('object').where(tbl[c].notna(), None).astype(str)

    tbl.to_parquet(OUT_PATH)
    print(f'\nwrote {OUT_PATH}  ({len(tbl)} cells, {tbl.target.nunique()} targets)')

    n_dual = int(tbl['is_dual'].sum())
    print(f'  dual={n_dual}  single={len(tbl) - n_dual}')

    print('\n=== sanity: mean control-centered KD by arm (expect < 0) ===')
    du = tbl[tbl['is_dual']]
    for c in ('kd_delta_arm1', 'kd_delta_arm2', 'kd_delta_mean'):
        print(f'  {c}: {du[c].mean():+.4f}')


if __name__ == '__main__':
    main()
