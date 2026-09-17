"""Stage 1: build the per-cell arm-resolved guide-dose table for the 13 gold-standard DKOs.

Emits one row per cell with per-arm guide UMIs and the knockdown of each arm's OWN target gene,
on two readouts (depth-normalized log2CPTT and the pipeline's z-scored X), plus control-centered
deltas. Every downstream stage reads this artifact instead of re-reading 300 GB of h5ads.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/02_PS/05_guide_umi_cell_table.py
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--targets', nargs='*', default=None,
                    help='targets to include (default: the 13 gold-standard DKOs)')
    ap.add_argument('--n-control-constructs', type=int, default=20,
                    help='intergenic control constructs used for the per-gene baseline')
    ap.add_argument('--out', default=f'{pgd.TABLE_DIR}/guide_dose_cell_table.parquet')
    args = ap.parse_args()

    pgd.ensure_dirs()
    targets = args.targets or pgd.GOLD_STANDARD_DKOS

    print('=== arm map ===')
    arm_map = pgd.load_arm_map()
    gate = pgd.validate_arm_map(arm_map)
    print('  ' + ', '.join(f'{k}={v}' for k, v in gate.items()))
    if gate['n_unjoined'] or gate['n_sequence_mismatch']:
        raise SystemExit('arm-map gate FAILED: see counts above')
    print('  gate passed: all arms resolved and iBAR-consistent')

    # genes needed for the control baseline: every gene targeted by these constructs
    want = arm_map[arm_map['target'].isin(targets) & (arm_map['gene'] != pgd.CONTROL_GENE)]
    genes = sorted(want['gene'].unique())
    print(f'\n=== control baseline for {len(genes)} genes '
          f'({args.n_control_constructs} intergenic constructs) ===')
    per_sample, overall = pgd.control_baseline(genes, n_constructs=args.n_control_constructs)
    print(f'  baseline over {per_sample.shape[0]} GEM groups, {per_sample.shape[1]} genes')

    print(f'\n=== cell table over {len(targets)} targets ===')
    tbl = pgd.build_cell_table(targets, arm_map=arm_map,
                               baseline_per_sample=per_sample, baseline_overall=overall)
    tbl = pgd.add_umi_bins(tbl, col='umi_max')

    # parquet cannot hold the Int64 bin as-is alongside object cols; normalize dtypes
    tbl['umi_bin'] = tbl['umi_bin'].astype('float')
    for c in ('arm_called', 'detected_gene', 'undetected_gene',
              'arm1_gene', 'arm2_gene', 'arm1_spacer', 'arm2_spacer'):
        if c in tbl.columns:
            tbl[c] = tbl[c].astype('object').where(tbl[c].notna(), None).astype(str)

    tbl.to_parquet(args.out)
    print(f'\nwrote {args.out}  ({len(tbl)} cells)')

    n_dual = int(tbl['is_dual'].sum())
    print(f'  dual={n_dual}  single={len(tbl) - n_dual}')
    print('\nper-target counts:')
    print(tbl.groupby('target')['is_dual'].agg(n='size', n_dual='sum').assign(
        n_single=lambda d: d['n'] - d['n_dual']).to_string())

    per_sample.to_csv(f'{pgd.TABLE_DIR}/control_baseline_per_sample.csv')
    overall.to_csv(f'{pgd.TABLE_DIR}/control_baseline_overall.csv')

    # sanity gate: dual-cell on-target KD must be negative (genes are knocked down)
    print('\n=== sanity: mean control-centered KD by arm (expect < 0) ===')
    du = tbl[tbl['is_dual']]
    for c in ('kd_delta_arm1', 'kd_delta_arm2', 'kd_delta_mean'):
        print(f'  {c}: {du[c].mean():+.4f}')


if __name__ == '__main__':
    main()
