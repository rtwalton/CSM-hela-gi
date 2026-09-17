"""Stage 4: recover and classify recombined Perturb-seq cells.

Recombined cells (2 guides detected, mismatched construct prefixes) were dropped during the
original preprocessing (construct_id set to NA) and 'correct_pair' was never persisted, so they
are absent from every saved per-target h5ad. They are recoverable from the archived CellRanger
CRISPR calls in GCS.

Stage 4a (this file, --stage calls): download + classify all called cells, reproduce the
documented Sankey counts as a validation gate.
Stage 4b (--stage genotypes): resolve recombinant genotypes via the design-file arm map.
Stage 4c (--stage doublets): arm-configuration doublet estimate.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/00_PS_preprocessing/07_recover_recombinant_cells.py --stage calls
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ps_guide_dose as pgd  # noqa: E402

RAW_DIR = '/mnt/disks/ps1/recombination/raw/protospacer_calls'
TABLE_DIR = '/mnt/disks/ps1/recombination/tables'

# documented Sankey counts (figures/PS_preprocessing_QC/ps_preprocessing_sankey_data.md)
DOCUMENTED = dict(
    n_total=1279404, n_0guide=77141, n_1guide=141336,
    n_2guide=789208, n_2guide_correct=648041, n_2guide_recomb=141167, n_3plus=271719,
)


def classify_sample(path, sample_id):
    """Classify every called cell in one sample's protospacer_calls_per_cell.csv.

    Vectorized over pandas string ops rather than a per-row Python loop (1.28M rows total
    across 24 samples makes the loop version noticeably slow).
    """
    df = pd.read_csv(path)
    df['sample_ID'] = sample_id
    df['cell_ID'] = sample_id + '_' + df['cell_barcode']

    n = df['num_features'].to_numpy()
    is2 = (n == 2)

    calls = df['feature_call'].astype(str).str.split('|')
    first = calls.str.get(0).astype(str)
    second = calls.str.get(1)  # NaN when num_features != 2

    construct1 = first.str.rsplit('-', n=1).str.get(0)
    construct2 = second.str.rsplit('-', n=1).str.get(0)
    arm1 = first.str.rsplit('-sgRNA_', n=1).str.get(1)
    arm2 = second.astype(str).str.rsplit('-sgRNA_', n=1).str.get(1)

    df['construct1'] = construct1.where(is2)
    df['construct2'] = construct2.where(is2)
    df['arm1'] = pd.to_numeric(arm1, errors='coerce').where(is2)
    df['arm2'] = pd.to_numeric(arm2, errors='coerce').where(is2)

    correct_pair = is2 & (construct1 == construct2)
    recombined = is2 & (construct1 != construct2)
    same_arm = (df['arm1'] == df['arm2']).to_numpy()
    mismatch_same_arm = recombined.to_numpy() & same_arm

    cls = np.select(
        [n == 0, n == 1, correct_pair.to_numpy(), recombined.to_numpy(), n >= 3],
        ['n0', 'n1', 'n2_correct', 'n2_recombined', 'n3plus'],
        default='other',
    )
    df['guide_class'] = cls
    df['mismatch_same_arm'] = mismatch_same_arm
    return df


def stage_calls(args):
    samples = sorted(f for f in os.listdir(RAW_DIR) if f.endswith('.csv'))
    print(f'classifying {len(samples)} samples from {RAW_DIR}')

    frames = []
    for f in samples:
        sample_id = f[:-4]
        d = classify_sample(os.path.join(RAW_DIR, f), sample_id)
        frames.append(d)
        counts = d['guide_class'].value_counts().to_dict()
        print(f'  {sample_id}: n={len(d)}  {counts}')

    all_df = pd.concat(frames, ignore_index=True)
    os.makedirs(TABLE_DIR, exist_ok=True)
    out = f'{TABLE_DIR}/guide_calls_all_cells.parquet'
    all_df.to_parquet(out)
    print(f'\nwrote {out} ({len(all_df)} rows)')

    # ---- validation gate: reproduce the documented Sankey ----
    n_total = len(all_df)
    n_0 = int((all_df.guide_class == 'n0').sum())
    n_1 = int((all_df.guide_class == 'n1').sum())
    n_2c = int((all_df.guide_class == 'n2_correct').sum())
    n_2r = int((all_df.guide_class == 'n2_recombined').sum())
    n_3p = int((all_df.guide_class == 'n3plus').sum())
    n_2 = n_2c + n_2r

    observed = dict(n_total=n_total, n_0guide=n_0, n_1guide=n_1,
                    n_2guide=n_2, n_2guide_correct=n_2c, n_2guide_recomb=n_2r, n_3plus=n_3p)

    print('\n=== VALIDATION GATE: observed vs documented Sankey ===')
    rows = []
    for k in DOCUMENTED:
        obs, doc = observed[k], DOCUMENTED[k]
        pct = 100 * obs / doc if doc else float('nan')
        rows.append(dict(category=k, observed=obs, documented=doc, delta=obs - doc, pct_of_doc=pct))
        print(f'  {k:18s} observed={obs:>9d}  documented={doc:>9d}  delta={obs-doc:>+7d}  ({pct:.1f}%)')

    frac_recomb = n_2r / n_2 if n_2 else float('nan')
    print(f'\n  recombination rate among 2-guide cells: {frac_recomb:.4f} (documented: 0.1790)')

    pd.DataFrame(rows).to_csv(f'{TABLE_DIR}/sankey_reproduction.csv', index=False)

    # doublet floor: same-arm mismatched pairs are impossible by molecular recombination
    n_same_arm = int(all_df['mismatch_same_arm'].sum())
    p_doublet = 2 * n_same_arm / n_2r if n_2r else float('nan')
    print(f'\n  same-arm mismatched pairs (doublet-only): {n_same_arm} / {n_2r} recombined '
          f'-> p_doublet ~= 2*n_same_arm/n_mismatched = {p_doublet:.4f}')

    # note: protospacer_calls_per_cell.csv only lists cells with >=1 guide called, so the
    # 77,141 documented 0-guide cells structurally cannot appear here (they come from the GEX
    # cell whitelist minus the guide whitelist) -- exclude n_total/n_0guide from the exact-match
    # check and gate on the four categories this file can actually reproduce.
    checked = ['n_1guide', 'n_2guide', 'n_2guide_correct', 'n_2guide_recomb', 'n_3plus']
    ok = all(observed[k] == DOCUMENTED[k] for k in checked)
    print(f"\n{'GATE PASSED' if ok else 'GATE FAILED'}: {checked} match documented Sankey exactly "
          f'(n_0guide is absent from protospacer_calls_per_cell.csv by construction, so it is '
          f'excluded from this check)')
    return all_df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', choices=['calls'], default='calls')
    args = ap.parse_args()
    if args.stage == 'calls':
        stage_calls(args)


if __name__ == '__main__':
    main()
