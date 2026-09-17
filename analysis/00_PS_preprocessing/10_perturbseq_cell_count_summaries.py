"""Build the Perturb-seq cell count summary tables consumed by the coverage histograms.

Regenerates `datasets/cell_count_summaries/PerturbSeq_cell_counts_per_{construct,gene}.csv`,
which previously had no producer in this repo.

Counts come from the per-target single-cell h5ads in
`/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells/target.<TARGET>.h5ad` (1441 files,
24 GEM groups), counting rows of `obs` per `construct_id`. Only `obs` is read (via h5py, not
anndata) because the expression matrices total ~299G.

Two deliberate differences from the superseded tables:

1. **Dual-guide cells only.** Cells with a single detected guide are excluded. `single_guide` is
   a *string* categorical ('True'/'False'), not a bool, so it is compared as a string --
   `obs['single_guide'] == False` silently matches nothing. It is exactly equivalent to
   `num_features == 1` (asserted below). This reproduces the `PS-dual-guide-only` re-run:
   library-wide 784,543 -> ~645,353 cells.
2. **Controls stay individual constructs.** The per-target files already name each control
   spacer separately (`INTERGENIC_CONTROL-v1`, `NONTARGETING_CONTROL-v1`, `OR10A2-v1`;
   100 + 99 + 99 = 298 of them). The old per-gene table collapsed these into 79
   `nontargeting_intergenic_pseudogene_NN` pools; that pooling is not applied here.

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/00_PS_preprocessing/10_perturbseq_cell_count_summaries.py
"""
import argparse
import os
from glob import glob

import h5py
import numpy as np
import pandas as pd
from tqdm import tqdm

CELL_DIR = '/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells'
DESIGN = 'datasets/HeLa_combo_library_design.20240624-115737.csv'
OUT_DIR = 'datasets/cell_count_summaries'

# one per-target h5ad per perturbation; a mismatch means the split was re-run differently
N_EXPECTED_FILES = 1441


def read_obs_column(h5, name):
    """Read one obs column, decoding anndata's categorical encoding to string values."""
    node = h5['obs'][name]
    if isinstance(node, h5py.Group):  # categorical: categories + integer codes
        categories = node['categories'][:].astype(str)
        codes = node['codes'][:]
        out = np.where(codes >= 0, categories[np.clip(codes, 0, None)], None)
        return out
    values = node[:]
    if values.dtype.kind == 'S':
        return values.astype(str)
    return values


def count_one_target(path):
    """Per-construct dual-guide cell counts for a single per-target h5ad."""
    with h5py.File(path, 'r') as h5:
        single_guide = read_obs_column(h5, 'single_guide')
        construct_id = read_obs_column(h5, 'construct_id')
        num_features = read_obs_column(h5, 'num_features')
        target = read_obs_column(h5, 'target')

    # 'single_guide' is stored as the strings 'True'/'False'; guard against a future
    # re-export flipping it to a real bool, which would make the string compare vacuous.
    single = single_guide.astype(str) == 'True'
    assert np.array_equal(single, num_features == 1), (
        f'single_guide disagrees with num_features==1 in {os.path.basename(path)}'
    )

    dual = ~single
    return pd.DataFrame({
        'construct_id': construct_id[dual],
        'target': target[dual],
    }), int(single.sum()), int(dual.sum())


def build_counts():
    files = sorted(glob(os.path.join(CELL_DIR, 'target.*.h5ad')))
    if not files:
        raise FileNotFoundError(f'no per-target h5ads under {CELL_DIR}')
    if len(files) != N_EXPECTED_FILES:
        print(f'WARNING: found {len(files)} per-target files, expected {N_EXPECTED_FILES}')

    frames, n_single, n_dual = [], 0, 0
    for path in tqdm(files, desc='counting cells per target'):
        frame, singles, duals = count_one_target(path)
        frames.append(frame)
        n_single += singles
        n_dual += duals

    cells = pd.concat(frames, ignore_index=True)
    print(f'\n{n_single + n_dual:,} cells total: '
          f'{n_dual:,} dual-guide kept, {n_single:,} single-guide dropped')

    per_construct = (cells.groupby('construct_id', observed=True)
                     .size().rename('cell_count').reset_index())
    # `target` is the perturbation (gene, gene pair, or individual control spacer); it is
    # constant within a construct_id, so first() is exact rather than a choice.
    per_construct['target'] = (cells.groupby('construct_id', observed=True)['target']
                               .first().values)
    return per_construct, cells


def annotate_from_design(per_construct):
    """Attach the design file's gene / category / Dataset columns by construct_id.

    construct_id is `<target>_v<target_version>` plus a within-target counter, matching how
    `03_perturbseq_preprocessing.ipynb` built it.
    """
    design = pd.read_csv(DESIGN, low_memory=False)
    design['construct_id'] = (design['target'].astype(str) + '_v'
                              + design['target_version'].astype(str))
    if not design['construct_id'].is_unique:
        design['construct_id'] = (design['construct_id'] + '_'
                                  + (design.groupby('target').cumcount() + 1).astype(str))

    cols = ['construct_id', 'target', 'category', 'Dataset']
    merged = per_construct.merge(
        design[cols].rename(columns={'target': 'design_target'}),
        on='construct_id', how='left',
    )
    n_missing = merged['category'].isna().sum()
    if n_missing:
        print(f'WARNING: {n_missing} constructs not found in the design file')

    # `gene` is the plotting label the histogram notebooks key off; it is the perturbation
    # name, which for controls is the individual spacer (not a pooled pseudogene name).
    merged['gene'] = merged['target']
    return merged[['construct_id', 'gene', 'target', 'category', 'Dataset', 'cell_count']]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', default=OUT_DIR)
    args = parser.parse_args()

    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)
    os.makedirs(args.out_dir, exist_ok=True)

    per_construct, cells = build_counts()
    per_construct = annotate_from_design(per_construct)

    # gene level: sum constructs sharing a perturbation. Controls are their own rows here,
    # so the intergenic/nontargeting/olfactory spacers stay individually resolved.
    # `category` is carried through so downstream plotting can identify controls from the
    # design file's labels rather than guessing from the perturbation name.
    n_categories = per_construct.groupby('gene', observed=True)['category'].nunique(dropna=False)
    if (n_categories > 1).any():
        raise AssertionError(
            f'category is not constant within gene for: {n_categories[n_categories > 1].index.tolist()}')

    per_gene = (per_construct.groupby('gene', observed=True)
                .agg(cell_count=('cell_count', 'sum'),
                     category=('category', 'first'))
                .reset_index())

    construct_path = os.path.join(args.out_dir, 'PerturbSeq_cell_counts_per_construct.csv')
    gene_path = os.path.join(args.out_dir, 'PerturbSeq_cell_counts_per_gene.csv')
    per_construct.sort_values('construct_id').to_csv(construct_path, index=False)
    per_gene.sort_values('gene').to_csv(gene_path, index=False)

    n_ctrl = per_gene['gene'].str.contains(
        'INTERGENIC_CONTROL|NONTARGETING_CONTROL', case=False, regex=True).sum()
    print(f'\nwrote {construct_path}  ({len(per_construct):,} constructs)')
    print(f'wrote {gene_path}  ({len(per_gene):,} perturbations, '
          f'{n_ctrl} individual control spacers)')
    print(f'total cells in tables: {per_construct.cell_count.sum():,}')


if __name__ == '__main__':
    main()
