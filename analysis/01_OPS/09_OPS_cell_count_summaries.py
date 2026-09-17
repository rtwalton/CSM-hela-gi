"""Build the OPS cell count summary tables consumed by the coverage histograms.

Regenerates `datasets/cell_count_summaries/OPS_cell_counts_per_{construct,gene}.csv`, which
previously had no producer in this repo.

Counts come straight from the brieflow aggregate feature tables, which already carry a
`cell_count` column per row:
  datasets/OPS/brieflow_output/aggregate/tsvs/CeCl-all_...__features_constructs.tsv
  datasets/OPS/brieflow_output/aggregate/tsvs/CeCl-all_...__features_genes.tsv
Only the id and count columns are read; the feature columns make these files ~500M.
`CeCl-all` is the unfiltered cell class (vs. the `Interphase` / `Mitotic` splits) and is what
the coverage histograms describe.

One deliberate difference from the superseded tables: **controls stay individual constructs.**
brieflow labels the olfactory controls with 29 pooled `olfactory_receptors_pseudogene_NN`
names covering 115 construct barcodes, and no `OR*` gene has construct-level rows at all. The
OPS `construct_barcode` is the design file's `iBAR_2` (verified 5995/5995 exact match), so the
design join here resolves each pooled barcode back to its own OR target. The intergenic and
noncutting controls are already per-spacer (`nontargeting_intergenic_<barcode>`).

Run:  /mnt/disks/ops1/sc_env4/bin/python3 analysis/01_OPS/09_OPS_cell_count_summaries.py
"""
import argparse
import os
from glob import glob

import pandas as pd

TSV_DIR = 'datasets/OPS/brieflow_output/aggregate/tsvs'
CELL_CLASS = 'CeCl-all'
DESIGN = 'datasets/HeLa_combo_library_design.20240624-115737.csv'
OUT_DIR = 'datasets/cell_count_summaries'

# brieflow's two pooled control namings, both un-pooled here.
# Olfactory pools resolve to the design file's real OR target; the nontargeting/intergenic
# pools resolve to brieflow's own per-spacer form `<class>_<construct_barcode>` (the design
# file only carries the generic category name for these, so it cannot disambiguate them).
POOLED_OR_PREFIX = 'olfactory_receptors_pseudogene'
POOLED_NT_PATTERN = r'^(nontargeting_(?:intergenic|noncutting))_pseudogene_\d+$'


def find_tsv(kind):
    """Locate the CeCl-all constructs/genes feature table (channel list is in the filename)."""
    matches = glob(os.path.join(TSV_DIR, f'{CELL_CLASS}_*__features_{kind}.tsv'))
    if len(matches) != 1:
        raise FileNotFoundError(
            f'expected exactly 1 {CELL_CLASS} features_{kind}.tsv in {TSV_DIR}, got {matches}')
    return matches[0]


def load_design():
    """iBAR_2 -> real target / category, one row per construct barcode."""
    design = pd.read_csv(DESIGN, low_memory=False)
    design = design.drop_duplicates('iBAR_2')
    return design[['iBAR_2', 'target', 'category', 'Dataset']]


def build_per_construct():
    path = find_tsv('constructs')
    counts = pd.read_csv(path, sep='\t',
                         usecols=['cell_barcode_0', 'gene_symbol_0', 'cell_count'])
    counts = counts.rename(columns={'cell_barcode_0': 'construct_barcode'})

    merged = counts.merge(load_design(), left_on='construct_barcode',
                          right_on='iBAR_2', how='left')
    n_missing = merged['target'].isna().sum()
    if n_missing:
        print(f'WARNING: {n_missing} construct barcodes absent from the design file')

    # Every non-control perturbation keeps brieflow's own label, which is already the
    # individual construct's target. The two pooled control classes are un-pooled:
    merged['gene'] = merged['gene_symbol_0']

    # olfactory pools -> the design file's real OR target.
    # OR4F29 appears in the pools both as a screened gene (4 constructs, category
    # Non_Annotated_Cluster_Hit_Luke) and as an OR control spacer (1 construct,
    # OR_CONTROL). Suffix the control copy so un-pooling keeps the two distinct instead
    # of summing a control spacer into a real gene's cell count.
    pooled_or = merged['gene_symbol_0'].str.startswith(POOLED_OR_PREFIX, na=False)
    or_name = merged.loc[pooled_or, 'target']
    or_cat = merged.loc[pooled_or, 'category']
    also_screened = set(or_name[or_cat != 'OR_CONTROL'])
    clash = (or_cat == 'OR_CONTROL') & or_name.isin(also_screened)
    merged.loc[pooled_or, 'gene'] = or_name.where(~clash, or_name + '_OR_CONTROL')
    if clash.any():
        print(f'suffixed {int(clash.sum())} OR control spacer(s) whose target is also a '
              f'screened gene: {sorted(set(or_name[clash]))}')
    print(f'un-pooled {int(pooled_or.sum())} olfactory-control constructs from '
          f'{merged.loc[pooled_or, "gene_symbol_0"].nunique()} pools into '
          f'{merged.loc[pooled_or, "gene"].nunique()} individual OR targets')

    # nontargeting/intergenic pools -> brieflow's per-spacer `<class>_<barcode>` form
    nt_class = merged['gene_symbol_0'].str.extract(POOLED_NT_PATTERN, expand=False)
    pooled_nt = nt_class.notna()
    merged.loc[pooled_nt, 'gene'] = (nt_class[pooled_nt] + '_'
                                     + merged.loc[pooled_nt, 'construct_barcode'])
    print(f'un-pooled {int(pooled_nt.sum())} nontargeting/intergenic-control constructs from '
          f'{merged.loc[pooled_nt, "gene_symbol_0"].nunique()} pools into '
          f'{merged.loc[pooled_nt, "gene"].nunique()} individual spacers')

    if merged['gene'].str.contains('pseudogene', na=False).any():
        raise AssertionError('pooled pseudogene labels survived un-pooling')

    return merged[['construct_barcode', 'gene', 'category', 'Dataset', 'cell_count']]


def build_per_gene(per_construct):
    """Gene-level counts.

    Taken by summing the per-construct table rather than reading `features_genes.tsv`
    directly: the un-pooled olfactory controls have no rows in that file, so summing is the
    only way to give them individual gene-level counts. Verified below to agree with
    brieflow's own gene table everywhere the two overlap.
    """
    # `category` is carried to the gene level so downstream plotting can identify controls
    # from the design file's own labels instead of guessing from the perturbation name
    # (the un-pooled control names no longer contain 'pseudogene'/'olfactory').
    n_categories = per_construct.groupby('gene', observed=True)['category'].nunique(dropna=False)
    if (n_categories > 1).any():
        raise AssertionError(
            f'category is not constant within gene for: {n_categories[n_categories > 1].index.tolist()}')

    per_gene = (per_construct.groupby('gene', observed=True)
                .agg(cell_count=('cell_count', 'sum'),
                     category=('category', 'first'))
                .reset_index())

    brieflow = pd.read_csv(find_tsv('genes'), sep='\t',
                           usecols=['gene_symbol_0', 'cell_count'])
    # Genes deliberately split from a same-named control spacer (see the OR4F29 note in
    # build_per_construct) will not match brieflow's pooled row; compare their two parts
    # summed back together instead.
    split_base = per_gene['gene'].str.replace('_OR_CONTROL$', '', regex=True)
    recombined = (per_gene.assign(gene=split_base)
                  .groupby('gene', as_index=False)['cell_count'].sum())

    check = recombined.merge(brieflow, left_on='gene', right_on='gene_symbol_0',
                             how='inner', suffixes=('', '_brieflow'))
    disagree = check[check['cell_count'] != check['cell_count_brieflow']]
    if len(disagree):
        print(f'WARNING: {len(disagree)} genes disagree with brieflow features_genes.tsv')
        print(disagree.head(10).to_string())
    else:
        print(f'gene-level counts agree with brieflow features_genes.tsv '
              f'on all {len(check):,} shared perturbations')
    return per_gene


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', default=OUT_DIR)
    args = parser.parse_args()

    gitdir = os.popen('git rev-parse --show-toplevel').read().strip('\n')
    os.chdir(gitdir)
    os.makedirs(args.out_dir, exist_ok=True)

    per_construct = build_per_construct()
    per_gene = build_per_gene(per_construct)

    construct_path = os.path.join(args.out_dir, 'OPS_cell_counts_per_construct.csv')
    gene_path = os.path.join(args.out_dir, 'OPS_cell_counts_per_gene.csv')
    per_construct.sort_values('construct_barcode').to_csv(construct_path, index=False)
    per_gene.sort_values('gene').to_csv(gene_path, index=False)

    print(f'\nwrote {construct_path}  ({len(per_construct):,} constructs)')
    print(f'wrote {gene_path}  ({len(per_gene):,} perturbations)')
    print(f'total cells in tables: {per_construct.cell_count.sum():,}')


if __name__ == '__main__':
    main()
