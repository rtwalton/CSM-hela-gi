"""Guide-dose / guide-call analysis helpers: why dual-guide calls beat single-guide calls.

Supports three tests:
  1. is the dual > single advantage explained by guide (CRISPR) UMI depth?
  2. what is the relationship between guide expression and perturbation efficacy?
  3. do known-recombined cells behave like the genotype they actually carry?

Design notes that are easy to get wrong (measured, not assumed):
  * ``obs['num_umis']`` is a pipe-joined STRING ('393|1989'); single-guide cells hold one bare value.
  * arm -> targeted gene ALTERNATES by construct version, so it must be joined from the design
    file. Inferring it from the order of GENE1_GENE2 in the target name scrambles the assignment.
  * ``spacer_1_target``/``spacer_2_target`` are NaN for every Gene_Set=='SINGLE' construct; those
    resolve via target_spacer_pos instead. A map built only on spacer_N_target silently drops all
    360 single-gene targets.
  * the per-cell knockdown readout is depth-normalized log2CPTT from layers['counts'], NOT the
    z-scored X. X is z-scored per gene against controls but is not depth-normalized, and the
    within-cell guide-dose effect is invisible on it (p=0.41 vs p<0.001 on log2CPTT).

Stdlib + numpy/pandas at import so this loads in any of the project envs; anndata/scipy lazily.
Run with /mnt/disks/ops1/sc_env4/bin/python3.
"""
import os
from glob import glob

import numpy as np
import pandas as pd

import ps_config

# ---------------------------------------------------------------------------
# paths / constants
# ---------------------------------------------------------------------------

DESIGN_CSV = '/mnt/disks/ops1/CSM-hela-gi/datasets/HeLa_combo_library_design.20240624-115737.csv'
FEATURE_REF_CSV = '/mnt/disks/ops1/CSM-hela-gi/datasets/PS/feature_reference/feature_reference.csv'

# scratch/data root for this analysis; ops1 is ~84% full and hela-gi/PerturbSeq is guard-protected
DATA_ROOT = '/mnt/disks/ps1/guide_dose'
TABLE_DIR = f'{DATA_ROOT}/tables'

# the 13 gold-standard synthetic-lethal DKOs used by 04_DGE_guide_call_comparison.ipynb
GOLD_STANDARD_DKOS = [
    'CNOT8_CNOT7', 'PITPNA_PITPNB', 'TIAL1_TIA1', 'SAR1A_SAR1B', 'PTP4A1_PTP4A2',
    'GSK3B_GSK3A', 'CSNK2A1_CSNK2A2', 'CSNK1D_CSNK1E', 'MAPK3_MAPK1',
    'ARFGEF1_ARFGEF2', 'HDAC1_HDAC2', 'ASF1A_ASF1B', 'SLC25A28_SLC25A37',
]

CONTROL_GENE = 'ctrl'


def ensure_dirs():
    os.makedirs(TABLE_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# construct / arm -> gene mapping
# ---------------------------------------------------------------------------

def construct_prefix(feature_id):
    """'HDAC1_HDAC2_v1_1-sgRNA_1' -> 'HDAC1_HDAC2_v1_1'.

    rsplit, not split: '-'.split truncates hyphenated gene names (H3-3A, KRTAP2-3, KRTAP9-8)
    which is what the shipped correct_pair test does.
    """
    return feature_id.rsplit('-', 1)[0]


def feature_arm(feature_id):
    """'HDAC1_HDAC2_v1_1-sgRNA_2' -> 2."""
    return int(feature_id.rsplit('-sgRNA_', 1)[1])


def load_design(design_csv=DESIGN_CSV):
    """Design table with a construct_id column matching obs['construct_id'].

    Two targets (OR4F29, OR4F4) exist as two physically distinct constructs sharing the naive
    construct_id -- once as a screen hit and once as an OR_CONTROL, with different iBARs and
    spacers. The pipeline disambiguated these by giving the OR_CONTROL copy a distinct trailing
    index (OR4F29_v1_5, OR4F4_v1_5), which is what appears in the CellRanger feature reference.
    Reproduce that here by re-suffixing collided rows, so all 12000 arms resolve; dropping them
    would silently lose real constructs.
    """
    des = pd.read_csv(design_csv)
    ver = des['target_version'].astype(int).astype(str)
    des['construct_id'] = des['target'].astype(str) + '_v' + ver + '_' + ver

    dup = des['construct_id'].duplicated(keep=False)
    if dup.any():
        # per target, number the collided copies past the highest existing version index
        for cid, grp in des[dup].groupby('construct_id', sort=True):
            target = grp['target'].iloc[0]
            n_ver = int((des['target'] == target).sum())
            # keep the first (screen-hit) copy as-is; re-suffix the rest
            for k, idx in enumerate(grp.index[1:], start=0):
                v = grp.loc[idx, 'target_version']
                des.loc[idx, 'construct_id'] = f'{target}_v{int(v)}_{n_ver + k}'

    still = des['construct_id'].duplicated(keep=False)
    if still.any():
        raise ValueError(
            'load_design: construct_id still ambiguous for '
            f'{sorted(des.loc[still, "construct_id"].unique())}'
        )
    return des


def load_arm_map(design_csv=DESIGN_CSV):
    """Long table: one row per (construct_id, arm) with the gene that arm targets.

    Three resolution branches, because the design file stores them differently:
      * combinations (Gene_Set not null, != 'SINGLE') -> spacer_{arm}_target
      * single-gene  (Gene_Set == 'SINGLE')           -> target if target_spacer_pos == arm
                                                          else CONTROL_GENE
      * pure controls (Gene_Set null)                 -> CONTROL_GENE
    """
    des = load_design(design_csv)

    is_single = des['Gene_Set'].astype(str) == 'SINGLE'
    is_ctrl = des['Gene_Set'].isna()
    is_combo = ~is_single & ~is_ctrl

    rows = []
    for arm in (1, 2):
        gene = pd.Series(index=des.index, dtype=object)
        gene[is_combo] = des.loc[is_combo, f'spacer_{arm}_target']
        gene[is_single] = np.where(
            des.loc[is_single, 'target_spacer_pos'].astype(float) == arm,
            des.loc[is_single, 'target'], CONTROL_GENE,
        )
        gene[is_ctrl] = CONTROL_GENE
        rows.append(pd.DataFrame({
            'construct_id': des['construct_id'].to_numpy(),
            'target': des['target'].to_numpy(),
            'arm': arm,
            'gene': gene.to_numpy(),
            'spacer': des[f'spacer_{arm}'].to_numpy(),
            'ibar': des[f'iBAR_{arm}'].to_numpy(),
            'gene_set': des['Gene_Set'].to_numpy(),
            'category': des['category'].to_numpy(),
        }))
    arm_map = pd.concat(rows, ignore_index=True)

    # a spacer that maps to more than one gene cannot be attributed cleanly
    amb = (arm_map[arm_map['gene'] != CONTROL_GENE]
           .groupby('spacer')['gene'].nunique())
    arm_map['ambiguous_spacer'] = arm_map['spacer'].isin(amb[amb > 1].index)

    if arm_map['gene'].isna().any():
        n = int(arm_map['gene'].isna().sum())
        raise ValueError(f'load_arm_map: {n} arms failed to resolve to a gene')
    return arm_map


def validate_arm_map(arm_map, feature_ref_csv=FEATURE_REF_CSV):
    """Cross-check (construct_id, arm) -> iBAR against the CellRanger feature reference.

    Joins on iBAR SEQUENCE rather than on the id string, so hyphenated gene names cannot
    cause a spurious mismatch. Returns a dict of counts for logging.
    """
    fr = pd.read_csv(feature_ref_csv)
    fr['construct_id'] = fr['id'].map(construct_prefix)
    fr['arm'] = fr['id'].map(feature_arm)

    merged = fr.merge(arm_map[['construct_id', 'arm', 'ibar']],
                      on=['construct_id', 'arm'], how='left')
    matched = (merged['sequence'] == merged['ibar'])
    return {
        'n_features': len(fr),
        'n_joined': int(merged['ibar'].notna().sum()),
        'n_sequence_match': int(matched.sum()),
        'n_sequence_mismatch': int((merged['ibar'].notna() & ~matched).sum()),
        'n_unjoined': int(merged['ibar'].isna().sum()),
        'n_ibar_unique': int(fr['sequence'].nunique()),
    }


def arm_gene_lookup(arm_map):
    """{(construct_id, arm): gene} for fast per-cell lookup."""
    return dict(zip(zip(arm_map['construct_id'], arm_map['arm']), arm_map['gene']))


# ---------------------------------------------------------------------------
# guide UMI parsing
# ---------------------------------------------------------------------------

def parse_num_umis(obs):
    """Split obs['num_umis'] / obs['feature_call'] into per-arm columns.

    Returns a DataFrame indexed like obs with:
      umi_arm1, umi_arm2   UMIs keyed by the arm each feature actually is (NaN if not detected)
      umi_max, umi_min, umi_total
      arm_called           for single-guide cells, which arm was seen (NaN for dual)
      is_dual              both arms of the same construct detected
    umi_max is the like-for-like matching scale: for a single-guide cell the sole value IS its max,
    whereas umi_total is mechanically ~2x inflated for dual cells.
    """
    calls = obs['feature_call'].astype(str).str.split('|')
    umis = obs['num_umis'].astype(str).str.split('|')

    n = len(obs)
    umi_arm = {1: np.full(n, np.nan), 2: np.full(n, np.nan)}
    arm_called = np.full(n, np.nan, dtype=object)

    for i, (fs, us) in enumerate(zip(calls, umis)):
        for f, u in zip(fs, us):
            arm = feature_arm(f)
            umi_arm[arm][i] = float(u)
        if len(fs) == 1:
            arm_called[i] = feature_arm(fs[0])

    out = pd.DataFrame({
        'umi_arm1': umi_arm[1],
        'umi_arm2': umi_arm[2],
        'arm_called': arm_called,
    }, index=obs.index)
    both = out[['umi_arm1', 'umi_arm2']]
    out['umi_max'] = both.max(axis=1)
    out['umi_min'] = both.min(axis=1)
    out['umi_total'] = both.sum(axis=1)
    out['is_dual'] = (obs['single_guide'].astype(str) == 'False').to_numpy()
    return out


# ---------------------------------------------------------------------------
# per-cell knockdown readout
# ---------------------------------------------------------------------------

def log2cptt(adata, genes, layer='counts'):
    """Depth-normalized log2(counts/total*1e4 + 1) for `genes`, as a DataFrame.

    The size factor is recomputed from the layer: obs['total_counts'] was computed before a
    gene filter and disagrees by ~0.03%.

    Column-slices the needed genes ONCE as a batch, not one at a time: `layers[layer]` is often
    a CSR sparse matrix (row-optimized), and repeated single-column M[:, j] slicing on CSR is
    O(nnz) per call -- for ~700+ genes this took minutes instead of seconds (confirmed: a run
    that should finish in seconds was still running after 190s before this fix).
    """
    import scipy.sparse as sp

    M = adata.layers[layer]
    rows = np.asarray(M.sum(axis=1)).ravel() if sp.issparse(M) else np.asarray(M.sum(axis=1))
    rows = np.where(rows > 0, rows, np.nan)

    valid = [g for g in genes if g is not None and g != CONTROL_GENE and g in adata.var_names]
    if not valid:
        return pd.DataFrame(index=adata.obs_names), rows

    gene_pos = adata.var_names.get_indexer(valid)
    if sp.issparse(M):
        block = M[:, gene_pos]
        block = np.asarray(block.todense())  # one conversion for the whole block, not per-gene
    else:
        block = np.asarray(M[:, gene_pos])
    vals = np.log2(block / rows[:, None] * 1e4 + 1.0)
    out = {g: vals[:, i] for i, g in enumerate(valid)}
    return pd.DataFrame(out, index=adata.obs_names), rows


def zscored(adata, genes):
    """Per-gene z-scored X (the pipeline's native scale) for `genes`."""
    out = {}
    for g in genes:
        if g is None or g == CONTROL_GENE or g not in adata.var_names:
            continue
        out[g] = np.asarray(adata[:, g].X).ravel()
    return pd.DataFrame(out, index=adata.obs_names)


def control_baseline(genes, n_constructs=None, layer='counts', seed=0):
    """Mean log2CPTT per (sample_ID, gene) across pooled INTERGENIC_CONTROL cells.

    Knockdown is then expressed as a delta against a GEM-matched control, mirroring the
    GEM-internal-control logic used to build X but keeping depth normalization explicit.
    """
    import anndata as ad

    genes = [g for g in dict.fromkeys(genes) if g and g != CONTROL_GENE]
    paths = sorted(glob(f'{ps_config.PS_CELLS_DIR}/target.INTERGENIC_CONTROL-*.h5ad'))
    if n_constructs is not None:
        rng = np.random.default_rng(seed)
        paths = list(rng.choice(paths, size=min(n_constructs, len(paths)), replace=False))

    frames = []
    for p in paths:
        a = ad.read_h5ad(p)
        present = [g for g in genes if g in a.var_names]
        if not present:
            continue
        lc, _ = log2cptt(a, present, layer=layer)
        lc['sample_ID'] = a.obs['sample_ID'].astype(str).to_numpy()
        frames.append(lc)
        del a

    allc = pd.concat(frames, ignore_index=True)
    per_sample = allc.groupby('sample_ID').mean(numeric_only=True)
    overall = allc.drop(columns='sample_ID').mean(numeric_only=True)
    return per_sample, overall


# ---------------------------------------------------------------------------
# per-cell master table
# ---------------------------------------------------------------------------

_OBS_KEEP = [
    'sample_ID', 'target', 'construct_id', 'num_features', 'feature_call', 'num_umis',
    'single_guide', 'total_counts', 'n_genes_by_counts', 'pct_counts_mt',
]


def build_cell_table(targets, arm_map=None, baseline_per_sample=None, baseline_overall=None):
    """One row per cell, arm-resolved: guide UMIs + knockdown of each arm's OWN target gene.

    Emits both readouts (log2CPTT and z-scored X) for every arm so that any headline result
    can be reported on both -- they disagree for the within-cell guide-dose test.
    """
    import anndata as ad

    if arm_map is None:
        arm_map = load_arm_map()
    lookup = arm_gene_lookup(arm_map)
    amb = set(arm_map.loc[arm_map['ambiguous_spacer'], 'spacer'])
    spacer_of = dict(zip(zip(arm_map['construct_id'], arm_map['arm']), arm_map['spacer']))

    frames = []
    for t in targets:
        path = ps_config.cells_path(t)
        if not os.path.exists(path):
            print(f'  [skip] no h5ad for {t}')
            continue
        a = ad.read_h5ad(path)
        obs = a.obs

        cid = obs['construct_id'].astype(str).to_numpy()
        g1 = np.array([lookup.get((c, 1)) for c in cid], dtype=object)
        g2 = np.array([lookup.get((c, 2)) for c in cid], dtype=object)

        genes = [g for g in set(list(g1) + list(g2)) if g and g != CONTROL_GENE]
        lc, depth = log2cptt(a, genes)
        zs = zscored(a, genes)

        def pick(frame, genes_arr, default=np.nan):
            vals = np.full(len(obs), default, dtype=float)
            for g in set(genes_arr):
                if g is None or g == CONTROL_GENE or g not in frame.columns:
                    continue
                m = (genes_arr == g)
                vals[m] = frame[g].to_numpy()[m]
            return vals

        tbl = pd.DataFrame(index=obs.index)
        for c in _OBS_KEEP:
            if c in obs.columns:
                tbl[c] = obs[c].astype(str) if str(obs[c].dtype) == 'category' else obs[c].to_numpy()
        tbl = tbl.join(parse_num_umis(obs))

        tbl['arm1_gene'] = g1
        tbl['arm2_gene'] = g2
        tbl['arm1_spacer'] = [spacer_of.get((c, 1)) for c in cid]
        tbl['arm2_spacer'] = [spacer_of.get((c, 2)) for c in cid]
        tbl['ambiguous_spacer'] = [
            (spacer_of.get((c, 1)) in amb) or (spacer_of.get((c, 2)) in amb) for c in cid
        ]
        tbl['kd_arm1'] = pick(lc, g1)
        tbl['kd_arm2'] = pick(lc, g2)
        tbl['z_arm1'] = pick(zs, g1)
        tbl['z_arm2'] = pick(zs, g2)
        tbl['log_depth'] = np.log2(depth)

        # detected / undetected arm for single-guide cells (the P1 test)
        called = tbl['arm_called'].to_numpy()
        det_is1 = (called == 1)
        det_is2 = (called == 2)
        for pre in ('kd', 'z'):
            det = np.full(len(tbl), np.nan)
            oth = np.full(len(tbl), np.nan)
            a1 = tbl[f'{pre}_arm1'].to_numpy()
            a2 = tbl[f'{pre}_arm2'].to_numpy()
            det[det_is1] = a1[det_is1]; oth[det_is1] = a2[det_is1]
            det[det_is2] = a2[det_is2]; oth[det_is2] = a1[det_is2]
            tbl[f'{pre}_detected'] = det
            tbl[f'{pre}_undetected'] = oth
        tbl['detected_gene'] = np.where(det_is1, g1, np.where(det_is2, g2, None))
        tbl['undetected_gene'] = np.where(det_is1, g2, np.where(det_is2, g1, None))

        frames.append(tbl)
        del a
        print(f'  {t}: {len(tbl)} cells ({int(tbl.is_dual.sum())} dual)')

    out = pd.concat(frames)
    out.index.name = 'cell_ID'

    if baseline_per_sample is not None:
        out = add_kd_delta(out, baseline_per_sample, baseline_overall)
    return out


def add_kd_delta(tbl, baseline_per_sample, baseline_overall):
    """Center each arm's log2CPTT against the GEM-matched intergenic-control mean for that gene."""
    def delta(gene_col, val_col):
        genes = tbl[gene_col].to_numpy()
        samples = tbl['sample_ID'].astype(str).to_numpy()
        base = np.full(len(tbl), np.nan)
        for g in set(genes):
            if g is None or g == CONTROL_GENE:
                continue
            m = (genes == g)
            if g in baseline_per_sample.columns:
                per = baseline_per_sample[g]
                base[m] = np.array([per.get(s, baseline_overall.get(g, np.nan))
                                    for s in samples[m]], dtype=float)
            elif baseline_overall is not None and g in baseline_overall.index:
                base[m] = baseline_overall[g]
        return tbl[val_col].to_numpy() - base

    for arm in ('arm1', 'arm2'):
        tbl[f'kd_delta_{arm}'] = delta(f'{arm}_gene', f'kd_{arm}')
    tbl['kd_delta_mean'] = tbl[['kd_delta_arm1', 'kd_delta_arm2']].mean(axis=1)
    if 'detected_gene' in tbl.columns:
        tbl['kd_delta_detected'] = delta('detected_gene', 'kd_detected')
        tbl['kd_delta_undetected'] = delta('undetected_gene', 'kd_undetected')
    return tbl


# ---------------------------------------------------------------------------
# matching + inference
# ---------------------------------------------------------------------------

def add_umi_bins(tbl, col='umi_max', width=1.0):
    """Unit-width log2 bins of the guide-UMI matching variable."""
    lu = np.log2(tbl[col].to_numpy(dtype=float))
    tbl = tbl.copy()
    tbl['log2_' + col] = lu
    tbl['umi_bin'] = pd.Series(np.floor(lu / width), index=tbl.index).astype('Int64')
    return tbl


def stratum_weighted_difference(tbl, value_col, group_col='is_dual',
                                strata=('target', 'construct_id', 'umi_bin')):
    """Harmonic-weighted difference of means (dual - single) across overlapping strata.

    w_s = 2/(1/n_a + 1/n_b) is the variance-optimal weight for a stratified difference and uses
    every cell in every overlapping stratum, rather than discarding the surplus arm.
    Returns (estimate, per-stratum frame).
    """
    d = tbl.dropna(subset=[value_col]).copy()
    rows = []
    for key, g in d.groupby(list(strata), observed=True):
        a = g.loc[g[group_col], value_col]
        b = g.loc[~g[group_col], value_col]
        if len(a) == 0 or len(b) == 0:
            continue
        w = 2.0 / (1.0 / len(a) + 1.0 / len(b))
        rows.append(dict(zip(strata, key if isinstance(key, tuple) else (key,)),
                         n_dual=len(a), n_single=len(b),
                         mean_dual=a.mean(), mean_single=b.mean(),
                         diff=a.mean() - b.mean(), weight=w))
    per = pd.DataFrame(rows)
    if per.empty:
        return np.nan, per
    est = np.average(per['diff'], weights=per['weight'])
    return est, per


def stratum_weighted_difference_fast(tbl, value_col, group_col='is_dual',
                                     strata=('target', 'construct_id', 'umi_bin')):
    """Scalar-only, factorized version of stratum_weighted_difference.

    Same estimator, but built for repeated calls (e.g. inside a 2000-iteration cluster
    bootstrap): a full multi-key pandas groupby costs ~0.2-0.3s on ~10k rows and dominates the
    bootstrap runtime (2000 x 0.2s ~= 400s, confirmed). Factorizing the strata into a single
    integer code and using np.bincount is the same aggregation without groupby's per-group
    Python object overhead.
    """
    d = tbl.dropna(subset=[value_col])
    if d.empty:
        return np.nan

    codes = pd.factorize(pd._libs.lib.fast_zip([d[c].to_numpy() for c in strata]))[0]
    is_a = d[group_col].to_numpy().astype(bool)
    v = d[value_col].to_numpy()
    n_codes = codes.max() + 1 if len(codes) else 0
    if n_codes == 0:
        return np.nan

    n_a = np.bincount(codes[is_a], minlength=n_codes)
    n_b = np.bincount(codes[~is_a], minlength=n_codes)
    sum_a = np.bincount(codes[is_a], weights=v[is_a], minlength=n_codes)
    sum_b = np.bincount(codes[~is_a], weights=v[~is_a], minlength=n_codes)

    valid = (n_a > 0) & (n_b > 0)
    if not valid.any():
        return np.nan
    mean_a = sum_a[valid] / n_a[valid]
    mean_b = sum_b[valid] / n_b[valid]
    w = 2.0 / (1.0 / n_a[valid] + 1.0 / n_b[valid])
    return float(np.average(mean_a - mean_b, weights=w))


def permutation_test(tbl, value_col, group_col='is_dual',
                     strata=('target', 'construct_id', 'umi_bin'),
                     n_perm=10000, seed=0):
    """Exact randomization test: permute group labels WITHIN stratum.

    Tests "no dual/single difference at matched guide UMI" with no distributional assumption.
    Vectorized across strata: within a stratum of size m with n1 in group A, a fixed harmonic
    weight w = 2/(1/n1+1/n2) applies to every permutation, and the permuted group-A mean is
    computed by a matrix product against random 0/1 assignment columns -- no per-permutation
    Python loop over cells.
    """
    rng = np.random.default_rng(seed)
    d = tbl.dropna(subset=[value_col]).copy()
    obs_est, _ = stratum_weighted_difference(d, value_col, group_col, strata)

    vals = d[value_col].to_numpy()
    lab = d[group_col].to_numpy()

    num = np.zeros(n_perm)
    den = 0.0
    for _, g in d.groupby(list(strata), observed=True):
        gi = g.index
        v = vals[d.index.get_indexer(gi)]
        n1 = int(lab[d.index.get_indexer(gi)].sum())
        m = len(v)
        if n1 == 0 or n1 == m:
            continue
        w = 2.0 / (1.0 / n1 + 1.0 / (m - n1))
        den += w
        # for each permutation, draw which n1 of the m cells fall in group 1
        ranks = rng.random((n_perm, m)).argsort(axis=1)
        group1_mask = ranks < n1
        mean1 = (v[None, :] * group1_mask).sum(axis=1) / n1
        mean0 = (v[None, :] * ~group1_mask).sum(axis=1) / (m - n1)
        num += w * (mean1 - mean0)

    null = num / den if den else np.full(n_perm, np.nan)
    p = (np.sum(np.abs(null) >= abs(obs_est)) + 1) / (n_perm + 1)
    return obs_est, p, null


def cluster_bootstrap(tbl, stat_fn, cluster_col='construct_id', n_boot=2000, seed=0):
    """Bootstrap resampling CLUSTERS (constructs), not cells.

    Cells in a construct share an iBAR, a spacer pair and a cutting efficiency, so the construct
    is the real replicate unit; a cell-level bootstrap understates the CI.
    """
    rng = np.random.default_rng(seed)
    clusters = tbl[cluster_col].dropna().unique()
    by = {c: g for c, g in tbl.groupby(cluster_col, observed=True)}
    out = []
    for _ in range(n_boot):
        pick = rng.choice(clusters, size=len(clusters), replace=True)
        boot = pd.concat([by[c] for c in pick if c in by])
        try:
            out.append(stat_fn(boot))
        except Exception:
            out.append(np.nan)
    return np.array(out, dtype=float)


def matched_subsample(tbl, group_col='is_dual',
                      strata=('target', 'construct_id', 'umi_bin'), seed=0):
    """1:1-ish matched cell set: within each stratum keep min(n_dual, n_single) of each arm.

    Only for plotting / illustrating the matched support -- the primary estimator uses all cells
    via stratum_weighted_difference.
    """
    rng = np.random.default_rng(seed)
    keep = []
    for _, g in tbl.groupby(list(strata), observed=True):
        a = g.index[g[group_col]].to_numpy()
        b = g.index[~g[group_col]].to_numpy()
        k = min(len(a), len(b))
        if k == 0:
            continue
        keep.extend(rng.choice(a, k, replace=False))
        keep.extend(rng.choice(b, k, replace=False))
    return tbl.loc[keep]


def standardized_mean_diff(tbl, cols, group_col='is_dual'):
    """Covariate balance before/after matching."""
    rows = []
    a = tbl[tbl[group_col]]
    b = tbl[~tbl[group_col]]
    for c in cols:
        x, y = a[c].astype(float), b[c].astype(float)
        sd = np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2)
        rows.append(dict(covariate=c, mean_dual=x.mean(), mean_single=y.mean(),
                         smd=(x.mean() - y.mean()) / sd if sd else np.nan))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# within-cell paired arm design (the confound-free guide-dose test)
# ---------------------------------------------------------------------------

def within_cell_arm_pairs(tbl, readout='kd'):
    """Long per-(cell, arm) frame for dual cells, plus the paired within-cell contrast.

    Each cell contributes both arms, so every cell-level covariate (depth, cell cycle, mito,
    GEM group, ambient RNA) differences out. Returns (long, paired).
    """
    d = tbl[tbl['is_dual']].copy()
    cols = [f'{readout}_arm1', f'{readout}_arm2']
    d = d.dropna(subset=cols + ['umi_arm1', 'umi_arm2'])

    long = pd.concat([
        pd.DataFrame({
            'cell_ID': d.index, 'target': d['target'], 'construct_id': d['construct_id'],
            'sample_ID': d['sample_ID'], 'arm': arm,
            'gene': d[f'arm{arm}_gene'], 'spacer': d[f'arm{arm}_spacer'],
            'umi': d[f'umi_arm{arm}'], 'value': d[f'{readout}_arm{arm}'],
            'log_depth': d['log_depth'],
        }) for arm in (1, 2)
    ], ignore_index=True)
    long['log2_umi'] = np.log2(long['umi'])

    hi_is_1 = (d['umi_arm1'] > d['umi_arm2']).to_numpy()
    v1 = d[f'{readout}_arm1'].to_numpy(); v2 = d[f'{readout}_arm2'].to_numpy()
    u1 = d['umi_arm1'].to_numpy(); u2 = d['umi_arm2'].to_numpy()
    paired = pd.DataFrame({
        'target': d['target'].to_numpy(), 'construct_id': d['construct_id'].to_numpy(),
        'value_hi_umi': np.where(hi_is_1, v1, v2),
        'value_lo_umi': np.where(hi_is_1, v2, v1),
        'umi_hi': np.where(hi_is_1, u1, u2),
        'umi_lo': np.where(hi_is_1, u2, u1),
        'gene_hi': np.where(hi_is_1, d['arm1_gene'], d['arm2_gene']),
        'gene_lo': np.where(hi_is_1, d['arm2_gene'], d['arm1_gene']),
        'value_arm1': v1, 'value_arm2': v2, 'umi_arm1': u1, 'umi_arm2': u2,
    }, index=d.index)
    paired['d_value'] = paired['value_hi_umi'] - paired['value_lo_umi']
    paired['d_log2_umi'] = np.log2(paired['umi_hi']) - np.log2(paired['umi_lo'])
    return long, paired


def partial_spearman(x, y, covar):
    """Spearman correlation of x,y after residualizing both on covar (rank-based)."""
    from scipy import stats

    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(covar)
    rx, ry, rc = (stats.rankdata(v[m]) for v in (x, y, covar))
    A = np.column_stack([np.ones(rx.size), rc])
    ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    r = stats.pearsonr(ex, ey)
    return r.statistic, r.pvalue, int(m.sum())


# ---------------------------------------------------------------------------
# mixture / contamination arithmetic
# ---------------------------------------------------------------------------

def mixture_fraction(kd_single, kd_dual, kd_control):
    """Fraction of single-guide cells behaving as if the second arm were absent.

    f = (KD_single - KD_dual) / (KD_control - KD_dual); 0 => indistinguishable from dual,
    1 => fully unperturbed for that arm.
    """
    denom = kd_control - kd_dual
    return np.nan if denom == 0 else (kd_single - kd_dual) / denom
