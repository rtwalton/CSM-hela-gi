# 00_PS_preprocessing — Perturb-seq Preprocessing

Quality control, demultiplexing, normalization, and per-perturbation splitting of 10X 5′-capture Perturb-seq data (gene expression + CRISPR guide RNA detection).

---

## `01_perturbseq_fastq_demux_analysis.ipynb`

Initial QC of demultiplexed FASTQ output from the 10X 5′ library.

**Operations:**
- Guide RNA demultiplexing QC
- Library complexity assessment
- Construct and cell barcode validation

---

## `02_perturbseq_GEX_and_CRISPR_QC.ipynb`

Comprehensive per-cell QC of gene expression (GEX) and CRISPR guide data.

**Inputs:** Raw 10X feature-barcode matrices (GEX + CRISPR counts per cell barcode)

**Operations:**
1. Load data across GEM (Gel Bead-in-Emulsion) groups
2. Map construct identities to cell barcodes
3. Compute QC metrics: nUMI (RNA), nUMI (CRISPR), doublet scores
4. Assign perturbation targets based on guide RNA UMI counts
5. Filter low-quality cells (low UMI, doublets, multi-guide cells)
6. Exploratory plots: rank plots, UMAP/PCA colored by target

**Output:** Processed AnnData objects with QC annotations and perturbation assignments

---

## `03_perturbseq_preprocessing.ipynb`

Merges GEM groups and normalizes data for downstream analysis.

**Operations:**
1. Concatenate per-GEM group data into a single AnnData
2. Normalize and z-score gene expression
3. Aggregate single-cell data by perturbation target
4. Write per-perturbation h5ad files

**Output:** `per_perturbation/target.*.h5ad`

---

## `04_perturbseq_split_by_perturbation.py`

Parallelized splitting of Perturb-seq data by perturbation target.

**Inputs:** Preprocessed h5ad files per GEM group: `xRW192/preprocessing/*.h5ad`

**Operations:**
- Partitions AnnData by target column using `splitby_ad()`
- Spawns one process per unique target (multiprocessing Pool)
- Merges GEM groups per target by concatenation; removes intermediate files

**Output:** `per_perturbation/target.<TARGET>.h5ad` (one file per gene target)

**Dependencies:** anndata, multiprocessing

---

## `05_perturbseq_aggregate_by_perturbation.ipynb`

Creates pseudobulk (construct-level and gene-level) aggregated representations.

**Inputs:** Single-cell h5ad files split by target

**Operations:**
1. Sum counts per guide RNA construct → pseudobulk samples
2. Average pseudobulk samples within each gene target
3. Produce both single-cell and pseudobulk AnnData objects

**Output:** Aggregated AnnData files at construct and gene granularity

---

## `06_Perturbseq_energy_distance.ipynb`

Computes energy distances for Perturb-seq transcriptomic profiles relative to intergenic controls.

**Operations:**
1. Load all per-perturbation single-cell Perturb-seq files
2. Map construct IDs to gene targets using design file
3. Pool intergenic controls into a single CONTROL group
4. Fit 50-component PCA on z-scored gene expression; transform all cells
5. Compute squared Euclidean distances from control cell population

**Output:** `datasets/Perturbseq_edist_from_control.csv`

**Dependencies:** pandas, numpy, anndata, scanpy, scperturb, sklearn

---

## `07_recover_recombinant_cells.py` / `08_recombinant_gex.py`

Recover and characterize recombined dual-guide cells (guide pairs that do not match any designed
construct) from the cellranger outputs, then compare their gene expression to designed constructs.

---

## `09_perturbseq_cell_coverage_histograms.ipynb`

Perturb-seq analogue of `analysis/01_OPS/08_OPS_cell_coverage_histograms.ipynb`: distribution of
cells recovered per perturbation, at both the construct and gene-target level, split into
single-gene targets, combination targets, and controls.

**Inputs:** `datasets/cell_count_summaries/PerturbSeq_cell_counts_per_{construct,gene}.csv`
(built by `10_perturbseq_cell_count_summaries.py`)

**Outputs:**
- `figures/cell_coverage/PerturbSeq_cell_coverage_histogram.pdf`
- `figures/cell_coverage/PerturbSeq_cell_coverage_histogram_per_construct.pdf`

**Dependencies:** pandas, numpy, matplotlib, seaborn

---

## `10_perturbseq_cell_count_summaries.py`

Builds the Perturb-seq cell count summary tables the coverage histograms read. Counts rows of
`obs` per `construct_id` across the 1441 per-target single-cell h5ads in
`/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells` (24 GEM groups). Reads `obs` only,
via h5py rather than anndata, because the expression matrices total ~299G.

**Dual-guide cells only** — cells with one detected guide are dropped (784,543 → 645,354),
matching the `PS-dual-guide-only` re-run. Note `single_guide` is a *string* categorical
('True'/'False'), so `obs['single_guide'] == False` silently matches nothing; the script
compares as a string and asserts equivalence with `num_features == 1`.

Each control spacer is kept as its own construct: the per-target files already name them
individually (`INTERGENIC_CONTROL-v1`, `NONTARGETING_CONTROL-v1`, `OR10A2-v1`; 298 total),
so the `*_pseudogene_NN` pooling the older tables applied is simply not performed. The design
file's `category` column is carried through to both tables for downstream control detection.

**Inputs:**
- `/mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells/target.*.h5ad`
- `datasets/HeLa_combo_library_design.20240624-115737.csv`

**Outputs:** `datasets/cell_count_summaries/PerturbSeq_cell_counts_per_{construct,gene}.csv`
(5,975 constructs / 1,441 perturbations, 645,354 dual-guide cells)

**Dependencies:** pandas, numpy, h5py, tqdm

---

## `11b_ps_preprocessing_sankey_dual_guide_table.py` / `11_ps_preprocessing_sankey_dual_guide.py`

Flow diagram of where cells are lost in preprocessing, for the dual-guide-only branch
(1,279,404 CellRanger-called → 645,354 dual-guide cells). Run `11b` first: it tabulates the
node values into a CSV, which `11` then renders. Node values through the pair-correctness split
are reproduced from `figures/PS_preprocessing_QC/ps_preprocessing_sankey_data.md`; unlike that
master figure, singlets are a discard branch here, since this branch requires both designed
sgRNAs to be called.

The terminal count is measured **per cell** over the per-target h5ads with
`single_guide == 'False'`, so it matches `10_perturbseq_cell_count_summaries.py` exactly.
Note it does *not* match `datasets/PS/construct_averaged.h5ad` `obs['cell_count'].sum()`
(645,353): that pseudobulk object has no row for `PRELID3B_PRELID3A_v6_6`, whose single
dual-guide cell cannot form a profile. Both numbers are right for their own purpose — use the
per-cell count for cell-flow and coverage figures, the pseudobulk sum for pseudobulk analyses.

**Inputs:**
- `figures/PS_preprocessing_QC/ps_preprocessing_sankey_data.md` (node values, transcribed as constants)
- `figures/PS_preprocessing_QC/ps_preprocessing_sankey_dual_guide_data.csv` (written by `11b`, read by `11`)

**Outputs:**
- `figures/PS_preprocessing_QC/ps_preprocessing_sankey_dual_guide_data.csv`
- `figures/PS_preprocessing_QC/ps_preprocessing_sankey_dual_guide.{pdf,png}`

**Dependencies:** pandas, plotly, kaleido
