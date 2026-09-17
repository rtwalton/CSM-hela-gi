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

**Outputs:**
- `figures/cell_coverage/PerturbSeq_cell_coverage_histogram.pdf`
- `figures/cell_coverage/PerturbSeq_cell_coverage_histogram_per_construct.pdf`

**Dependencies:** pandas, numpy, matplotlib, seaborn
