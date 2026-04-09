# 00_OPS_preprocessing — OPS Data Preprocessing

Splits and prepares Optical Pooled Screening (OPS) morphological feature data for downstream per-perturbation analysis.

---

## `01_split_by_perturbation.ipynb`

Partitions the cell × feature parquet files into per-perturbation subsets to allow fast, memory-efficient loading in downstream notebooks.

**Inputs:**
- `brieflow_output/aggregate/parquets/CeCl-all_ChCo-DAPI_...__aligned.parquet` — PCA-transformed features (~2.3M cells × ~1,600 PCA dims)
- `brieflow_output/aggregate/parquets/CeCl-all_ChCo-DAPI_...__features_singlecell.parquet` — raw morphological features (~2.3M cells × ~4,100 features)

**Operations:**
1. Load full dataset into memory (~500 GB RAM required)
2. Group by `gene_symbol_0` column (1,441 unique targets)
3. Write each group to `per_perturbation/<TARGET>/<filename>.parquet`

**Output:** `brieflow_output/aggregate/parquets/per_perturbation/<TARGET>/<filename>.parquet`

---

## `02_montage_prep.ipynb`

Updates stale image path references in montage metadata files for phase-contrast (PH) microscopy images.

**Inputs:** ~5,994 metadata TSV files from `/mnt/disks/ps1/montage_data/Interphase__montage_data/`

**Operations:**
- Rewrites `image_path` column to new format:
  `/mnt/disks/ps1/hela_combo_ph_images/plate_{plate}/20X_{well}_Tile-{tile}.corrected.tif`

**Output:** Updated TSV files in-place.

---

## `03_OPS_energy_distance.ipynb`

Computes energy distance between each perturbation's cell population and intergenic controls in PCA space, providing a scalar phenotypic divergence score.

**Inputs:**
- OPS parquet data (PCA coordinates, `X_pca`)
- Design file: `datasets/BK_HeLa_enrichment_counts_filt.20241023-135444.csv`
- iBAR barcode → gene mapping from 10X feature reference

**Operations:**
1. Sample ~100k cells and fit 50-component PCA; transform full dataset
2. Compute squared Euclidean distance from intergenic control centroid
3. Apply `scperturb.edist_to_control()` for normalized energy distance

**Output:** `datasets/OPS_edist_from_control.csv`

---

## `03_calculate_energy_distance.py`

Script equivalent of the energy distance notebook, suitable for non-interactive execution.

**Operations:**
- Loads OPS and Perturb-seq data separately
- Maps pseudogene controls via iBAR barcodes
- Z-score normalizes features
- Runs batch PCA with memory-efficient chunking
- Writes results to CSV

**Outputs:**
- `datasets/OPS_edist_from_control.csv`
- `datasets/Perturbseq_edist_from_control.csv`

**Dependencies:** pandas, numpy, scipy, scperturb, sklearn
