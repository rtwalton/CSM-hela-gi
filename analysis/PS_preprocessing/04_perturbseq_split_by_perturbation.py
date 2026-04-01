import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import anndata as ad
import os
from glob import glob
from tqdm import tqdm
import multiprocessing as mp



datas = sorted(glob('/mnt/disks/ops1/xRW192/preprocessing/*.h5ad'))
sample_ids = ['_'.join(f.split('/')[-1].split('_')[:2]) for f in datas]


def splitby_ad(sample_id, adata, splitby, output_dir, overwrite = False):
    """
    split adata by 'splitby'
    if overwrite is True, will overwrite any pre-existing file
    if overwrite is False, will concatenate to any pre-existing file

    Args:
        adata (AnnData): data to split
        splitby (str): column , to split by
    """
    
    os.makedirs(output_dir, exist_ok=True)
    
    def write_adata_subset(sample_id, group, subset_index, splitby, output_dir, overwrite = False):
        """_summary_

        Args:
            adata_group (Tuple): Tuple of (group, AnnData object)
            splitby (str): column to split by
            output_dir (str): output directory
        """
        
        filename = os.path.join(output_dir, f"{sample_id}.{splitby}.{group}.h5ad")
        adata_subset = adata[subset_index]
        # if file exists, open it, concatenate, and then save
        if os.path.isfile(filename) & (not overwrite):
            adata_exist = ad.read_h5ad(filename)
            adata_subset = ad.concat([adata_exist, adata_subset])
            adata_subset.write_h5ad(filename)
        # or (over)write 
        else:
            adata_subset.write_h5ad(filename)
    
    def check_args(args):
        print(args)
    
    arguments = [(sample_id, target, adata.obs.query(f"target == '{target}'").index, splitby, output_dir, overwrite
        ) for target in adata.obs.target.unique()]
    
    processes = [mp.Process(target = write_adata_subset, args=arg) for arg in arguments]
    
    for p in processes:
        p.start()
    for p in processes:
        p.join()

print("splitting GEM groups by perturbation to create (n GEM groups) x (n perturbations) files")
for file in tqdm(datas):
    
    adata = ad.read_h5ad(file)
    sample_id = '_'.join(file.split('/')[-1].split('_')[:2])

    splitby_ad(sample_id, adata, 'target', '/mnt/disks/ops1/xRW192/per_perturbation', overwrite=True)



# now prepare to merge across GEM groups
all_out = glob('/mnt/disks/ops1/xRW192/per_perturbation/xRW192_*.h5ad')
targets = np.unique([f.split('/')[-1].split('.')[-2] for f in all_out])

def merge_GEM_groups(input_search, output_path):
    target_files = glob(input_search)
    adata_target = ad.concat([ad.read_h5ad(file) for file in target_files])   
    adata_target.write_h5ad(output_path)
    for f in target_files:
        os.remove(f)
        
for target in tqdm(targets):
    merge_GEM_groups(
        f"/mnt/disks/ops1/xRW192/per_perturbation/*.{target}.h5ad", 
        f"/mnt/disks/ops1/xRW192/per_perturbation/target.{target}.h5ad",
        )