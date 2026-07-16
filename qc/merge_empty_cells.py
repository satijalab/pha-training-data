# merging simulated and empty cells from raw matrices with filtered training data 

import os
import anndata as ad
import numpy as np
import scanpy as sc

# merging simulated and empty cells from raw matrices with filtered training data 
data_dir = "/brahms/lis/pan-human/neuralnet/training_obj/simulated/"
h5ad_files = [f for f in os.listdir(data_dir) if f.endswith(".h5ad")]

def load_and_process_simulated_data(h5ad_files):
    adata_dict = {}
    for file in h5ad_files:
        file_path = os.path.join(data_dir, file)
        print(f"Loading {file}...")
        adata = sc.read_h5ad(file_path)
        
        key = os.path.splitext(file)[0]
        adata_dict[key] = adata

    for filename, adata in adata_dict.items():
        print(f"Min: {adata.X.min()}, Max: {adata.X.max()}, Mean: {adata.X.mean()}")
        tissue = filename.replace(".h5ad", "").split("_")[1]
        adata.obs['tissue_orig'] = tissue
        adata.obs['dataset_id'] = 'TabulaSapiensV1_' + tissue
        adata.obs['parent_hierarchy'] = 'Unassigned'
        adata.obs['cell_name'] = [f"amb_{tissue}_{i}" for i in range(adata.n_obs)]
        adata.obs_names = adata.obs['cell_name']
        adata.obs = adata.obs.drop(columns=['cell_name'])

    adata_merged = sc.concat(adata_dict.values(), label="source", keys=adata_dict.keys(), index_unique=None)
    adata_merged.obs['tissue'] = adata_merged.obs['tissue_orig']
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'largeintestine', 'tissue'] = 'gut'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'smallintestine', 'tissue'] = 'gut'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'mammary', 'tissue'] = 'breast'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'bonemarrow', 'tissue'] = 'bone marrow'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'muscle', 'tissue'] = 'skeletal muscle'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'fat', 'tissue'] = 'adipose'
    adata_merged.obs.loc[adata_merged.obs['tissue_orig'] == 'lymphnode', 'tissue'] = 'lymph node'
    return adata_merged

def load_junk_data():
    junk = ad.read_h5ad('/brahms/lis/pan-human/neuralnet/training_obj/junk/junk.h5ad')
    junk.obs['parent_hierarchy'] = 'Unassigned'
    junk.obs['dataset_id'] = junk.obs['orig.ident']
    junk.obs['tissue'] = junk.obs['sample_type']
    junk.obs = junk.obs.drop(columns=['sample_type','orig.ident'])
    junk.obs['tissue'] = junk.obs['tissue'].cat.add_categories(['gut','breast','brain','blood','lymph node'])
    junk.obs.loc[junk.obs['tissue'] == 'Jejunum', 'tissue'] = 'gut'
    junk.obs.loc[junk.obs['tissue'] == 'Breast', 'tissue'] = 'breast'
    junk.obs.loc[junk.obs['tissue'] == 'Brain', 'tissue'] = 'brain'
    junk.obs.loc[junk.obs['tissue'] == 'Blood', 'tissue'] = 'blood'
    junk.obs.loc[junk.obs['tissue'] == 'Lymph Node', 'tissue'] = 'lymph node'
    return junk

def create_merged_data(adata_merged, junk):
    si_mask = adata_merged.obs['tissue_orig'] == 'smallintestine'
    si_cells = adata_merged.obs_names[si_mask]
    other_cells = adata_merged.obs_names[~si_mask]
    sampled_other_cells = np.random.choice(other_cells, size=int(len(other_cells) * 0.3), replace=False)
    heldout_cell_names = si_cells.union(sampled_other_cells)

    valholdout = adata_merged[heldout_cell_names].copy()
    remaining_cells = adata_merged.obs_names.difference(valholdout.obs_names)
    adata_merged_notheldout = adata_merged[remaining_cells].copy()

    mask_pbmc = junk.obs['dataset_id'] == '5k_Human_Donor4_PBMC_3p_gem-x_Multiplex_count_raw_feature_bc_matrix'
    pbmc_cells = junk.obs_names[mask_pbmc]

    mask_jejunum = junk.obs['dataset_id'] == '5k_human_jejunum_CNIK_3pv3_raw_feature_bc_matrix'
    jejunum_cells = junk.obs_names[mask_jejunum]
    sampled_jejunum_cells = np.random.choice(jejunum_cells, size=20000, replace=False)

    subset_cell_names = pbmc_cells.union(sampled_jejunum_cells)
    junkvalholdout = junk[subset_cell_names].copy()
    remaining_cells2 = junk.obs_names.difference(subset_cell_names)
    junknoholdout = junk[remaining_cells2].copy()

    merged = ad.concat([currentv2, junknoholdout, adata_merged_notheldout], axis=0, join='outer')
    return merged, valholdout, junkvalholdout

if __name__ == '__main__':
    currentv2 = ad.read_h5ad('/brahms/sarkars/AzimuthNN_clone/AzimuthNN/sarkars/data/dataset_main/dataset_main_03_27_25_11_10.h5ad')
    adata_merged = load_and_process_simulated_data(h5ad_files)
    junk = load_junk_data()
    merged_all = create_merged_data(adata_merged, junk)
    merged, valholdout, junkvalholdout = merged_all

    merged.write('/brahms/lis/pan-human/neuralnet/annotated_training_obj/merged/v1_with_brain_newbonemarrow_lymphnode_with_junk_and_simulated.h5ad')
    valholdout.write('/brahms/lis/pan-human/neuralnet/training_obj/simulated/other/valholdout.h5ad')
    junkvalholdout.write('/brahms/lis/pan-human/neuralnet/training_obj/junk/junk_valholdout.h5ad')
