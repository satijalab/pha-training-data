# script to merge tissue objects with hierarchical labels as training data

import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import anndata as ad

def process_and_merge_tissues(tissue_names):
    processed_tissues = []
    
    for tissue_name in tissue_names:
        tissue_name_cleaned = tissue_name.replace(" ", "")
        print("Processing " + tissue_name_cleaned)

        data_preprocessing = "filtered/orignorm"
        tissue_path = f'/brahms/lis/pan-human/neuralnet/training_obj/{data_preprocessing}/{tissue_name_cleaned}.hdf5'
        tissue_labels = f'/brahms/lis/pan-human/neuralnet/annotated_training_obj/labels/{data_preprocessing}/{tissue_name_cleaned}_hierarchical_labels.csv'
        
        tissue = ad.read_h5ad(tissue_path)
        hierarchical_labels = pd.read_csv(tissue_labels, header=0)
        hierarchical_labels.set_index(tissue.obs_names, inplace=True)
        
        tissue.obs["parent_hierarchy"] = hierarchical_labels["parent_hierarchy"]

        processed_tissues.append(tissue)

    print("Merging " + combined_tissue_names)
    merged = ad.concat(processed_tissues, axis=0, join='outer')
    
    return merged

tissue_names = [
  "adipose", "adrenal gland", "bladder", "blood", "bone marrow","brain", "breast", 
  "eye", "gut", "heart", "kidney", "liver", "lymph node", "lung", "ovary", "pancreas", 
  "placenta", "skeletal muscle", "skin", "spleen", "stomach", "testis", "thymus"
]

tissue_names = sorted(tissue_names)
combined_tissue_names = "_".join(tissue_names)
combined_tissue_names = combined_tissue_names.replace(" ", "")
if len(tissue_names) > 1:
  save_path = '/brahms/lis/pan-human/neuralnet/annotated_training_obj/merged/' + combined_tissue_names + '.h5ad'
else:
  save_path = '/brahms/lis/pan-human/neuralnet/annotated_training_obj/' + combined_tissue_names + '.h5ad'
print("Object will be saved at " + save_path)

merged = process_and_merge_tissues(tissue_names)

for col in merged.obs:
    if merged.obs[col].isna().any():
        merged.obs[col] = merged.obs[col].apply(lambda x: str(x) if pd.notna(x) else x)

merged.write(save_path)