# script to process and create hierarchical labels

import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import h5py
import scipy.sparse as sp
import os

def modify_alias(row):
    if 'cell' in row['Cell Type']:
        alias_without_cell = row['Cell Type'].replace('cell', '').strip()
        if pd.isna(row['Alias']):
            row['Alias'] = alias_without_cell
        else:
            row['Alias'] = f"{row['Alias']}, {alias_without_cell}"
    else:
        alias_with_cell = f"{row['Cell Type']} cell"
        if pd.isna(row['Alias']):
            row['Alias'] = alias_with_cell
        else:
            row['Alias'] = f"{row['Alias']}, {alias_with_cell}"
    return row

class TreeNode:
    def __init__(self, name):
        self.name = name
        self.children = []

    def add_child(self, child_node):
        self.children.append(child_node)

    def __repr__(self, level=0):
        ret = "\t" * level + repr(self.name) + "\n"
        for child in self.children:
            ret += child.__repr__(level + 1)
        return ret

# Function to get or create a TreeNode
def get_or_create_node(name):
    if name not in nodes:
        nodes[name] = TreeNode(name)
    return nodes[name]

def build_hierarchy(cell_type):
    if cell_type not in parent_map:
        cell_type = alias_map.get(cell_type, cell_type)
        
    hierarchy = []
    node = get_or_create_node(cell_type)
    while node.name != 'Cell Type':
        hierarchy.append(node.name)
        node = get_or_create_node(parent_map.get(node.name, 'Cell Type'))
    return ' - '.join(reversed(hierarchy))

### 
df = pd.read_csv('train_prep/data/celltypes.csv')
df = df.apply(modify_alias, axis=1)

parent_map = {}
alias_map = {}

for index, row in df.iterrows():
    cell_type = row['Cell Type']
    parent = row['Parent']
    if isinstance(row['Alias'], str):
        alias_list = [alias.strip() for alias in row['Alias'].split(',')]
    
    parent_map[cell_type] = parent
    for alias in alias_list:
        alias_map[alias] = cell_type

# Build the tree
nodes = {}
root = TreeNode('Cell Type')

for cell_type, parent in parent_map.items():
    current_node = get_or_create_node(cell_type)
    if parent == 'Cell Type':
        parent_node = root
    else:
        parent_node = get_or_create_node(parent)
    parent_node.add_child(current_node)

# Process by tissue
tissue_list = [
  "adipose", "adrenal gland", "bladder", "gut",  "kidney","pancreas","stomach", "testis", "thymus", 
  "blood", "bone marrow","breast", 
  "eye", "heart", "ovary",  
  "placenta", "skeletal muscle", "skin", "lung", 
  "spleen", "lymph node"
  "blood"
]

for tissue_name in tissue_list:
    tissue_name = tissue_name.replace(" ", "")
    path_name = "unfiltered/correctcounts/" + tissue_name
    print("Processing " + tissue_name + " for " + path_name)

    metadata_path = "/brahms/lis/pan-human/neuralnet/training_obj/" + path_name + "_metadata.csv"
    metadata = pd.read_csv(metadata_path, index_col=0)

    metadata['updated_annotations_full'] = metadata['updated_annotations_full'].str.replace(", ", " ", regex=False)
    metadata_hierarchy = metadata['updated_annotations_full'].apply(build_hierarchy)
    data = {'updated_annotations_full':metadata['updated_annotations_full'], 'parent_hierarchy':metadata_hierarchy}
    df = pd.DataFrame(data)
    
    save_path = "/brahms/lis/pan-human/neuralnet/training_obj/" + path_name + ".h5ad"
    if not os.path.exists(save_path):
      obj_path = "/brahms/lis/pan-human/neuralnet/training_obj/" + path_name + ".hdf5"
      anndata = ad.read_h5ad(obj_path)

      anndata.obs['orig_label'] = metadata['updated_annotations_full']
      anndata.obs['hierarchical_label'] = metadata_hierarchy
 
      anndata.write_h5ad(save_path)

    df_save_path = '/brahms/lis/pan-human/neuralnet/annotated_training_obj/labels/' + path_name + '_hierarchical_labels.csv'

    df.to_csv(df_save_path, index=True)
