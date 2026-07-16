# script to select features using NSForest

import sys
import os
sys.path.insert(0, os.path.abspath("/home/lis/"))
sys.path.insert(0, os.path.abspath("/home/lis/nsforest/nsforesting"))
import scanpy as sc
import nsforest as ns
from nsforest import nsforesting
import pandas as pd
import ast

tissue_list = [
  "adipose", "adrenal gland", "bladder", "gut",  "kidney","pancreas","stomach", "testis", "thymus", 
  "blood", "bone marrow","breast", 
  "eye", "heart", "ovary",  
  "placenta", "skeletal muscle", "skin", "lung", 
  "spleen", "lymph node"
  "blood"
]

for tissue in tissue_list:
    tissue = tissue.replace(" ", "")

    file = "/brahms/lis/pan-human/neuralnet/training_obj/filtered/orignorm/" + tissue + ".h5ad"
    adata = sc.read_h5ad(file)

    cluster_header = "hierarchical_label"
    output_folder = "/Users/sli/panhuman-data/train_prep/data/nsforest_features/"

    name = tissue + "_" + cluster_header
    print(name)

    ns.pp.dendrogram(adata, cluster_header, save = True, output_folder = output_folder, outputfilename_suffix = name)
    adata = ns.pp.prep_medians(adata, cluster_header)
    adata = ns.pp.prep_binary_scores(adata, cluster_header)
    outputfilename_prefix = name
    results = nsforesting.NSForest(adata, cluster_header, output_folder = output_folder, outputfilename_prefix = outputfilename_prefix, n_top_genes = 30, n_binary_genes = 50)

    file = output_folder + tissue + "_hierarchical_label_results.csv"
    marker_file = pd.read_csv(file)

    df = pd.DataFrame()
    df['genes'] = marker_file['binary_genes'].apply(ast.literal_eval)

    genes = df.explode('genes').reset_index(drop=True)
    index = genes.index + 1 

    genes['x'] = index.astype(str) + ' ' + genes['genes']

    # Save the formatted output to a text file
    save_path = "/brahms/lis/pan-human/neuralnet/features/nsforest/" + tissue + "_50.txt"
    genes[['x']].to_csv(save_path, index=False, header=True, quoting=1)