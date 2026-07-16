# Preprocessing DISCO 


################ Preprocessing all DISCO datasets ################
# Only run once 

normalized_disco_paths <- list.files("/brahms/mollag/meta_analysis/get_data/disco/", pattern = "normalized.rds")
for (i in normalized_disco_paths){
  print(i)
  obj <- readRDS(paste0("/brahms/mollag/meta_analysis/get_data/disco/", i))
  if (i = "disco_bone_marrow_v2.0_normalized.rds"){ # doesnt include PCA in object 
    obj <- FindVariableFeatures(obj)
    obj <- ScaleData(obj)
    obj <- RunPCA(obj, npcs = 50)
  } else{ # set variable features as the features they used to construct PCA 
    VariableFeatures(obj) <- rownames(Loadings(obj[["pca"]]))
    obj <- ScaleData(obj)
  }
  obj <- FindNeighbors(obj, reduction = "pca")
  obj <- RunSPCA(obj, graph = "RNA_snn", npcs = 50, reduction.name = "spca")
  obj <- RunUMAP(obj, dims=1:30, reduction="pca", reduction.name = "umap.new", return.model = TRUE)
  saveRDS(obj, paste0("/brahms/mollag/meta_analysis/get_data/disco/", sub("_normalized.rds", "_spca.rds", i)))
}
