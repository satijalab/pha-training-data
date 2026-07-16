# functions to create an object per tissue 

#' Subset and check
#' @param dataset Seurat object of a specific source
#' @param tissue Tissue to subset
#' @param source_name Name of the source
subset_and_check <- function(dataset, tissue, source_name) {
  result <- tryCatch({
    subset <- subset(dataset, tissue_harmonized == as.character(tissue))
    subset$source <- source_name
    subset
  }, error = function(e) {
    print(paste0("No cells found for ", source_name, "for tissue ", tissue))
    NULL  # null if no cells of that tissue exist
  })
  if (is.null(result)){
    result
  } else{
    if(!file.exists(paste0("/brahms/mollag/meta_analysis/BPCells_directories/", source_name, "_", tissue, "_counts_15"))){
      result[["RNA"]]$counts <- write_matrix_dir(result[["RNA"]]$counts, 
                                                 paste0("/brahms/mollag/meta_analysis/BPCells_directories/", source_name, "_", tissue, "_counts_15"))
    } else{
      result[["RNA"]]$counts <- open_matrix_dir(paste0("/brahms/mollag/meta_analysis/BPCells_directories/", source_name, "_", tissue, "_counts_15"))
    }
    if (is.null(Layers(result, "data"))){
      print("no data")
    } else{
      result[["RNA"]]$data <- NULL
    }
    result
  }
}

create_directory <- function(dir_path) {
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
  }
}

load_disco <- function(path) {
  obj <- readRDS(path)
  obj$tissue_general <- obj$tissue
  obj$source <- "disco"
  
  if ("project_id" %in% colnames(obj@meta.data)) {
    obj$dataset_id <- obj$project_id
  } else if ("projectId" %in% colnames(obj@meta.data)) {
    obj$dataset_id <- obj$projectId
  }
  
  if ("subject_id" %in% colnames(obj@meta.data)) {
    obj$donor_id <- obj$subject_id
  } else if ("subectId" %in% colnames(obj@meta.data)) {
    obj$dataset_id <- obj$subectId
  }
  
  if ("gender" %in% colnames(obj@meta.data)) {
    obj$sex <- obj$gender
  }
  
  # Write to BPCells
  bp_cells_dir <- paste0("/brahms/mollag/meta_analysis/BPCells_directories/disco", "_", tissue, "_counts")
  if (!file.exists(bp_cells_dir)) {
    obj[["RNA"]]$counts <- write_matrix_dir(obj[["RNA"]]$counts, bp_cells_dir)
  } else {
    obj[["RNA"]]$counts <- open_matrix_dir(bp_cells_dir)
  }
  
  return(obj)
}

load_azimuth_object <- function(tissue, ref_source = "azimuth") {
  tryCatch({
    if (ref_source == "azimuth") {
      if (tissue == "bone marrow") {
        azimuth <- readRDS(paste0("/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_bmmc.rds"))
      } else {
        azimuth <- readRDS(paste0("/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_", tissue, ".rds"))
      }
      azimuth$dataset_id <- azimuth$batch_id
      
      if (tissue %in% c("heart", "liver", "pancreas")) {
        azimuth@meta.data$dataset_id <- azimuth@meta.data$dataset
      }
      if (tissue == "adipose"){
        azimuth$cell_type <- azimuth$celltype.l1
      }
      
      azimuth$tissue_general <- azimuth$tissue
      azimuth$source <- ref_source
      
      if (!file.exists(paste0("/brahms/mollag/meta_analysis/BPCells_directories/", "azimuth", "_", tissue, "_counts_15"))) {
        azimuth[["RNA"]]$counts <- write_matrix_dir(azimuth[["RNA"]]$counts, 
                                                   paste0("/brahms/mollag/meta_analysis/BPCells_directories/", "azimuth", "_", tissue, "_counts_15"))
      } else {
        azimuth[["RNA"]]$counts <- open_matrix_dir(paste0("/brahms/mollag/meta_analysis/BPCells_directories/", "azimuth", "_", tissue, "_counts_15"))
      }
      
      return(azimuth)
    }
  }, error = function(e) {
    print(paste0("Error loading azimuth object for tissue ", tissue, ": ", e$message))
    return(NULL)
  })
}


# HAVE TO CLEAN THIS UP BUT JUST INCLUDING IT FOR NOW BC THE CODE WONT RUN IF YOU DONT DO THIS 
# pull out the more specific tissues for some datasets 
# more specific tissues are saved in "tissue" for each dataset
# mappings for each dataset


czi_mapping <- c(
  "abdomen" = "abdomen", 
  "abdominal wall" = "abdomen", 
  "adipose tissue" = "adipose", 
  "adrenal gland" = "adrenal gland",
  "ascitic fluid" = "ascitic fluid", 
  "axilla" = "axilla", 
  "bladder organ" = "bladder", 
  "blood" = "blood",
  "bone marrow" = "bone marrow", 
  "brain" = "brain", 
  "breast" = "breast", 
  "colon" = "gut",
  "digestive system" = "gut", 
  "embryo" = "embryo", 
  "endocrine gland" = "endocrine gland", 
  "esophagogastric junction" = "esophagus",
  "esophagus" = "esophagus", 
  "exocrine gland" = "exocrine gland", 
  "eye" = "eye", 
  "fallopian tube" = "fallopian tube",
  "gallbladder" = "gallbladder", 
  "heart" = "heart", 
  "immune system" = "immune system", 
  "intestine" = "gut",
  "kidney" = "kidney", 
  "lamina propria" = "gut", # in the paper they say they split jujunum into lamina and epithelial
  "large intestine" = "gut", 
  "liver" = "liver",
  "lung" = "lung", 
  "lymph node" = "lymph node", 
  "musculature" = "skeletal muscle", 
  "nose" = "nose",
  "omentum" = "omentum", # fatty tissue that covers the intestine # can it be called abdomen
  "ovary" = "ovary", 
  "pancreas" = "pancreas", 
  "paracolic gutter" = "abdomen", # can this be called abdomen? what really is abdomen? they also dont mention this tissue in the paper at all
  "parietal peritoneum" = "peritoneum", 
  "peritoneum" = "peritoneum", 
  "placenta" = "placenta", 
  "pleura" = "pleura", # chest cavity
  "pleural fluid" = "pleura", 
  "prostate gland" = "prostate", 
  "reproductive system" = "reproductive system", 
  "respiratory system" = "respiratory system", 
  "saliva" = "saliva", 
  "scalp" = "skin", 
  "skeletal system" = "skeletal system", 
  "skin of body" = "skin",
  "small intestine" = "gut", 
  "spinal cord" = "spinal cord", 
  "spleen" = "spleen", 
  "stomach" = "stomach", # these papers separate out stomach from intestine 
  "testis" = "testis", 
  "thymus" = "thymus",
  "thyroid gland" = "thyroid gland",
  "tongue" = "tongue", 
  "trunk" = "trunk", # what is this 
  "ureter" = "ureter",
  
  "urinary bladder" = "bladder", 
  "uterus" = "uterus", 
  "vasculature" = "vasculature", 
  "yolk sac" = "yolk sac"
)

# azimuth_mapping not needed because everything will stay the same

hubmap_mapping <- c(
  "bladder" = "bladder", 
  "heart" = "heart", 
  "kidney" = "kidney", 
  "knee" = "skeletal muscle", 
  "large intestine" = "gut",
  "liver" = "liver", 
  "lung" = "lung", 
  "lymph node" = "lymph node", 
  "small intestine" = "gut", 
  "spleen" = "spleen"
)

gtex_mapping <- c(
  "breast" = "breast", 
  "esophagus mucosa" = "esophagus", 
  "esophagus muscularis" = "esophagus", 
  "heart" = "heart", 
  "lung" = "lung",
  "prostate" = "prostate", 
  "skeletal muscle" = "skeletal muscle", 
  "skin" = "skin"
)

#' Function to harmonize tissue names
#' @param tissue_names Vector of current tissue names in the object
#' @param mapping Named vector of tissue mappings
map_tissue_names <- function(tissue_names, mapping) {
  sapply(tissue_names, function(x) mapping[[x]], USE.NAMES = FALSE)
}

######### Get dataset specific clusters ##########

#' Function to get the table of cell type frequencies for each cluster
#' @param sub Seurat object of just one dataset
get_table <- function(sub){
  makeup_strings <- list()
  
  for (i in unique(sub$seurat_clusters)){
    annot <- sub@meta.data[sub$seurat_clusters == i, ]$predicted.celltype
    makeup <- as.data.frame(table(annot))
    makeup$Freq <- makeup$Freq / sum(makeup$Freq) * 100
    makeup <- makeup[order(-makeup$Freq), ]
    top_makeup <- head(makeup, 5)
    makeup_string <- paste(top_makeup$annot, sprintf("(%0.0f%%)", top_makeup$Freq), collapse = ", ")
    makeup_strings[[as.character(i)]] <- paste("Cluster", i, ":", makeup_string)
  }
  
  combined_makeup_strings <- unlist(makeup_strings)
  
  # Convert the combined makeup strings into a data frame
  makeup_df <- data.frame(cluster_string = combined_makeup_strings, stringsAsFactors = FALSE)
  
  # Split the cluster_string into two columns: 'Cluster' and 'Details'
  makeup_df <- within(makeup_df, {
    split_data <- strsplit(cluster_string, ": ", fixed = TRUE)
    Cluster <- sapply(split_data, function(x) x[1])
    Details <- sapply(split_data, function(x) x[2])
  })
  
  # Remove the original combined string column and reorder columns
  makeup_df <- makeup_df[c("Cluster", "Details")]
  return(makeup_df)
}

#' Function to do preprocessing and clustering for a single dataset
#' @param obj Seurat object of everything
#' @param dataset_name Name of the dataset
#' @param npcs Number of PCs to use
#' @return Seurat object with clustering done
per_dataset_clustering_from_full <- function(obj, dataset_name, npcs = 30){
  # Preprocessing - Just using the Prior PCA 
  sub <- subset(obj, subset = dataset_id == dataset_name)
  sub <- FindVariableFeatures(sub)
  sub <- ScaleData(sub)
  if (ncol(sub) < 30){
    npcs = ncol(sub) - 1
  }
  sub <- RunPCA(sub, npcs = npcs)
  sub <- RunUMAP(sub, dims = 1:npcs, return.model = T, n.neighbors = npcs)
  sub <- FindNeighbors(sub, k.param = 10, reduction = "pca")
  sub <- tryCatch({
    sub <- FindClusters(sub, resolution = 3)
  }, error = function(e) {
    print(paste0("Error in clustering for ", dataset_name))
    sub <- FindClusters(sub, resolution = 1)
  })
  return(sub)
}

#' Function to get unique combos of cell types in clusters for a single dataset
#' @param data Seurat object of a single dataset
get_unique_combos <- function(data) {
  celltype_frequencies_df <- data@meta.data %>%
    dplyr::count(Cluster = seurat_clusters, CellType = predicted.celltype) %>%
    dplyr::filter(n > 0)
  
  all_combos <- celltype_frequencies_df %>%
    group_by(Cluster) %>%
    filter(n() > 1) %>%
    do({
      expand.grid(Majority = .$CellType, Minority = .$CellType) %>%
        filter(Majority != Minority)
    }) %>%
    ungroup() %>%
    distinct(Majority, Minority)
  
  # Only get unique combinations
  all_combos <- all_combos %>%
    rowwise() %>%
    mutate(
      ComboID = paste(sort(c(Majority, Minority)), collapse = "-")
    ) %>%
    ungroup()
  
  # Filter out duplicate combinations based on the ComboID column
  unique_combos <- all_combos %>%
    distinct(ComboID, .keep_all = TRUE) %>%
    dplyr::select(-ComboID) # Remove the ComboID column
  
  return(unique_combos)
}

#' Function to create full combined object for a single tissue
#' @param tissue Tissue of interest
#' @param disco_ref Reference object for DISCO
#' @param datasets_to_remove Datasets to remove because they are duplicated with datasets in the reference
#' @param cells_to_sketch Number of cells to sketch per source
#' @param plot_directory Directory to save plots
#' @param object_directory Directory to save objects
#' @return Seurat object with all sources combined and first pass of annotations
create_full_tissue_objects <- function(tissue, ref, disco, reduction.name, datasets_to_remove, cells_to_sketch, plot_directory, object_directory){
  subsets <- list()
  if (tissue == "gingiva"){
    obj <- readRDS("/brahms/mollag/meta_analysis/objects/leftover_objects/salivar_gland_and_gingiva.rds")
    subsets$other <- obj
  } else{
    czi
    subsets$czi <- subset_and_check(czi, tissue, "czi")
    
    # Azimuth # will load the tissue specific objects here
    # pancreas, heart, liver, adipose, tonsil, pbmc, bmmc
    subsets$azimuth <- load_azimuth_object(tissue)
  
    # GTEx
    gtex[["RNA"]]$scale.data <- NULL
    subsets$gtex <- subset_and_check(gtex, tissue, "gtex")
    
    # HuBMAP 
    subsets$hubmap <- subset_and_check(hubmap, tissue, "hubmap")
    
    # DISCO 
    # If disco is not the ref dataset
    if (!is.null(disco)){
      disco$cell_type <- disco$ct
      disco[["RNA"]]$data <- NULL
      disco[["RNA"]]$scale.data <- NULL
      # add disco to the queries
      subsets$disco <- disco 
      # also remove the ref dataset from the corresponding source
      ref_source <- unique(ref$source)
      ref_id <- unique(ref$dataset_id)
      # if this is the only dataset id in the query, remove it from the query set
      if (unique(subsets[[ref_source]]$dataset_id) == ref_id){
        subsets[[ref_source]] <- NULL
      } else {
        # otherwise, subset it out 
        subsets[[ref_source]] <- subset(subsets[[ref_source]], subset = dataset_id != ref_id)
      }
    } 
  }

  if (tissue == "adipose"){
    # rename azimuth labels 
    adipose_mapping <- c(
      "Adipocyte" = "Adipocyte",
      "ASPC" = "ASPC",
      "B" = "B cell",
      "Dendritic" = "Dendritic cell",
      "Endometrial" = "Endometrial cell", # because of endometriosis samples
      "Endothelial" = "Endothelial cell",
      "Lymphatic Endothelial" = "Lymphatic EC",
      "Macrophage" = "Macrophage",
      "Mast" = "Mast cell",
      "Mesothelial" = "Mesothelial cell",
      "Monocyte" = "Monocyte",
      "Neutrophil" = "Neutrophil",
      "NK" = "NK cell",
      "Pericyte" = "Pericyte",
      "Smooth Muscle" = "Smooth muscle cell",
      "T" = "T cell"
    )
    ref@meta.data <- ref@meta.data %>% mutate(ct = adipose_mapping[ct])
    ref@meta.data <- ref@meta.data %>% mutate(cell_type = adipose_mapping[cell_type])
  }
  if (tissue == "spleen"){
    spleen_mapping <- c(
      "effector memory CD4-positive, alpha-beta T cell" = "Memory CD4 T cell",
      "memory B cell" = "Memory B cell",
      "naive B cell" = "Naive B cell",
      "naive thymus-derived CD8-positive, alpha-beta T cell" = "Naive CD8 T cell",
      "mast cell" = "Mast cell",
      "regulatory T cell" = "Treg cell",
      "gamma-delta T cell" = "Gamma delta T cell",
      "naive thymus-derived CD4-positive, alpha-beta T cell" = "Naive CD4 T cell",
      "effector memory CD8-positive, alpha-beta T cell, terminally differentiated" = "Memory CD8 T cell",
      "mucosal invariant T cell" = "?",
      "macrophage" = "Macrophage",
      "CD8-positive, alpha-beta memory T cell, CD45RO-positive" = "Memory CD8 T cell",
      "megakaryocyte" = "Megakaryocyte",
      "classical monocyte" = "CD14 monocyte",
      "T follicular helper cell" = "?",
      "CD16-negative, CD56-bright natural killer cell, human" = "CD56 NK cell",
      "conventional dendritic cell" = "Dendritic cell",
      "non-classical monocyte" = "CD16 monocyte",
      "CD16-positive, CD56-dim natural killer cell, human" = "CD16 NK cell",
      "CD8-positive, alpha-beta memory T cell" = "Memory CD8 T cell",
      "alpha-beta T cell" = "?",
      "plasma cell" = "Plasma cell",
      "CD4-positive helper T cell" = "?",
      "dendritic cell, human" = "Dendritic cell",
      "group 3 innate lymphoid cell" = "Lymphoid cell",
      "lymphocyte" = "Lymphocid cell",
      "germinal center B cell" = "Germinal center B cell",
      "plasmacytoid dendritic cell" = "Dendritic cell",
      "progenitor cell" = "?",
      "alveolar macrophage" = "Alveolar macrophage",
      "plasmablast" = "?",
      "erythroid lineage cell" = "?",
    )
    ref@meta.data <- ref@meta.data %>% mutate(ct = spleen_mapping[ct])
    ref@meta.data <- ref@meta.data %>% mutate(cell_type = spleen_mapping[cell_type])
  }
  if (tissue == "lymph node"){
    cell_type_mapping <- c(
      "classical monocyte" = "CD14 monocyte",
      "regulatory T cell" = "Treg cell",
      "naive thymus-derived CD4-positive, alpha-beta T cell" = "Naive CD4 T cell",
      "effector memory CD4-positive, alpha-beta T cell" = "Memory CD4 T cell",
      "effector memory CD8-positive, alpha-beta T cell, terminally differentiated" = "Memory CD8 T cell",
      "non-classical monocyte" = "CD16 monocyte",
      "CD4-positive helper T cell" = "?",
      "CD16-positive, CD56-dim natural killer cell, human" = "CD16 NK cell",
      "memory B cell" = "Memory B cell",
      "CD16-negative, CD56-bright natural killer cell, human" = "CD56 NK cell",
      "alpha-beta T cell" = "?",
      "naive thymus-derived CD8-positive, alpha-beta T cell" = "Naive CD8 T cell",
      "mucosal invariant T cell" = "?",
      "megakaryocyte" = "Megakaryocyte",
      "conventional dendritic cell" = "Dendritic cell",
      "lymphocyte" = "Lymphoid cell",
      "naive B cell" = "Naive B cell",
      "CD8-positive, alpha-beta memory T cell, CD45RO-positive" = "Memory CD8 T cell",
      "plasmacytoid dendritic cell" = "pDC",
      "plasma cell" = "Plasma cell",
      "group 3 innate lymphoid cell" = "Lymphoid cell",
      "gamma-delta T cell" = "Gamma delta T cell",
      "mast cell" = "Mast cell",
      "macrophage" = "Macrophage",
      "CD8-positive, alpha-beta memory T cell" = "Memory CD8 T cell",
      "T follicular helper cell" = "?",
      "plasmablast" = "?",
      "progenitor cell" = "?",
      "alveolar macrophage" = "Alveolar macrophage",
      "erythroid lineage cell" = "?",
      "pro-B cell" = "?",
      "precursor B cell" = "B cell precursor",
      "germinal center B cell" = "Germinal center B cell",
      "dendritic cell, human" = "Dendritic cell"
    )
    ref@meta.data <- ref@meta.data %>% mutate(ct = spleen_mapping[ct])
    ref@meta.data <- ref@meta.data %>% mutate(cell_type = spleen_mapping[cell_type])
  }
  #### Merge into one object (not including disco) ###
  valid_subsets <- Filter(Negate(is.null), subsets)
  tissue_all <- merge(valid_subsets[[1]], valid_subsets[-1])
  tissue_all <- tryCatch({
    tissue_all <- JoinLayers(tissue_all)
  }, error = function(e) {
    print("Converting Matrix Type")
    layers <- Layers(tissue_all)
    for (i in layers){
      tissue_all[["RNA"]][i] <- convert_matrix_type(tissue_all[["RNA"]][i], "double")
    }
    tissue_all <- JoinLayers(tissue_all)
  })
  # disco duplicates 
  if(tissue != "gingiva"){
    tissue_all <- subset(tissue_all, dataset_id %in% datasets_to_remove, invert = T)
  }
  tissue_all <- NormalizeData(tissue_all)
  tissue_all <- FindVariableFeatures(tissue_all, nfeatures = 5000)

  if (tissue == "lung"){
    # donor ids from 9f222629-9e39-47d0-b83f-e08d610c7479 that are repeated
    obs <- LoadH5ADobs("/brahms/mollag/meta_analysis/get_data/5b13d126-4e6e-426c-8df0-9d80f441e8c7.h5ad")
    # sheppard is last author on this paper: https://pubmed.ncbi.nlm.nih.gov/32317643/
    tsukui_names <- names(table(obs[obs$dataset == "Sheppard_2020",]$donor_id)[table(obs[obs$dataset == "Sheppard_2020",]$donor_id) > 0])
    # theinpoint is the last author on this paper: https://pubmed.ncbi.nlm.nih.gov/29988129/
    lambrecht_names <- names(table(obs[obs$dataset %in% c("Thienpont_2018_10Xv1", "Thienpont_2018_10Xv2"),]$donor_id)[table(obs[obs$dataset %in% c("Thienpont_2018_10Xv1", "Thienpont_2018_10Xv2"),]$donor_id) > 0])
    # Peer and Massauge are the last authors on this paper: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123902
    laughney_names <- names(table(obs[obs$dataset == "Peer_Massague_2020",]$donor_id)[table(obs[obs$dataset == "Peer_Massague_2020",]$donor_id) > 0])
    # Sims is the last author on this paper: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126030
    szabo_names <- names(table(obs[obs$dataset == "Sims_2019",]$donor_id)[table(obs[obs$dataset == "Sims_2019",]$donor_id) > 0])
    donor_ids <- c(tsukui_names, lambrecht_names, laughney_names, szabo_names)
    tissue_all <- subset(tissue_all, subset = donor_id %in% donor_ids, invert = T)
  }

  # Annotate with DISCO reference
  anchors <- FindTransferAnchors(reference = ref, query = tissue_all, dims = 1:50,
                                 reference.reduction = reduction.name)

  tissue_all <- MapQuery(anchorset = anchors, reference = ref, query = tissue_all,
                         refdata = list(celltype = "ct"), reference.reduction = reduction.name, reduction.model = "umap.new")
  p1 <- DimPlot(tissue_all, group.by = "predicted.celltype", reduction = "ref.umap", label = T, repel = T) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_all_predictedct_refumap.png", sep="")
  ggsave(plot_filename, plot = p1, width = 10, height = 8)
  p2 <- DimPlot(tissue_all, group.by = "cell_type", reduction = "ref.umap", label = T, repel = T) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_all_own_ct_refumap.png", sep="")
  ggsave(plot_filename, plot = p2, width = 10, height = 8)
  
  # save object
  saveRDS(tissue_all, paste0(object_directory, "/", tissue, "_all_mapped.rds"))
  ref[["RNA"]]$scale.data <- NULL
  for (i in seq_along(valid_subsets)){
    Project(valid_subsets[[i]]) <- names(valid_subsets[i])
  }
  tissue_all_disco <- merge(valid_subsets[[1]], c(valid_subsets[-1], ref))
  tissue_all_disco <- subset(tissue_all_disco, dataset_id %in% datasets_to_remove, invert = T)
  if (tissue == "lung"){
    # donor ids from 9f222629-9e39-47d0-b83f-e08d610c7479 that are repeated
    obs <- LoadH5ADobs("/brahms/mollag/meta_analysis/get_data/5b13d126-4e6e-426c-8df0-9d80f441e8c7.h5ad")
    # sheppard is last author on this paper https://pubmed.ncbi.nlm.nih.gov/32317643/
    tsukui_names <- names(table(obs[obs$dataset == "Sheppard_2020",]$donor_id)[table(obs[obs$dataset == "Sheppard_2020",]$donor_id) > 0])
    # theinpoint is the last author on this paper: https://pubmed.ncbi.nlm.nih.gov/29988129/
    lambrecht_names <- names(table(obs[obs$dataset %in% c("Thienpont_2018_10Xv1", "Thienpont_2018_10Xv2"),]$donor_id)[table(obs[obs$dataset %in% c("Thienpont_2018_10Xv1", "Thienpont_2018_10Xv2"),]$donor_id) > 0])
    
    donor_ids <- c(tsukui_names, lambrecht_names)
    
    tissue_all_disco <- subset(tissue_all_disco, subset = donor_id %in% donor_ids, invert = T)
  }
  tissue_all_disco <- AddMetaData(tissue_all_disco, tissue_all@meta.data[, c("predicted.celltype", "predicted.celltype.score")])
  tissue_all_disco <- NormalizeData(tissue_all_disco)
  # Harmonize disco annotations with the rest 
  tissue_all_disco@meta.data[tissue_all_disco$dataset_id %in% unique(ref$dataset_id),]$predicted.celltype <- tissue_all_disco@meta.data[tissue_all_disco$dataset_id %in% unique(ref$dataset_id),]$ct
  tissue_all_disco@meta.data[tissue_all_disco$dataset_id %in% unique(ref$dataset_id),]$cell_type <- tissue_all_disco@meta.data[tissue_all_disco$dataset_id %in% unique(ref$dataset_id),]$ct

  # Sketching 
  tissue_all_disco[["sketch"]] <- NULL
  tissue_all_disco <- FindVariableFeatures(tissue_all_disco, nfeatures = 5000) # Leverage score doesnt run if more than 5000 variable features
  VariableFeatures(tissue_all_disco) <- VariableFeatures(tissue_all_disco)[!grepl("^LINC", VariableFeatures(tissue_all_disco))]
  VariableFeatures(tissue_all_disco) <- VariableFeatures(tissue_all_disco)[!grepl("-AS1", VariableFeatures(tissue_all_disco))]
  VariableFeatures(tissue_all_disco) <- VariableFeatures(tissue_all_disco)[!grepl("-AS2", VariableFeatures(tissue_all_disco))]
  VariableFeatures(tissue_all_disco) <- VariableFeatures(tissue_all_disco)[!grepl("\\.\\d+$", VariableFeatures(tissue_all_disco))]
  
  for (lyr in Layers(tissue_all_disco, search = "data")){
    stats <- BPCells::matrix_stats(tissue_all_disco[["RNA"]][lyr][VariableFeatures(tissue_all_disco)], col_stats = "nonzero", row_stats = "nonzero")
    if (any(stats$row_stats["nonzero",] == 0)){
      genes <- names(which(stats$row_stats["nonzero",] == 0))
      print(paste0(lyr, ": ", as.list(genes)))
      VariableFeatures(tissue_all_disco) <- VariableFeatures(tissue_all_disco)[!VariableFeatures(tissue_all_disco) %in% genes]
    }
  }
  
  print(paste0(length(VariableFeatures(tissue_all_disco)), " left of the VariableFeatures after all filtering"))
  tissue_all_disco <- SketchData(tissue_all_disco, ncells = cells_to_sketch, method = "LeverageScore", 
                                          sketched.assay = "sketch", 
                                          features = VariableFeatures(tissue_all_disco), seed = 16)
  tissue_all_disco <- JoinLayers(tissue_all_disco)
  saveRDS(tissue_all_disco, paste0(object_directory, "/", tissue, "_all_with_sketch_assay.rds"))
  
  
  
  return(tissue_all_disco)
}

#' Function to process sketched object
#' @param tissue_all_disco Seurat object with all sources combined and first pass of annotations
#' @return Sketched Seurat Object 
process_sketched_object <- function(tissue_all_disco){
  # Subset to just sketched object
  merged_query <- tissue_all_disco
  DefaultAssay(merged_query) <- "sketch"
  merged_query[["RNA"]] <- NULL
  merged_query <- subset(merged_query, cells = colnames(merged_query[["sketch"]]))
  # Clean up variable features
  merged_query <- FindVariableFeatures(merged_query, nfeatures = 5000)
  VariableFeatures(merged_query) <- VariableFeatures(merged_query)[!grepl("^LINC", VariableFeatures(merged_query))]
  VariableFeatures(merged_query) <- VariableFeatures(merged_query)[!grepl("-", VariableFeatures(merged_query))]
  VariableFeatures(merged_query) <- VariableFeatures(merged_query)[!grepl("\\.\\d+$", VariableFeatures(merged_query))]
  merged_query <- ScaleData(merged_query)
  
  merged_query <- RunPCA(merged_query, npcs = 100, reduction.name = "merged.pca")
  merged_query <- RunUMAP(merged_query, dims = 1:100, reduction = "merged.pca",reduction.name = "merged.umap", return.model = T)
  
  p1 <- DimPlot(merged_query, group.by = "predicted.celltype", reduction = "merged.umap", label = T, repel = T, alpha = 0.1) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_sketch_predictedct_umap.png", sep="")
  ggsave(plot_filename, plot = p1, width = 10, height = 8)
  p2 <- DimPlot(merged_query, group.by = "cell_type", reduction = "merged.umap", label = T, repel = T, alpha = 0.1) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_sketch_ownct_umap.png", sep="")
  ggsave(plot_filename, plot = p2, width = 10, height = 8)
  
  merged_query@meta.data[merged_query$source == "hubmap",]$dataset_id <- merged_query@meta.data[merged_query$source == "hubmap",]$hubmap_id
  merged_query <- JoinLayers(merged_query)
  return(merged_query)
}

#' Function to get unique combinations of cell types in clusters for pairwise models
#' @param merged_query Sketched Seurat object
#' @param tissue_all_disco Seurat object with all sources combined and first pass of annotations
#' @return Data frame with unique combinations of cell types in clusters
get_combinations <- function(merged_query, tissue_all_disco){
  all_query_dfs <- c()
  all_query_subs <- c()
  too_small_subs <- c()
  table(merged_query$dataset_id, merged_query$source)
  for (i in names(table(merged_query$dataset_id))){
    print(i)
    if (!is.null(all_query_subs[[i]])) {
      cat("Sub for", i, "already exists. Skipping...\n")
      next
    }
    if (nrow(subset(merged_query@meta.data, dataset_id == i))< 10){
      cat("Sub for ", i, " is too small. Skipping...\n")
      too_small_subs <- c(too_small_subs, i)
      next
    }
    sub <- per_dataset_clustering_from_full(merged_query, i)
    all_query_subs[[i]] <- sub
    cluster_df <- get_table(sub)
    all_query_dfs[[i]] <- cluster_df
  }
  
  
  for (i in names(all_query_dfs)){
    all_query_dfs[[i]]$FirstPercent <- as.numeric(gsub(".*?\\((\\d+)%\\).*", "\\1", all_query_dfs[[i]]$Details))
  }
  
  ##### Transfer Cluster ID from sketched dataset from all_query_subs #####
  tissue_all_disco@meta.data[tissue_all_disco$source == "hubmap",]$dataset_id <- tissue_all_disco@meta.data[tissue_all_disco$source == "hubmap",]$hubmap_id
  DefaultAssay(tissue_all_disco) <- "RNA"
  # have to join layers because of the rownames bug 
  tissue_all_disco <- tryCatch({
    tissue_all_disco <- JoinLayers(tissue_all_disco)
  }, error = function(e) {
    print("Converting Matrix Type")
    layers <- Layers(tissue_all_disco, search = c("counts.czi", "counts.hubmap", "counts.czi.ref"))
    for (i in layers){
      tissue_all_disco[["RNA"]][i] <- convert_matrix_type(tissue_all_disco[["RNA"]][i], "double")
    }
    tissue_all_disco <- JoinLayers(tissue_all_disco)
  })

  # Get individual objects for each Dataset ID with projected clusters. 
  all_query_full <- c()
  for (i in names(table(tissue_all_disco$dataset_id))){
    print(i)
    if (!is.null(all_query_full[[i]])) {
      cat("Sub for", i, "already exists. Skipping...\n")
      next
    }
    if (i %in% too_small_subs) {
      cat("The dataset was too small. Skipping... \n")
      next
    }
    if (!i %in% names(all_query_subs)) {
      cat("The dataset had 0 cells in sketch. Skipping... \n")
      next
    }
    
    sub <- subset(tissue_all_disco, dataset_id == i)
    sub_sketch <- all_query_subs[[i]]
    # Transfer Cluster IDS
    sub[["sketch_dataset"]] <- sub_sketch[["sketch"]]
    sub <- AddMetaData(sub, sub_sketch@meta.data)
    sub[["pca"]] <- sub_sketch[["pca"]]
    sub[["umap"]] <- sub_sketch[["umap"]]
    # udpate arguments
    if (ncol(sub[["sketch_dataset"]]) < 50){
      k.weight = ncol(sub[["sketch_dataset"]]) - 1
    } else {
      k.weight = 50
    }
    if (ncol(sub[["sketch_dataset"]]) < 30){
      dims = ncol(sub[["sketch_dataset"]]) - 1
    } else {
      dims = 30
    }
    sub <- ProjectData(
      object = sub,
      assay = "RNA",
      full.reduction = "pca.full",
      sketched.assay = "sketch_dataset",
      sketched.reduction = "pca",
      umap.model = "umap",
      dims = 1:dims,
      k.weight = k.weight,
      refdata = list(clusters_full = "seurat_clusters")
    )
    
    
    
    all_query_full[[i]] <- sub
  }
  saveRDS(all_query_full, paste0(object_directory, "/", tissue, "_full_dataset_objects_list.rds"))
  
  ####### Get combinations #########
  
  # Apply the function to each dataset in all_query_full and combine results
  all_datasets_combos <- lapply(all_query_full, get_unique_combos)
  
  # Combine all unique combinations into one data frame
  final_unique_combos <- bind_rows(all_datasets_combos) %>%
    distinct() # Ensure all combinations are unique across datasets
  
  final_unique_combos <- final_unique_combos %>%
    rowwise() %>%
    mutate(
      ComboID = paste(sort(c(Majority, Minority)), collapse = "-")
    ) %>%
    ungroup() %>%
    distinct(ComboID, .keep_all = TRUE) %>%
    dplyr::select(-ComboID)
  
  saveRDS(final_unique_combos, paste0(object_directory, "/", tissue, "_final_unique_combos_for_pairwise.rds"))
  return(final_unique_combos)
}
