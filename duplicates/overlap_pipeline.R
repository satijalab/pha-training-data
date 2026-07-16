library(Seurat)
library(RandPro)
library(SeuratDisk)

ScoreDatasetOverlap <- function(
  ref,
  query,
  ref_dataset_col, 
  query_dataset_col,
  nfeatures = 2000,
  ncells = 3000,
  ref.assay = NULL,
  query.assay = NULL,
  dims = 100,
  k.neighbors = 1,
  seed = 123,
  verbose = FALSE
) {
  meta_ref <- ref@meta.data
  meta_query <- query@meta.data
  ref <- FindVariableFeatures(ref, nfeatures=nfeatures)
  query <- FindVariableFeatures(query, nfeatures=nfeatures)
  genes <- intersect(VariableFeatures(ref),VariableFeatures(query))
  
  if(length(genes) == 0){
    stop("No overlapping features, stopping function")
  }
  else if (length(genes) < 1000 && verbose){
    warning("Number of common features between datasets are less than 1000")
  } 
  else{
    ref <- ref[[ref.assay]]$counts[genes,]
    query<- query[[query.assay]]$counts[genes,]
  }
  ref <- NormalizeData(ref)
  query <- NormalizeData(query)
  
  ref <- t(ref)
  query <- t(query)
  rmat <- form_matrix(rows = ncol(ref), cols = dims, FALSE, projection = 'gaussian')
  ref <- ref%*%rmat
  query <- query%*%rmat
  colnames(ref) <- paste0("RP_",1:ncol(ref))
  colnames(query) <- paste0("RP_",1:ncol(query))
  randproj_merge <- rbind(ref, query)
  
  a <- nrow(ref)
  b <- a+1
  c <- a + nrow(query)
  neighbors <- FindNeighbors(randproj_merge[1:a,], query=randproj_merge[b:c,], nn.method = "rann", nn.eps = 10, k.param = k.neighbors, return.neighbor=TRUE)
  
  cell_names <- neighbors@cell.names
  neighbor_indices <- neighbors@nn.idx
  distances <- neighbors@nn.dist
  
  neighbor_names <- apply(neighbor_indices, 2, function(col) {
    rownames(randproj_merge)[col]
  })
  
  result_table <- data.frame(
    CellName = rep(cell_names, each = k.neighbors),
    Query_Dataset = meta_query[cell_names, query_dataset_col],
    NeighborIndice = as.vector(t(neighbor_indices)),
    NeighborName = as.vector(t(neighbor_names)),
    Ref_Dataset = meta_ref[neighbor_names, ref_dataset_col],
    Distance = as.vector(t(distances))
  )
  return(result_table)
}

preprocess_disco <- function(disco_path){
  setwd("/brahms/mollag/meta_analysis/get_data/disco/")
  disco <- readRDS(disco_path)
  disco_obj <- CreateSeuratObject(counts = disco[["RNA"]]@counts)
  disco_obj <- NormalizeData(disco_obj)
  disco_obj[["pca"]] <- disco[["pca"]]
  disco_obj[["umap"]] <- disco[["umap"]]
  disco_obj <- AddMetaData(disco_obj, metadata = disco@meta.data)
  return(disco_obj)
}

return_matching <- function(result) {
  # Initialize empty data frames for each condition
  less_than_1_combo <- data.frame(Query_Dataset = character(), Ref_Dataset = character(), Overlap_Less_Than_1 = integer())
  less_than_10_combo <- data.frame(Query_Dataset = character(), Ref_Dataset = character(), Overlap_Less_Than_10 = integer())
  less_than_20_combo <- data.frame(Query_Dataset = character(), Ref_Dataset = character(), Overlap_Less_Than_20 = integer())
  
  if (nrow(result[result$Distance < 1, ]) > 0){
    # Less than 1
    less_than_1 <- result[result$Distance < 1, ]
    less_than_1_combo <- table(less_than_1$Query_Dataset, less_than_1$Ref_Dataset)
    less_than_1_combo <- as.data.frame(as.table(less_than_1_combo))
    names(less_than_1_combo) <- c("Query_Dataset", "Ref_Dataset", "Overlap_Less_Than_1")
  }
  
  if (nrow(result[result$Distance < 10, ]) > 0){
    # Less than 10
    less_than_10 <- result[result$Distance < 10, ]
    less_than_10_combo <- table(less_than_10$Query_Dataset, less_than_10$Ref_Dataset)
    less_than_10_combo <- as.data.frame(as.table(less_than_10_combo))
    names(less_than_10_combo) <- c("Query_Dataset", "Ref_Dataset", "Overlap_Less_Than_10")
  }
  
  if (nrow(result[result$Distance < 20, ]) > 0){
    # Less than 20
    less_than_20 <- result[result$Distance < 20, ]
    less_than_20_combo <- table(less_than_20$Query_Dataset, less_than_20$Ref_Dataset)
    less_than_20_combo <- as.data.frame(as.table(less_than_20_combo))
    names(less_than_20_combo) <- c("Query_Dataset", "Ref_Dataset", "Overlap_Less_Than_20")
  }
  
  # Merge data frames
  all_combos <- Reduce(function(x, y) merge(x, y, by = c("Query_Dataset", "Ref_Dataset"), all = TRUE), 
                       list(less_than_1_combo, less_than_10_combo, less_than_20_combo))
  
  # Sort the final data frame
  all_combos <- all_combos[order(is.na(all_combos$Overlap_Less_Than_1), -all_combos$Overlap_Less_Than_1, decreasing = TRUE),]
  
  return(all_combos)
}

# Load in merged query 
merged <- readRDS("/brahms/mollag/meta_analysis/objects/merged_objects/merged_870k_clustered_annotated_l1_sex_prediction.rds")

# Load in each source
# read in all source objects 
czi <- readRDS("/brahms/mollag/meta_analysis/objects/czi_objects/czi_cells_subset_unique_filtered.rds")
azimuth <- readRDS('/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_custom_sketch.rds')
azimuth$dataset_id <- azimuth$dataset
azimuth@meta.data[azimuth$tissue %in% c("adipose", "bone marrow", "spleen", "tonsil"),]$dataset_id <- azimuth@meta.data[azimuth$tissue %in% c("adipose", "bone marrow", "spleen", "tonsil"),]$batch_id
azimuth$tissue_general <- azimuth$tissue

gtex <- readRDS("/brahms/mollag/meta_analysis/objects/gtex_objs/gtex_obj.rds")
gtex$Tissue <- tolower(gtex$Tissue)
gtex$tissue <- tolower(gtex$Tissue)
gtex$tissue_general <- gtex$tissue
gtex$donor_id <- gtex$`Participant ID`
gtex$dataset_id <- gtex$`Sample ID`
hubmap <- readRDS("/brahms/mollag/meta_analysis/objects/hubmap_objects/hubmap_full_with_metadata_full_counts_filtered.rds")
hubmap$dataset_id <- hubmap$hubmap_id
czi@meta.data[czi$tissue_general == "endocrine gland",]$tissue_general <- czi@meta.data[czi$tissue_general == "endocrine gland",]$tissue

# Harmonize tissue names for each dataset
czi$tissue_harmonized <- map_tissue_names(czi$tissue_general, czi_mapping)
czi$source = "czi"
azimuth$tissue_harmonized <- map_tissue_names(azimuth$tissue_general, azimuth_mapping)
azimuth$source = "azimuth"
hubmap$tissue_harmonized <- map_tissue_names(hubmap$tissue_general, hubmap_mapping)
hubmap$source = "hubmap"
gtex$tissue_harmonized <- map_tissue_names(gtex$tissue_general, gtex_mapping)
gtex$source = "gtex"

sources <- c(czi, azimuth, hubmap, gtex)

# Run against each disco reference per tissue
# Run this per source
# standardizing tissue names
standardized_tissues <- c("abdomen", "adipose", "adrenal gland", "ascitic fluid", "axilla", 
                          "bladder", "blood", "bone marrow", "brain", "breast",
                          "digestive system", "embryo", "endocrine gland", "exocrine gland", "esophagus", 
                          "eye", "fallopian tube", "gallbladder", "heart", "immune system", 
                          "gut", "kidney", "large intestine", "liver", "lung", 
                          "lymph node", "musculature", "nose", "omentum", "ovary", "pancreas", 
                          "peritoneum", "placenta", "pleura", "prostate", "reproductive system", 
                          "respiratory system", "saliva", "scalp", "skeletal muscle", 
                          "skeletal system", "skin",  "small intestine", "spinal cord", 
                          "spleen", "stomach", "testis", "thymus", "tongue", "trunk", 
                          "ureter", "uterus", "vasculature", "yolk sac")
                          

disco_paths <- list.files("/brahms/mollag/meta_analysis/get_data/disco/", pattern = ".rds")
tissues <- list("adipose", "adrenal gland", "bladder organ", c("blood", "immune system"), "bone marrow", "brain", NA, "breast", "eye", "gingiva", list("gut", "digestive system", "intestine", "small intestine", "large intestine"), "heart", "kidney", "liver", "lung", NA, "ovary", "pancreas", NA, "placenta", list("musculature", "skeletal muscle"), "skin", "stomach", "testis", "thymus")

# Preprocess DISCO - only need to run once
for (i in 1:length(disco_paths)){
  disco_path <- disco_paths[i]
  if(is.na(tissues[i])){
    next
  } 
  disco_obj <- preprocess_disco(disco_path)
  saveRDS(disco_obj, sub(".rds", "_normalized.rds", disco_path))
}

# Find Matching 
outputs <- data.frame()
disco_paths <- list.files("/brahms/mollag/meta_analysis/get_data/disco/", pattern = "_normalized.rds")
setwd("/brahms/mollag/meta_analysis/get_data/disco/")
for (i in 1:length(disco_paths)){
  disco_path <- disco_paths[i]
  disco_obj <- readRDS(disco_path)
  # extract the tissue name from the disco path
  tissue_name <- strsplit(disco_path, "_")[[1]][2]
  # find the tissue name in the sources
  for (source in sources){
    if (tissue_name %in% source$tissue_harmonized){
      sub_source <- subset(source, tissue_harmonized == tissue_name)
      disco_column_name <- grep('project', colnames(disco_obj@meta.data), value = T)
      results <- ScoreDatasetOverlap(ref = sub_source, ref_dataset_col = "dataset_id", query=disco_obj, query_dataset_col = disco_column_name, ref.assay = "RNA", query.assay = "RNA")
      output <- return_matching(result = results)
      output$tissue = tissue_name
      output$source = unique(source$source)
      outputs <- rbind(outputs, output)
    } else{
      next
    }
  }
}

# Save the outputs
write.csv(outputs, "data/updated_overlap_pipeline_outputs_less_than_1.csv", row.names = FALSE)
