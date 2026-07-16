# run annotation per tissue

# Packages
devtools::install_github("satijalab/seurat-private", "feat/sketch_data_updates")
options(future.globals.maxSize = 2 * 1024^3) # for findtransferanchors and projectdata
library(Seurat)
library(tidyverse)
library(BPCells)
library(dplyr)
library(readr)
library(glmnet)
library(tidymodels)
library(themis)
library(parallel)
library(DoMultiBarHeatmap)
library(data.table)
library(parallel)
library(Azimuth)
setwd("/brahms/mollag/meta_analysis/pan-human/annotating")
source("create_full_tissue_objects.R")
source("building_pairwise_models.R")
source("applying_pairwise_models.R")
source("building_one_vs_all_models.R")
source("applying_one_vs_all_models.R")
source("domultibarheatmap_fixed.R")


# Set up objects
config <- read.csv("/brahms/mollag/meta_analysis/pan-human/annotating/config.csv")
# read in all source objects 
czi <- readRDS("/brahms/mollag/meta_analysis/objects/czi_objects/czi_cells_subset_unique_filtered.rds")
#azimuth <- readRDS('/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_custom_sketch.rds')
# azimuth$dataset_id <- azimuth$dataset
# azimuth@meta.data[azimuth$tissue %in% c("adipose", "bone marrow", "spleen", "tonsil"),]$dataset_id <- azimuth@meta.data[azimuth$tissue %in% c("adipose", "bone marrow", "spleen", "tonsil"),]$batch_id
# azimuth$tissue_general <- azimuth$tissue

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
hubmap$tissue_harmonized <- map_tissue_names(hubmap$tissue_general, hubmap_mapping)
hubmap$source = "hubmap"
gtex$tissue_harmonized <- map_tissue_names(gtex$tissue_general, gtex_mapping)
gtex$source = "gtex"


for (i in 1:nrow(config)) {
  tissue <- config$tissue[i]
  if (tissue == "skeletalmuscle"){
    tissue <- "skeletal muscle"
  }
  print(paste0("ON: ", tissue))
  # Datasets to remove because they are duplicated with datasets in the reference
  datasets_to_remove <- strsplit(config$datasets_to_remove[i], ",")[[1]]
  disco_path <- config$disco_path[i]
  ref_id <- config$alternate_ref_id[i]
  ref_source <- config$source[i]
  # Make directory to save plots 
  plot_directory <- paste0("/brahms/mollag/meta_analysis/pan-human/outputs/flexible_pipeline/plots/", tissue)
  create_directory(plot_directory)
  
  # Make directory to save objects
  object_directory <- paste0("/brahms/mollag/meta_analysis/pan-human/outputs/flexible_pipeline/", tissue)
  create_directory(object_directory)
  
  if (file.exists(disco_path)){
    disco <- load_disco(disco_path)
    p1 <- DimPlot(disco, reduction = "umap.new", label = T, repel = T, group.by = "ct") + NoLegend()
    plot_filename <- paste(plot_directory, "/", tissue, "_disco_recomputed_umap.png", sep="")
    ggsave(plot_filename, plot = p1, width = 10, height = 8)
  } else{
    print("no disco dataset. reference will be alternate dataset")
    disco <- NULL
  }
  
  if (!is.null(ref_id) && ref_id != "") {
    print("reference will be alternate dataset and, if exists, disco will be a query")
    if (ref_source == "azimuth"){
      # Load in tissue specific azimuth object
      ref <- load_azimuth_object(tissue)
      ref$ct <- ref$cell_type
    } else {
      ref <- subset(get(ref_source), dataset_id == ref_id & tissue_harmonized == tissue)
      ref$ct <- ref$cell_type
      if ("animal cell" %in% unique(ref$ct)){
        ref <- subset(ref, subset = ct == "animal cell", invert = T)
      }
    }

    # remove groups that have less than 5 cells
    ref <-subset(ref, cell_type %in% names(table(ref$cell_type)[table(ref$cell_type) >= 5]))
    Project(ref) <- paste0(ref_source, ".ref")
    ref <- NormalizeData(ref)
    ref <- FindVariableFeatures(ref)
    ref <- ScaleData(ref)
    ref <- RunPCA(ref, npcs = 50, reduction.name="pca")
    ref <- RunUMAP(ref, dims=1:50, reduction="pca", reduction.name = "umap.new", return.model = TRUE)
    reduction.name = "pca"
  } else if (!is.null(disco)) {
    print("reference will be disco")
    ref <- disco
    Project(ref) <- "disco"
    reduction.name = "spca"
    disco <- NULL
  }

  cells_to_sketch <- config$cells_to_sketch[i]
  cells_to_sketch <- eval(parse(text = cells_to_sketch))

  
  tissue_all_disco <- create_full_tissue_objects(tissue, ref, disco, reduction.name, datasets_to_remove, cells_to_sketch, plot_directory, object_directory)
  
  # Get sketched object
  sketched_tissue_all <- process_sketched_object(tissue_all_disco)
  
  # Get unique combinations of celltypes in clusters for pairwise models 
  final_unique_combos <- get_combinations(sketched_tissue_all, tissue_all_disco)
  
  # Get pairwise models
  pairwise_models <- get_pairwise_models(final_unique_combos, tissue, ref)
  
  # Apply pairwise models to get final annotations 
  tissue_all_disco <- apply_pairwise_models(pairwise_models, tissue_all_disco, object_directory, plot_directory)
  sketched_tissue_all <- AddMetaData(sketched_tissue_all, tissue_all_disco@meta.data[,c("updated_annotations_full", "Balanced_Prediction_Score_full", "Balanced_Prediction_Class_full", 
                                                                                        "Original_Class_new_full", "Type_comparison_new_full")])
  
  # Get one vs all models
  one_vs_all_models <- get_one_vs_all_models(sketched_tissue_all, ref)

  tissue_all_disco <- JoinLayers(tissue_all_disco)
  
  # Apply one vs all models to get scores on final annotations
  tissue_all_disco <- apply_one_vs_all_models(tissue_all_disco, ref_source, one_vs_all_models, sketched_tissue_all, plot_directory, object_directory)
  
  saveRDS(tissue_all_disco, paste0(object_directory, "/", tissue, "_final_object.rds"))
}




