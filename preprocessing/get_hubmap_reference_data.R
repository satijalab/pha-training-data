library(BPCells)
library(tidyverse)
library(Seurat)

# HuBMAP 
#-------------------------------------
# Download h5ads from hubmap w python api 
## in "hubmap_datasets.ipynb"

setwd("/brahms/mollag/meta_analysis/hubmap_h5ads/secondary_analysis/")
h5ad_path <- list.files(pattern = ".h5ad", recursive = TRUE) 
# 215 hubmap datasets w processed data

mat.list <- list()
check.list <- list()
failed.list <- list()

for (i in 1:length(h5ad_path)){
  file.i <- h5ad_path[i]
  name <- gsub("_secondary_analysis.h5ad", "", file.i)
  print(paste('file', i, ' ', file.i))
  worked <- tryCatch({
    mat.i <- open_matrix_anndata_hdf5(path = file.i , group = '/layers/spliced_unspliced_sum'  )
    worked <<- TRUE
  }, 
  error=function(cond) {
    print(paste("errored out at", file.i))
    failed.list <<- c(failed.list, file.i)
    worked <<- FALSE
  }
  )
  print(worked)
  if (worked == FALSE) next
  # skip this part for hubmap data (salmon )
  # if (  as.sparse(mat.i[, 1])@x[1]%%1 != 0 ) { 
  #   mat.i <- open_matrix_anndata_hdf5(path = file.i , group = '/raw/X'  )
  #   print("had to access raw matrix")
  # } 
  colnames(mat.i) <- paste0(colnames(mat.i), "_", name)
  mat.list[[name]] <- mat.i
  # check.list[[i]] <- as.sparse(mat.i[, 1])@x[1]%%1==0 
}

features.list <- lapply(mat.list, function(x) rownames(x))
features.union <- Reduce(union, features.list)



# also saved metadata for these in all_metadata.csv
setwd("/brahms/mollag/meta_analysis/hubmap_h5ads/secondary_analysis/")
secondary_path <- list.files(pattern = ".h5ad", recursive = TRUE)
secondary_path <- secondary_path[secondary_path != "0d1eb3d774a694b79e844987f771b183_secondary_analysis.h5ad"]
meta.list <- list()
for (i in 1:length(secondary_path)){
  file.i <- secondary_path[i]
  name <- gsub("_secondary_analysis.h5ad", "", file.i)
  print(paste('file', i, ' ',file.i))

  meta.i <-  LoadH5ADobs(file.i)
  print("opened metadata")
  rownames(meta.i) <- paste0(rownames(meta.i), "_", name)
  
  meta.i$batch_id <- paste0('batch_',i)
  meta.i$batch_code <- name

  meta.list[[name]] <- meta.i
}



y <- mat.list
for (i in seq_along(along.with = y)) {
  print(i)
  missing_row <- setdiff(x = features.union, y =  rownames(y[[i]]))
  if (length(x = missing_row) > 0) {
    zero_i <- SparseEmptyMatrix(nrow = length(x = missing_row), 
                                ncol = ncol(x = y[[i]]), colnames =  colnames( y[[i]]), 
                                rownames = missing_row)
    zero_i <- as(object = zero_i, Class = "IterableMatrix")
    if (y[[i]]@transpose) {
      y[[i]] <- transpose_storage_order(matrix =  y[[i]])
    }
    y[[i]] <- rbind(y[[i]], zero_i)[features.union, 
    ]
  }
}


mat_all <- do.call(cbind, y)
write_matrix_dir(mat = mat_all, dir = "/brahms/mollag/meta_analysis/BPCells_directories/all_hubmap_secondary")

############## METADATA REFINING ############
# common.names <- Reduce(intersect,lapply(meta.list, function(x) colnames(x)))
# meta.list.filter <- lapply(meta.list, function(x) x[,common.names])

meta_df <- bind_rows(meta.list)

ncol(mat_all) # should equal 
nrow(meta_df)
identical(rownames(meta_df), colnames(mat_all))

# dataset-level metadata
metadata <- read.csv("/brahms/mollag/meta_analysis/get_data/hubmap_h5ads/all_metadata.csv")
metadata <- metadata[,c("uuid", "hubmap_id", "group_name", "origin_samples_unique_mapped_organs", "status")]

meta_andi <- read.csv("/brahms/mollag/meta_analysis/get_data/hubmap_h5ads/hubmap_id_cell_types.csv", row.names =  1)
# removing cell and anatomical structures for now
meta_andi <- meta_andi[,c("assay_type", "donor_sex", "donor_age", "donor_race")]

# merge these
matching_indices <- match(rownames(meta_andi), metadata$hubmap_id)
metadata<- cbind(meta_andi, metadata[matching_indices, ])
metadata$uuid_2 <- metadata$uuid
metadata$uuid <- NULL

meta_df$uuid <- sub(".*_", "", rownames(meta_df))

matching_indices <- match(meta_df$uuid, metadata$uuid_2) 
# Add corresponding metadata to a new column in 'meta_df'
meta_df <- cbind(meta_df, metadata[matching_indices, ])
identical(meta_df$uuid_2, meta_df$uuid)


############ MAKE SEURAT OBJECT ##################
mat_full <- open_matrix_dir("/brahms/mollag/meta_analysis/BPCells_directories/all_hubmap_secondary ")
# this happened to me: https://github.com/bnprks/BPCells/issues/29, had to set rownames and colnames to those of mat_all
hubmap <- CreateSeuratObject(mat_full, meta.data = meta_df)

saveRDS(hubmap, "/brahms/mollag/meta_analysis/objects/hubmap_objects/hubmap_full_with_metadata_full_counts.rds")

csv <- read.csv("/brahms/mollag/meta_analysis/pan-human/duplicates/Publications with associated derived datasets - pubs_w_associated_derived_datasets1.csv")
csv$Publication.Title[csv$Publication.Title == ""] <- NA

csv <- csv %>%
  fill(Publication.Title, .direction = "down")

duplicate_title <- "An atlas of healthy and injured cell states and niches in the human kidney"
# this is by Lake, et al. and is in CZI and azimuth (we've removed it from Azimuth, we'll remove these from HuBMAP)

duplicate_ids <- csv[csv$Publication.Title == duplicate_title,]$Derived.Dataset.HuBMAP.ID

hubmap <- subset(hubmap, subset = hubmap_id %in% duplicate_ids, invert =T)
hubmap$tissue <- hubmap$origin_samples_unique_mapped_organs
hubmap$tissue <- gsub("\\['(.+)'\\]", "\\1", hubmap$tissue)
hubmap$tissue <- tolower(hubmap$tissue)
hubmap$tissue_general <- hubmap$tissue
hubmap$tissue_general <- gsub(" \\(left\\)", "", hubmap$tissue_general)
hubmap$tissue_general <- gsub(" \\(right\\)", "", hubmap$tissue_general)
hubmap$donor_id <- hubmap$hubmap_id
hubmap$sex <- hubmap$donor_sex
hubmap$age <- hubmap$donor_age
hubmap$dataset_id <- hubmap$hubmap_id
# Convert Gene Names 
hubmap <- Azimuth:::ConvertEnsembleToSymbol(hubmap, species = "human")

# could also recalculate ncount and nfeature here but i wont for now 
hubmap_subset <- subset(hubmap, subset = nFeature_RNA < 15000 & nFeature_RNA > 100 & nCount_RNA < 75000 & nCount_RNA > 50)


saveRDS(hubmap_subset, "/brahms/mollag/meta_analysis/objects/hubmap_objects/hubmap_full_with_metadata_full_counts_filtered.rds")

hubmap.meta <- hubmap_subset@meta.data
write.csv(hubmap.meta, "/brahms/mollag/meta_analysis/metadata_files/full_object_metadata/hubmap_full_meta.csv")


# make filtered BPCells matrix 
# Sketching # WE DONT DO THIS IN THE PREPROCESSING ANYMORE
#============================================
hubmap_subset <- NormalizeData(hubmap_subset)
hubmap_subset <- FindVariableFeatures(hubmap_subset)
hubmap_sketch <- SketchData(object = hubmap_subset, ncells = 100000, method = "LeverageScore", sketched.assay = "sketch")

DefaultAssay(hubmap_sketch) <- "sketch"
hubmap_sketch <- Azimuth:::ConvertEnsembleToSymbol(hubmap_sketch, species = "human")
hubmap_sketch <- FindVariableFeatures(hubmap_sketch, verbose = F)
hubmap_sketch <- ScaleData(hubmap_sketch, verbose = F)
hubmap_sketch <- RunPCA(hubmap_sketch, verbose = F)
hubmap_sketch <- RunUMAP(hubmap_sketch, reduction = "pca", dims = 1:50)

hubmap_sketch <- FindNeighbors(hubmap_sketch)
hubmap_sketch <- FindClusters(hubmap_sketch, resolution = 0.5)
# saveRDS(hubmap_sketch, "/brahms/mollag/meta_analysis/objects/hubmap_objects/hubmap_sketch.rds")

# Annotation
#============================================

# SingleR 
# BiocManager::install("SingleR")
# remotes::install_github("LTLA/celldex")
library(SingleR)
library(celldex)
ref.data <- HumanPrimaryCellAtlasData(ensembl=TRUE)
ref.data  <- Azimuth:::ConvertEnsembleToSymbol(ref.data, species = "human")
counts = as(hubmap_sketch[["RNA"]]$counts, "dgCMatrix")
predictions <- SingleR(test=counts, assay.type.test=1, 
                       ref=ref.data, labels=ref.data$label.main)
predictions_df <- as.data.frame(predictions[,c("labels", "delta.next")])
names(predictions_df) <- c("singler_labels", "singler_delta.next")
hubmap_sketch <- AddMetaData(hubmap_sketch, predictions_df)

p1 <- DimPlot(hubmap_sketch, group.by = "singler_labels", label = T, repel = T) + NoLegend()

# scGate with ASCTB Table Stuff 
# BiocManager::install("UCell")
# install.packages("scGate")
library(scGate)
gating_model <- read.csv("/brahms/mollag/meta_analysis/asctb/combined_df_for_scgate.csv")
gating_model <- scGate::load_scGate_model("/brahms/mollag/meta_analysis/asctb/combined_df_for_scgate.csv")
# ^ this didn't work, have to do something fancier to build a model 

scGate_models_DB <- get_scGateDB()
model.list <- scGate_models_DB$human$generic
# Convert to V3 for use with scGate
hubmap_sketch_v3 <- as(hubmap_sketch[["sketch"]], "Assay")
hubmap_sketch_v3 <- CreateSeuratObject(hubmap_sketch_v3)
hubmap_sketch_v3 <- scGate(hubmap_sketch_v3, model.list)
DimPlot(hubmap_sketch, group.by = "scGate_multi", label = T, repel = T) + NoLegend()
p2 <- DimPlot(hubmap_sketch, group.by = "is.pure_Bcell", label = T, repel = T)


# DISCO
# used seurat clusters
rna.data.average = AverageExpression(hubmap_sketch)
rna.data.average = round(rna.data.average$RNA, 2)
write.table(rna.data.average, "CELLiD_input.txt", quote = F, col.names = F, row.names = T, sep="\t")

# go onto disco website to annotate
disco_preds <- read.csv("/brahms/mollag/meta_analysis/disco_hubmap_preds.csv")
disco_preds$seurat_clusters <- disco_preds$Input.ID
disco_preds$Input.ID <- NULL 

# for ease im going to convert the sketched object to only the sketched object
hubmap_sketch_only <- hubmap_sketch
hubmap_sketch_only <- subset(hubmap_sketch_only, cells = colnames(hubmap_sketch_only[["sketch"]]))
hubmap_sketch_only[["RNA"]] <- NULL

hubmap_sketch_only$disco_labels <- disco_preds[hubmap_sketch_only$seurat_clusters, "Primary.Prediction"]
hubmap_sketch_only$disco_atlas <- disco_preds[hubmap_sketch_only$seurat_clusters, "Primary.Source.Atlas"]
saveRDS(hubmap_sketch_only, "/brahms/mollag/meta_analysis/hubmap_sketch_only_3_predictions.rds")


hubmap.sketch$tissue <- hubmap.sketch$origin_samples_unique_mapped_organs
hubmap.sketch$tissue <- gsub("\\['(.+)'\\]", "\\1", hubmap.sketch$tissue)
hubmap.sketch$tissue <- tolower(hubmap.sketch$tissue)

hubmap.sketch$tissue_general <- hubmap.sketch$tissue
hubmap.sketch$tissue_general <- gsub("\\s*\\(right\\)|\\s*\\(left\\)", "", hubmap.sketch$tissue_general)

# for using scGPT convert to anndata
hubmap.sketch.only <- hubmap.sketch
hubmap.sketch.only[["RNA"]] <- hubmap.sketch.only[["sketch"]]
hubmap.sketch.only[["sketch"]] <- NULL
hubmap.sketch.only[["RNA"]] <- as(hubmap.sketch.only[["RNA"]], "Assay")
sceasy::convertFormat(hubmap.sketch.only, from="seurat", to="anndata",
                      outFile='/brahms/mollag/meta_analysis/objects/hubmap_objects/hubmap.h5ad')
