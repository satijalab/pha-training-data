library(Seurat)
library(tidyverse)
library(BPCells)
library(dplyr)
options(future.globals.maxSize = 4 * 1024^3) # for findtransferanchors and projectdata
library(readr)
library(glmnet)
library(tidymodels)
library(themis)
library(parallel)
library(DoMultiBarHeatmap)
library(data.table)
library(parallel)
library(Azimuth)
setwd("/home/lis/pan-human/annotating")
source("building_pairwise_models.R")
source("applying_pairwise_models.R")
source("building_one_vs_all_models.R")
source("applying_one_vs_all_models.R")
source("domultibarheatmap_fixed.R")

# Convert downloaded h5ad file to BPCells object
h5ad_path <- "/brahms/lis/pan-human/source/siletti/all_neurons_orig.h5ad"
data <- open_matrix_anndata_hdf5(h5ad_path)
bp_dir <- paste0(gsub(".h5ad", "", h5ad_path), "_BP")
if(!dir.exists(bp_dir)){
write_matrix_dir(
    mat = data,
    dir = bp_dir
)
}
mat <- open_matrix_dir(dir = bp_dir)
bpobj <- CreateSeuratObject(counts = mat)
metadata <- read.csv("/brahms/lis/pan-human/source/siletti/all_neuron_metadata.csv")
rownames(metadata) <- Cells(bpobj)
bpobj[[]] <- metadata
np <- import("numpy")
umap <- np$load("/brahms/lis/pan-human/source/siletti/all_neuron_umap.npy")
rownames(umap) <- Cells(bpobj)
bpobj[['X_umap']] <- CreateDimReducObject(embeddings = umap, key = "UMAP_")
saveRDS(bpobj, "/brahms/lis/pan-human/source/siletti/all_neuron_norm_obj.rds")

# Convert names
map_ensembl_to_symbols <- function(obj) {
  gene_names <- mapIds(org.Hs.eg.db, 
                        keys = rownames(obj), 
                        column = "SYMBOL", 
                        keytype = "ENSEMBL", 
                        multiVals = "first")
  gene_names[is.na(gene_names)] <- names(gene_names)[is.na(gene_names)]
  gene_names <- make.unique(gene_names)
  counts <- obj[['RNA']]$counts
  rownames(counts) <- unname(gene_names)
  newobj <- CreateSeuratObject(counts, meta.data = obj[[]])
  if("sketch" %in% Assays(obj)){
    counts_sketch <- obj[['sketch']]$counts
    rownames(counts_sketch) <- unname(gene_names)
    sketch <- CreateAssay5Object(counts_sketch)
    obj[['sketch']] <- sketch
  }
  for (reduction_name in names(obj@reductions)) {
    newobj[[reduction_name]] <- obj[[reduction_name]]
  }
  for (graph_name in names(obj@graphs)) {
    newobj[[graph_name]] <- obj[[graph_name]]
  }
  return(newobj)
}

bpobj <- map_ensembl_to_symbols(bpobj)
sti <- map_ensembl_to_symbols(sti)


# Subset out cortex
cortex <- subset(bpobj, ROIGroupCoarse == "Cerebral cortex")
other_cells <- setdiff(Cells(bpobj),Cells(cortex))
other <- subset(bpobj, cells = other_cells)
saveRDS(cortex, "/brahms/lis/pan-human/source/siletti/cortex_obj.rds")
saveRDS(other, "/brahms/lis/pan-human/source/siletti/noncortex_obj.rds")

misc_noncortex <- subset(other, supercluster_term == "Miscellaneous")
misc_cortex <- subset(cortex, supercluster_term == "Miscellaneous")
saveRDS(misc_noncortex, "/brahms/lis/pan-human/source/siletti/noncortex_misc.rds")
saveRDS(misc_cortex, "/brahms/lis/pan-human/source/siletti/cortex_misc.rds")

# Subset out Type A from cortex
typea_names <- names(table(cortex$supercluster_term)[table(cortex$supercluster_term) > 10000])
typea_names <- typea_names[typea_names != "Splatter"]
typec_names <- names(table(cortex$supercluster_term)[table(cortex$supercluster_term) < 10000])

typeab_ct <- c("Amygdala excitatory","CGE interneuron","Deep-layer corticothalamic and 6b","Deep-layer intratelencephalic","Deep-layer near-projecting","LAMP5-LHX6 and Chandelier","MGE interneuron","Upper-layer intratelencephalic", "Miscellaneous")
typeab <- subset(bpobj, supercluster_term %in% typeab_ct)
typeab$cell_type <- typeab%supercluster_term
typeab$dataset_id <- "8e10f1c4-8e98-41e5-b65f-8cd89a887122"
saveRDS(typeab, "/brahms/lis/pan-human/source/siletti/typea_typeb_allmisc.rds")

typec_names <- setdiff(typec_names,typeab_ct)
if(all(sort(c(typec_names, typeab_ct)) == sort(unique(bpobj$supercluster_term)))){
  typec <- subset(bpobj, supercluster_term %in% typec_names)
}
saveRDS(typec, "/brahms/lis/pan-human/source/siletti/noncortex_typec_obj.rds")

#### Create cortex object ####

# Set up objects
config <- read.csv("/home/lis/pan-human/annotating/config.csv")

## SKYLAR: FOR BRAIN (TYPE A, B, MISC)
czi <- readRDS("/brahms/lis/pan-human/source/siletti/typea_typeb_allmisc.rds")
czi$tissue_harmonized <- "brain"
czi$source = "czi"

i <- 26
tissue <- config$tissue[i]
print(paste0("ON: ", tissue))

# Datasets to remove because they are duplicated with datasets in the reference
datasets_to_remove <- strsplit(config$datasets_to_remove[i], ",")[[1]]
disco_path <- config$disco_path[i]
ref_id <- config$alternate_ref_id[i]
ref_source <- config$source[i]
# Make directory to save plots 
plot_directory <- paste0("/brahms/lis/pan-human/outputs/", tissue, "/plots")
create_directory(plot_directory)

# Make directory to save objects
object_directory <- paste0("/brahms/lis/pan-human/outputs/", tissue)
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
if (!is.null(disco)) {
  print("reference will be disco")
  ref <- disco
  Project(ref) <- "disco"
  reduction.name = "spca"
  disco <- NULL
}

cells_to_sketch <- config$cells_to_sketch[i]
cells_to_sketch <- eval(parse(text = cells_to_sketch))

source("create_full_tissue_objects.R")
debug(create_full_tissue_objects)
#step1
tissue_all_disco <- create_full_tissue_objects(tissue, ref, disco, reduction.name, datasets_to_remove, cells_to_sketch, plot_directory, object_directory)

tissue_all_disco[[]][rownames(tissue_all_disco[[]][tissue_all_disco$source == "czi",]),"dataset_id"] = "8e10f1c4-8e98-41e5-b65f-8cd89a887122"
tissue_all_disco[[]][rownames(tissue_all_disco[[]][tissue_all_disco$source == "czi",]),"cell_type"] = tissue_all_disco[[]][rownames(tissue_all_disco[[]][tissue_all_disco$source == "czi",]),"supercluster_term"]

# Get sketched object
#step2
sketched_tissue_all <- process_sketched_object(tissue_all_disco)

# Get unique combinations of celltypes in clusters for pairwise models 
#step3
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

# Remove amygdala
tissue_all_disco <- subset(tissue_all_disco, supercluster_term == "Amygdala excitatory", invert = T)
saveRDS(tissue_all_disco, paste0(object_directory, "/", tissue, "_final_object.rds"))

#### Create noncortex object ####

typec <- readRDS("/brahms/lis/pan-human/source/siletti/noncortex_typec_obj.rds")
typec <- FindVariableFeatures(typec)
typec <- ScaleData(typec)
typec <- RunPCA(typec)
typec <- FindNeighbors(typec,dims=1:50)
typec <- RunUMAP(typec,dims=1:50)

typec <- SketchData(typec, ncells = 50000)
typec <- ScaleData(typec)
typec <- RunPCA(typec)
typec <- FindNeighbors(typec,dims=1:50)
typec <- RunUMAP(typec,dims=1:50)

Idents(typec) <- "supercluster_term"
marker_list <- c()
for(celltype in sort(unique(typec[[]][,"supercluster_term"]))){
    markers <- FindMarkers(typec, ident.1 = celltype, max.cells.per.ident = 2000)
    markers <- markers %>%
      filter(avg_log2FC > 1)
    markers <- rownames(markers)[1:5]
    marker_list <- c(marker_list, markers)
}
marker_list <- marker_list[!grepl("^ENSG", marker_list)]
if(typec[['RNA']]@scale.data == NULL){
  typec <- ScaleData(typec)
}
cell_names <- Cells(subset(typec, downsample = 1000))
DefaultAssay(typec) <- "RNA"
DoHeatmap(typec, features=marker_list,group.by = "supercluster_term", cells = cell_names,  angle = 90, size = 4) + NoLegend()

# Subcluster cerebellar inhibitory and MSNs 
cereb <- subset(typec, supercluster_term == "Cerebellar inhibitory")
cereb <- RunPCA(cereb)
cereb <- FindNeighbors(cereb,dims=1:50)
cereb <- RunUMAP(cereb,dims=1:50)
cereb <- FindClusters(cereb, resolution = 0.1)
DimPlot(cereb, group.by="seurat_clusters", reduction="umap")
ggsave("/brahms/lis/pan-human/outputs/brain_typec/cerebellar_inhibitory_clusters.png")

a <- FindAllMarkers(cereb, group.by = "seurat_clusters")
for(i in unique(a$cluster)){
  print(paste0("Cluster", i, ":"))
  print(rownames(a[a$cluster == i,])[1:10])
}

Idents(typec) <- "supercluster_term"
typec <- AddMetaData(typec, metadata = cereb$seurat_clusters, col.name = "subcluster")
typec$subcluster <- recode(typec$subcluster, 
                           "0" = "Cerebellar inhibitory 0",
                           "1" = "Cerebellar inhibitory 1",
                           "2" = "Cerebellar inhibitory 2",
                           "3" = "Cerebellar inhibitory 3")
typec$subcluster <- as.character(typec$subcluster)                     
typec$subcluster_terms[typec$supercluster_term == "Cerebellar inhibitory"] <- typec$subcluster[typec$supercluster_term == "Cerebellar inhibitory"]
marker_list <- c()
marker_list2 <- list()  

Idents(typec) <- "subcluster_terms"
for (i in unique(a$cluster)) {
  name <- paste0("Cerebellar inhibitory ", i)
  marker <- FindMarkers(typec, ident.1 = name, max.cells.per.ident = 2000)
  marker <- marker %>%
    filter(avg_log2FC > 1)
  marker_list2[[name]] <- marker
  marker_list <- c(rownames(marker)[1:5], marker_list)
}

name <- paste0("Cerebellar inhibitory 0")
marker <- FindMarkers(cereb, ident.1 = 0, max.cells.per.ident = 2000)

name <- paste0("Cerebellar inhibitory 1")
marker2 <- FindMarkers(cereb, ident.1 = 1, max.cells.per.ident = 2000)

cereb <- ScaleData(cereb)
DoHeatmap(cereb, features = marker_list, group.by="seurat_clusters", angle = 90, size = 4)

DoHeatmap(cereb, features = c("CA8","PCP4","PAX2","CALB1","PVALB","FOXP2","ALDOC","ITPR1","CAR8","SLC1A6","TRPC3","CACNA1G","GRID2","GJD2"), group.by="seurat_clusters", angle = 90, size = 4)

FeaturePlot(typec, features='CA8')

msn <- subset(typec, supercluster_term == "Medium spiny neuron")
msn <- RunPCA(msn)
msn <- FindNeighbors(msn,dims=1:50)
msn <- RunUMAP(msn,dims=1:50)
msn <- FindClusters(msn, resolution = 0.01)

DimPlot(msn, group.by="seurat_clusters", reduction="umap")
DimPlot(typec, cells.highlight=Cells(msn),group.by="subcluster_terms", label=T, repel=T, label.size=2.5) + NoLegend()

Idents(msn) <- "supercluster_term"
typec <- AddMetaData(typec, metadata = msn$seurat_clusters, col.name = "subcluster_msn")
typec$subcluster_msn <- recode(typec$subcluster_msn, 
                           "0" = "MSN 0",
                           "1" = "MSN 1")
typec$subcluster_msn <- as.character(typec$subcluster_msn)                     
typec$subcluster_terms[typec$supercluster_term == "Medium spiny neuron"] <- typec$subcluster_msn[typec$supercluster_term == "Medium spiny neuron"]
marker_list3 <- c()
marker_list4 <- list()  
Idents(typec) <- "subcluster_terms"
for (i in unique(msn$seurat_clusters)) {
  name <- paste0("MSN ", i)
  marker <- FindMarkers(typec, ident.1 = name, max.cells.per.ident = 2000)
  marker <- marker %>%
    filter(avg_log2FC > 1) %>%
    head(10)
  marker_list4[[name]] <- marker
  marker_list3 <- c(rownames(marker)[1:5], marker_list3)
}

FeaturePlot(msn, features = "PENK", reduction = "umap")
FeaturePlot(msn, features = "DRD1", reduction = "umap")

msn <- ScaleData(msn)
DoHeatmap(msn, features = c("PENK","DRD2","DRD1","TAC1"), group.by="seurat_clusters", angle = 90, size = 4)

typec$subcluster_terms[which(is.na(typec$subcluster_terms))] <- typec$supercluster_term[which(is.na(typec$subcluster_terms))]

# Finalize cell type annotations
typec$subcluster_terms[typec$subcluster_terms == "MSN 0"] <- "D2 medium spiny neuron"
typec$subcluster_terms[typec$subcluster_terms == "MSN 1"] <- "D1 medium spiny neuron"
typec$subcluster_terms[typec$subcluster_terms == "Cerebellar inhibitory 0"] <- "SCGN inhibitory neuron"
typec$subcluster_terms[typec$subcluster_terms == "Cerebellar inhibitory 1"] <- "SCGN inhibitory neuron"
typec$subcluster_terms[typec$subcluster_terms == "Cerebellar inhibitory 2"] <- "PAX2 inhibitory neuron"
typec$subcluster_terms[typec$subcluster_terms == "Cerebellar inhibitory 3"] <- "PAX2 inhibitory neuron"

Idents(typec) <- "cell_type"
marker_list <- c()
DefaultAssay(typec) <- "sketch"
for(celltype in sort(unique(typec[[]][,"cell_type"]))){
    markers <- FindMarkers(typec, ident.1 = celltype, max.cells.per.ident = 1000)
    markers <- markers %>%
      filter(avg_log2FC > 1)
    markers <- rownames(markers)[1:5]
    marker_list <- c(marker_list, markers)
}

marker_list <- marker_list[!grepl("^ENSG", marker_list)]
cell_names <- Cells(subset(typec, downsample = 500))
DefaultAssay(typec) <- "RNA"
DoHeatmap(typec, features=marker_list,group.by = "cell_type", cells = cell_names,  angle = 90, size = 4) + NoLegend()
ggsave(paste0("/brahms/lis/pan-human/outputs/brain_typec/", "cell_type", "_heatmap.png"))

saveRDS(typec,"/brahms/lis/pan-human/outputs/brain_typec/brain_typec_final_object.rds")