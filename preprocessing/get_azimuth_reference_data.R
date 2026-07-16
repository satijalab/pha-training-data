library(BPCells)
library(Seurat)
library(Azimuth)

# Get Azimuth Datasets
# Can only do this for the ones we have counts data for

# Pancreas (35,289 cells)
pancreas <- readRDS("/brahms/mollag/meta_analysis/objects/azimuth_objects/pancreas_full_ref.rds")
DefaultAssay(pancreas) <- "RNA"
pancreas[["SCT"]] <- NULL
pancreas[["integrated"]] <- NULL
pancreas$cell_type <- pancreas$annotation.l1
pancreas$disease <- 'normal'
pancreas$donor_id <- paste0("pancreas_", pancreas$orig.ident)
pancreas$organism <-  'Homo sapiens'
pancreas$assay <- pancreas$tech

pancreas$suspension_type <-  "cell "
pancreas$tissue <-  'pancreas'
pancreas$tissue_general <- 'pancreas'
pancreas$batch_id <-  'pancreas_heart'
pancreas[['RNA']] <- as(pancreas[['RNA']], Class = 'Assay5')
pancreas[['RNA']]$counts <- write_matrix_dir(mat = pancreas[['RNA']]$counts,
                                          dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_pancreas_BPCells'
)
pancreas[["RNA"]]$data <- NULL
saveRDS(pancreas, "/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_pancreas.rds")

# Heart (656,509 cells)
heart <- readRDS("/brahms/mollag/czi/meta_analysis/heart.Rds")

heart$assay <- "assay"
heart@meta.data[heart$dataset == "science", ]$assay <- "10x 3' v3"
heart@meta.data[heart$dataset == "nature_cardio", ]$assay <- "10x 5' v1.1"
heart@meta.data[heart$dataset == "nature", ]$assay <- "10x 3' v3"
  # "10x 3' v3" for science paper
  # "10x 5' v1.1" for nature cardio
  # "10x 3' v3" for nature

# get annotations from finalized azimuth reference
heart_ref <- readRDS("/brahms/mollag/azimuth/snake/azimuth-references/human_heart/reference/ref.Rds")
heart <- AddMetaData(heart, heart_ref["celltype.l2"])

heart$cell_type <- heart$celltype.l2
heart$disease <- 'normal'
heart$donor_id <- heart$orig.ident
heart$organism <-  'Homo sapiens'

heart$suspension_type <-  heart$suspension
heart$tissue <-  'heart'
heart$batch_id <-  'azimuth_heart'
heart[['RNA']] <- as(heart[['RNA']], Class = 'Assay5')
heart[['RNA']]$counts <- write_matrix_dir(mat = heart[['RNA']]$counts,
  dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_heart_BPCells'
)
heart[["RNA"]]$data <- NULL
saveRDS(heart, "/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_heart.rds")

# Liver (79,492 cells)
liver <- readRDS("/brahms/mollag/czi/meta_analysis/liver.Rds")
sample_payen <- sub(".*GSM(\\d+).*", "GSM\\1", rownames(liver@meta.data[liver$dataset == "payen_v2",]))
liver@meta.data[liver$dataset == "payen_v2",]$orig.ident <- sample_payen
# don't have the donor info saved for this dataset, so for now specifying with dataset_only 
liver@meta.data[liver$dataset == "Ramachandran_healthy",]$orig.ident <- "Ramachandran_dataset_only"

liver$assay <- "assay"
liver@meta.data[liver$dataset == "aizarani_v1", ]$assay <- "mCEL-Seq2"
liver@meta.data[liver$dataset == "macparland_v1", ]$assay <- "10x 3' v2"
liver@meta.data[liver$dataset == "payen_v2", ]$assay <- "10x 3' v2"
liver@meta.data[liver$dataset == "Ramachandran_healthy", ]$assay <- "10x 3' v2"
liver@meta.data[liver$dataset == "zhang_healthy", ]$assay <- "10x 3' v2"

# get annotations from finalized azimuth reference
liver_annot <- read.csv("/brahms/mollag/azimuth/snake/azimuth-references/human_liver/annotations.csv", row.names =1)
liver <- AddMetaData(liver, liver_annot["celltype.l2"])

liver$cell_type <- liver$celltype.l2
liver$disease <- 'normal'
liver$donor_id <- liver$orig.ident
liver$organism <-  'Homo sapiens'

# all are single cell
liver$suspension_type <-  'cell'
liver$tissue <-  'liver'
liver$batch_id <-  'azimuth_liver'

liver[['RNA']] <- as(liver[['RNA']], Class = 'Assay5')
liver[['RNA']]$counts <- write_matrix_dir(mat = liver[['RNA']]$counts,
                                          dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_liver_BPCells'
)
liver[["RNA"]]$data <- NULL
saveRDS(liver, "/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_liver.rds")

# Adipose (160,075 cells)
adipose <- readRDS("/brahms/mollag/czi/meta_analysis/adipose.Rds")

adipose$assay <- "10x 3' v3"

# get annotations from finalized azimuth reference
adipose_annot <- read.csv("/brahms/mollag/azimuth/snake/azimuth-references/human_liver/annotations.csv", row.names =1)
adipose <- AddMetaData(adipose, adipose_annot[c("celltype.l1", "celltype.l2")])

adipose$cell_type <- adipose$celltype.l2
adipose$disease <- 'normal'
adipose$donor_id <- adipose$individual
adipose$organism <-  'Homo sapiens'

adipose$suspension_type <- "suspension"
nuclei <- c("01", "02", "04", "09", "10", "11", "12", "13", "253", "255", "254", "256", "266")
cell <- c("235", "236", "237", "238", "239", "240", "242", "248", "249")
adipose@meta.data[adipose$Number %in% nuclei,]$suspension_type <- "nuclei"
adipose@meta.data[adipose$Number %in% cell,]$suspension_type <- "cell"

adipose$tissue <-  'adipose'
adipose$batch_id <-  'azimuth_adipose'

adipose[['RNA']] <- as(adipose[['RNA']], Class = 'Assay5')
adipose[['RNA']]$counts <- write_matrix_dir(mat = adipose[['RNA']]$counts,
                                          dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_adipose_BPCells'
)
adipose[["RNA"]]$data <- NULL
saveRDS(adipose, "/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_adipose.rds")

# Gut
gut <- readRDS("/brahms/mollag/azimuth/azimuth-references-saved/human_gut/obj_scaled_up_100_pcs.rds")

gut$assay <- paste0("10x ", gut$`10X`)
gut$cell_type <- gut$celltype.l2
gut$disease <- 'normal'
gut$donor_id <- gut$`sample name`
gut$organism <-  'Homo sapiens'
gut$sex <- gut$Gender
gut$development_stage <- gut$Age_group

gut$suspension_type <-  'cell'
gut$tissue <-  gut$Region
gut$batch_id <-  'azimuth_intestine'

DefaultAssay(gut) <- "RNA"
gut <- JoinLayers(gut)
gut <- DietSeurat(gut,assays = "RNA", counts = TRUE)
gut[['RNA']]$counts <- write_matrix_dir(mat =gut[['RNA']]$counts,
                                            dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_gut_BPCells'
)

gut[["RNA"]]$data <- NULL
gut@tools$TransferSketchLabels <- NULL
saveRDS(gut, "/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_gut.rds")

# Spleen, blood, bone marrow, tonsil (curated by Yuhan Hao)
czi.obj <-  readRDS("/home/haoy/share/Reference_CZI/CZI_census/human_sketch_seurat.rds")

### pbmc
obj <- readRDS("/home/haoy/share/seurat4_pbmc/pbmc_multimodal_BP_seurat.rds")
obj[['ADT']] <- NULL
obj <- DietSeurat(object = obj, assays = 'RNA')

common.vars <- colnames(czi.obj[[]])[2:21]
obj@meta.data[, common.vars] <- 'unknown'

obj$assay <- "10x 3' v3"
obj$cell_type <- obj$celltype.l2
obj$disease <- 'normal'
obj$donor_id <- obj$donor
obj$organism <-  'Homo sapiens'

obj$suspension_type <-  'cell'
obj$tissue <-  'blood'
obj$batch_id <-  'azimuth_pbmc'

obj@meta.data <- obj@meta.data[,common.vars]
obj[['RNA']]$counts  <- write_matrix_dir(obj[['RNA']]$counts, '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_pbmc_BPCells')

saveRDS(obj, '/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_pbmc.rds')

### BMMC

obj <- readRDS("/brahms/haoy/Bridge-Integration/bmmc_rna.rds")
DefaultAssay(obj) <- 'RNA'
obj <- DietSeurat(object = obj, assays = 'RNA')

obj[['RNA']] <- as(obj[['RNA']], Class = 'Assay5')

obj[['RNA']]$counts <- write_matrix_dir(
  mat = obj[['RNA']]$counts,
  dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_bmmc_BPCells'
)
obj <- NormalizeData(obj)
ori.meta <- obj@meta.data

gc()

common.vars <- colnames(czi.obj[[]])[2:21]

obj@meta.data[, setdiff(common.vars, colnames(obj@meta.data))] <- NA


donor.na.1 <- intersect(which(is.na(obj$donor )),  grep(':', colnames(obj)))
donor.na.2 <- setdiff(which(is.na(obj$donor )), donor.na.1) 


obj$donor[donor.na.1] <- gsub( "BMMC_", "" ,sapply(strsplit(colnames(obj)[donor.na.1], split = ':'), '[', 1))
obj$donor[donor.na.2] <- 'donor_unknown'

obj$assay <- "10x 3' v3"
obj$cell_type <- as.character(obj$celltype.l2)
obj$disease <- 'normal'

obj$donor_id <- obj$donor
obj$organism <-  'Homo sapiens'

obj$suspension_type <-  'cell'
obj$tissue <-  'bone marrow'
obj$batch_id <-  'azimuth_bmmc'

obj$development_stage <- obj$age
obj$sex <- obj$sex

obj@meta.data <- obj@meta.data[,common.vars]
saveRDS(obj, '/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_bmmc.rds')

### Tonsil

obj <- readRDS("/home/haoy/share/Reference_CZI/Tonsil/20220215_tonsil_atlas_rna_seurat_obj.rds")

DefaultAssay(obj) <- 'RNA'
obj <- DietSeurat(object = obj, assays = 'RNA')

obj[['RNA']] <- as(obj[['RNA']], Class = 'Assay5')


obj[['RNA']]$counts <- write_matrix_dir(
  mat = obj[['RNA']]$counts,
  dir = '/brahms/mollag/meta_analysis/BPCells_directories/BPCells_azimuth_directories/azimuth_tonsil_BPCells/'
)
obj <- NormalizeData(obj)
obj[['RNA']]$scale.data <- NULL
ori.meta <- obj@meta.data


common.vars <- colnames(czi.obj[[]])[2:21]

obj@meta.data[, setdiff(common.vars, colnames(obj@meta.data))] <- NA

obj$cell_type <- as.character(obj$annotation_20220215)
obj$disease <- 'normal'

obj$organism <-  'Homo sapiens'

obj$suspension_type <-  'cell'
obj$tissue <-  'tonsil'
obj$batch_id <-  'azimuth_tonsil'

obj$development_stage <- obj$age

obj@meta.data <- obj@meta.data[,common.vars]

saveRDS(obj, '/brahms/mollag/meta_analysis/objects/azimuth_objects/azimuth_tonsil.rds')
