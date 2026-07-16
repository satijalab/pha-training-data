library(Seurat)
library(SeuratDisk)
library(BPCells)
library(presto)
library(dplyr)

tissue_list <- c(
  "adipose", "adrenal gland", "bladder","blood", "bone marrow",
  "breast", "eye", "gut", "heart", 
  "kidney", "lung", "ovary", "pancreas"
  "placenta", "skeletal muscle", "skin", "stomach", "testis", "thymus", 
  "lymph node", "spleen", 
  "liver"
)
disco_only <- TRUE

for (tissue_name1 in tissue_list) {
  num_features <- 500
  print(tissue_name1)
  path <- paste0("/brahms/mollag/meta_analysis/pan-human/outputs/",tissue_name1,"/",tissue_name1,"_final_object.rds")
  if(tissue_name1 %in% c("lymph node", "spleen")){
    path <- paste0("/brahms/mollag/meta_analysis/pan-human/outputs/flexible_pipeline/",tissue_name1,"/",tissue_name1,"_final_object.rds")
    disco_only <- FALSE
  }
  if(tissue_name1 %in% c("liver")){
    path <- paste0("/brahms/lis/pan-human/outputs/",tissue_name1,"/",tissue_name1,"_final_object.rds")
  }
  
  tissue_name1 <- gsub(" ","", tissue_name1)

  save_path <- paste0("/brahms/lis/pan-human/neuralnet/features/",tissue_name1,"_", num_features, ".txt")
  object <- readRDS(path)
  if(disco_only){
    save_path <- paste0("/brahms/lis/pan-human/neuralnet/features/mostly_disco/",tissue_name1,"_", num_features, ".txt")
    object <- subset(object, source == "disco")
  } 

  mat <- tryCatch(
  {
    as(object[['sketch']]$counts, 'dgCMatrix')
  },
  error = function(e) {
    as(object[['RNA']]$counts, 'dgCMatrix')
  }
)
 
  newobj <- CreateSeuratObject(mat, meta.data = object[[]][colnames(object[['sketch']]),])
  newobj[['RNA']]$data <- as(object[['sketch']]$data, 'dgCMatrix')

  Idents(newobj) <- 'updated_annotations_full'
  x=wilcoxauc(newobj)

  x$power <- abs(0.5-x$auc)*2 

  top_row_names <- list()

  for (grp in unique(x$group)) {
    top_rows <- x %>%
      filter(group == grp) %>%
      filter(logFC > 1) %>%
      arrange(desc(power)) %>%
      head(num_features)
    
    top_row_names[[as.character(grp)]] <- top_rows$feature
  }

  top_features <- unique(unlist(top_row_names))
  length(top_features)

  write.table(top_features, file = save_path)

  print(paste("Processed:", tissue_name1))
}