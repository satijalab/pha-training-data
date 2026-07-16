library(Seurat)
library(SeuratData)
library(reticulate)
library(ggplot2)

# Functions
simulate_ambient <- function(counts,
                             n_droplets = 10000,
                             umi_min    = 1,
                             umi_max    = 500,
                             gamma      = 1.3,
                             size_param = 10,
                             seed       = NULL) {
  if (!is.null(seed)) set.seed(seed)

  pseudobulk <- rowSums(counts)
  prop <- pseudobulk / sum(pseudobulk)

  prop_gamma <- prop ^ gamma
  prop_gamma <- prop_gamma / sum(prop_gamma)

  n_genes <- length(prop_gamma)
  ambient <- matrix(0L, nrow = n_genes, ncol = n_droplets,
                    dimnames = list(names(prop_gamma),
                                    paste0("amb_", seq_len(n_droplets))))

  total_umis <- sample(umi_min:umi_max, n_droplets, replace = TRUE)

  for (j in seq_len(n_droplets)) {
    mu <- total_umis[j] * prop_gamma
    ambient[, j] <- rnbinom(n_genes, size = size_param, mu = mu)
  }

  return(ambient)
}

convert_seurat_to_h5ad <- function(seurat_obj, h5ad_file_path, use_counts = TRUE, use_data = FALSE, reductions = TRUE, metadata=TRUE) {
  # Export Seurat object to AnnData-compatible formats
  anndata <- import("anndata")
  scipy <- import("scipy.sparse")
  
  if (use_counts) data <- LayerData(seurat_obj, layer = "counts")
  if (use_data) data <- LayerData(seurat_obj, layer = "data")

  # Convert to Python AnnData
  csr_matrix_data <- scipy$csr_matrix(t((data)))
  csr_matrix_counts <- scipy$csr_matrix(t((data)))
  
  # Create the AnnData object
  ad <- anndata$AnnData(
    X = csr_matrix_counts,  # Use CSR matrix here
    var = data.frame(features = rownames(data), row.names = rownames(data))
  )
  
  if (metadata) {
    ad$obs <- seurat_obj@meta.data
  }
  # Add dimensional reduction data to .obsm
  if (reductions) {
    np <- import("numpy")
    for (name in names(seurat_obj@reductions)) {
      ad$obsm[name] <- np$array(as.matrix(Embeddings(seurat_obj, reduction = name)))
    }
  }
  
  
  # Save as H5AD
  ad$write_h5ad(h5ad_file_path)
  message("H5AD file saved at: ", h5ad_file_path)
}

h5ad_to_seurat <- function(
    h5ad_file, 
    embedding_key = NULL,
    var_name_col = NULL, 
    obs_name_col = NULL,
    condaenv      = NULL,
    counts = TRUE) {
  
  if (!is.null(condaenv)) {
    reticulate::use_condaenv(
      condaenv = condaenv,
      conda    = reticulate::conda_binary(),
      required = TRUE
    )
  }
  
  # Load required libraries
  requireNamespace("reticulate", quietly = TRUE)
  requireNamespace("Seurat", quietly = TRUE)
  requireNamespace("Matrix", quietly = TRUE)
  
  # Import required Python modules
  sp <- reticulate::import("scipy.sparse")
  anndata <- reticulate::import("anndata")
  
  # Read the h5ad file
  tryCatch({
    adata <- anndata$read_h5ad(h5ad_file)
  }, error = function(e) {
    stop(paste("Failed to read h5ad file:", e$message))
  })
  
  # Get cell names
  if (!is.null(obs_name_col) && obs_name_col %in% names(reticulate::py_to_r(adata$obs))) {
    cell_names <- reticulate::py_to_r(adata$obs[[obs_name_col]])
  } else {
    cell_names <- reticulate::py_to_r(adata$obs_names$to_list())
  }
  
  # Get feature names
  if (!is.null(var_name_col) && var_name_col %in% names(reticulate::py_to_r(adata$var))) {
    feature_names <- reticulate::py_to_r(adata$var[[var_name_col]])
    # Check for duplicates and make unique if necessary
    if (any(duplicated(feature_names))) {
      warning("Duplicate feature names found in var_name_col. Making names unique.")
      feature_names <- make.unique(feature_names)
    }
  } else {
    feature_names <- reticulate::py_to_r(adata$var_names$to_list())
  }
  
  # Extract the data matrix
  mat <- reticulate::py_to_r(adata$X)

  
  # now enforce genes×cells 
  datamat <- t(as.matrix(mat))
  
  rownames(datamat) <- feature_names
  colnames(datamat) <- cell_names
  
  # Create Seurat object based on counts parameter
  if (counts) {
    # If counts is TRUE, create with counts slot and normalize
    seurat_obj <- Seurat::CreateSeuratObject(counts = datamat)
    seurat_obj <- Seurat::NormalizeData(seurat_obj)
  } else {
    # If counts is FALSE, create with data slot
    seurat_obj <- Seurat::CreateSeuratObject(counts = datamat)
    
    if (as.character(packageVersion("Seurat")) >= "5.0.0") {
      # Seurat v5 approach - use LayerData
      seurat_obj <- Seurat::SetAssayData(
        object = seurat_obj,
        layer = "data",
        new.data = datamat,
        assay = "RNA"
      )
      
      seurat_obj <- Seurat::SetAssayData(
        object = seurat_obj,
        layer = "counts",
        new.data = NULL,
        assay = "RNA"
      )
    } else {
      # Seurat v4 and earlier approach - use direct slot access
      seurat_obj[["RNA"]]@data <- seurat_obj[["RNA"]]@counts
      seurat_obj[["RNA"]]@counts <- Matrix::Matrix(0, nrow = 0, ncol = 0)
    }
  }
  
  # Add metadata from AnnData if available
  if (!is.null(adata$obs)) {
    meta_data <- as.data.frame(reticulate::py_to_r(adata$obs))
    if (!is.null(obs_name_col) && obs_name_col %in% names(meta_data)) {
      rownames(meta_data) <- meta_data[[obs_name_col]]
    } else {
      rownames(meta_data) <- cell_names
    }
    # Ensure same order as Seurat object
    meta_data <- meta_data[colnames(seurat_obj), , drop = FALSE]
    seurat_obj@meta.data <- cbind(seurat_obj@meta.data, meta_data[, !colnames(meta_data) %in% colnames(seurat_obj@meta.data), drop = FALSE])
  }
  
  # Add feature metadata if available
  if (!is.null(adata$var)) {
    feature_meta <- as.data.frame(reticulate::py_to_r(adata$var))
    if (!is.null(var_name_col) && var_name_col %in% names(feature_meta)) {
      feature_meta_names <- feature_meta[[var_name_col]]
      if (any(duplicated(feature_meta_names))) {
        feature_meta_names <- make.unique(feature_meta_names)
      }
      rownames(feature_meta) <- feature_meta_names
    } else {
      rownames(feature_meta) <- feature_names
    }
    # Ensure same order as Seurat object
    feature_meta <- feature_meta[rownames(seurat_obj), , drop = FALSE]
    
    if (as.character(packageVersion("Seurat")) >= "5.0.0"){
      seurat_obj[["RNA"]][[]] <- feature_meta[, , drop = FALSE]
    } else{
      seurat_obj[["RNA"]]@meta.features <- cbind(seurat_obj[["RNA"]]@meta.features, 
                                             feature_meta[, !colnames(feature_meta) %in% colnames(seurat_obj[["RNA"]]@meta.features), drop = FALSE])
    }
    
  }
  
  # Add embeddings if key is provided and exists
  if (!is.null(embedding_key)) {
    obsm_keys <- reticulate::py_to_r(adata$obsm$keys())
    
    if (embedding_key %in% obsm_keys) {
      embedding <- reticulate::py_to_r(adata$obsm[embedding_key])
      
      # Ensure rownames match cell names
      if (!is.null(obs_name_col) && obs_name_col %in% names(reticulate::py_to_r(adata$obs))) {
        rownames(embedding) <- reticulate::py_to_r(adata$obs[[obs_name_col]])
      } else {
        rownames(embedding) <- cell_names
      }
      
      # Ensure embedding rownames are in the same order as the Seurat object columns
      common_cells <- intersect(colnames(seurat_obj), rownames(embedding))
      if (length(common_cells) < ncol(seurat_obj)) {
        warning("Not all cells have embedding coordinates. Only ", length(common_cells), " out of ", ncol(seurat_obj), " cells will have embeddings.")
      }
      
      # Create dimension reduction object
      seurat_obj[[paste0(embedding_key, "_embed")]] <- Seurat::CreateDimReducObject(
        embeddings = embedding[common_cells, , drop = FALSE],
        key = paste0(embedding_key, "_"),
        assay = Seurat::DefaultAssay(seurat_obj)
      )
    } else {
      warning("Embedding key '", embedding_key, "' not found in adata.obsm. Available keys: ", paste(obsm_keys, collapse = ", "))
    }
  }
  return(seurat_obj)
}

ConvertEnsembleToSymbol <- function(
  mat,
  species = 'human'
) {
  species <- match.arg(species, choices = c("human", "mouse"))

  if (species == "human") {
    library(org.Hs.eg.db)
    org.db <- org.Hs.eg.db
    symbol_col <- "SYMBOL"
  } else if (species == "mouse") {
    library(org.Mm.eg.db)
    org.db <- org.Mm.eg.db
    symbol_col <- "SYMBOL"
  }

  library(AnnotationDbi)
  library(dplyr)

  gene_ids <- rownames(mat)
  gene_ids_clean <- sub("\\..*", "", gene_ids)  # Remove version numbers

  mapped <- AnnotationDbi::select(org.db,
                                  keys = gene_ids_clean,
                                  columns = c("ENSEMBL", "SYMBOL"),
                                  keytype = "ENSEMBL")

  mapped <- mapped[!is.na(mapped[[symbol_col]]) & mapped[[symbol_col]] != "", ]
  mapped$orig.id <- gene_ids[match(mapped$ENSEMBL, gene_ids_clean)]
  mapped <- mapped[!is.na(mapped$orig.id), ]

  mat_filtered <- mat[mapped$orig.id, , drop = FALSE]
  rownames(mat_filtered) <- make.unique(mapped[[symbol_col]])

  return(mat_filtered)
}


# Prepare TS obj
tissue_name <- "" # Set the tissue name to the desired tissue, e.g., "brain", "lung", etc.
if(tissue_name == 'brain'){
  obj <- readRDS("/brahms/lis/pan-human/outputs/brain/brain_final_object_full.rds")
} else {
  obj <- h5ad_to_seurat(paste0("/brahms/lis/pan-human/source/tabulasapiens_v1/",tissue_name,".h5ad"))
}

config <- read.csv("qc/config.csv")
tissue_row <- config[config$tissue == tissue_name, ]
gamma <- tissue_row$gamma

counts <- obj[['RNA']]$counts
if(tissue_name != 'brain'){
  counts <- ConvertEnsembleToSymbol(counts)
}
obj2 <- CreateSeuratObject(counts=counts, meta.data=obj[[]])
obj2 <- NormalizeData(obj2)

# Run
ambient_mat <- simulate_ambient(counts,
                                n_droplets = 5000,
                                umi_min    = 1,
                                umi_max    = 500,
                                gamma      = gamma,
                                size_param = 12,
                                seed       = 42)
junk <- CreateSeuratObject(counts = ambient_mat,
                                assay = "RNA",
                                project = paste0("ambient_", tissue_name))

junk <- NormalizeData(junk)
# Plotting

p1 <- VlnPlot(junk, features=c('nCount_RNA','nFeature_RNA'), ncol = 2)
ggsave(paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/ncount_feature.png"),plot=p1,create.dir=T)

png(filename = paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/genewise_counts.png"), width = 800, height = 600)
gene_counts <- rowSums(ambient_mat)
hist(log10(gene_counts + 1), breaks = 50,
     main = "Gene-wise Expression Distribution (Log10)",
     xlab = expression(log[10]*"(Total Expression per Gene + 1)"), col = "forestgreen")

dev.off()

png(filename = paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/topgenes.png"), width = 800, height = 600)
gene_norm_counts <- rowMeans(junk[['RNA']]$data)
top_genes <- sort(gene_norm_counts, decreasing = TRUE)[1:25]
barplot(top_genes, las = 2, main = "Top Genes in Simulated Cells", col = "salmon", cex.names = 0.8)
dev.off()

obj2$ident <- "TS"
junk$ident <- "sim"
if(tissue_name == 'brain'){
  obj2 <- subset(obj2, nCount_RNA < 10000)
}
fullobj <- merge(obj2,junk)
fullobj <- JoinLayers(fullobj)
df <- FetchData(fullobj, vars = c("MALAT1", "nCount_RNA","ident"))
p4 <- ggplot(df, aes(x = nCount_RNA, y = .data[['MALAT1']], color = ident)) +
      geom_point(alpha = 0.5) +
      labs(x = "nCount_RNA", y = paste("Normalized", 'MALAT1'), title = 'MALAT1') +
      theme_minimal()

ggsave(paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/malat1.png"),plot=p4)

df <- FetchData(fullobj, vars = c("B2M", "nCount_RNA","ident"))
p5 <- ggplot(df, aes(x = nCount_RNA, y = .data[['B2M']], color = ident)) +
      geom_point(alpha = 0.5) +
      labs(x = "nCount_RNA", y = paste("Normalized", 'B2M'), title = 'B2M') +
      theme_minimal()

ggsave(paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/b2m.png"),plot=p5)

if(tissue_name == 'brain'){
  df <- FetchData(fullobj, vars = c("KCNIP4", "nCount_RNA","ident"))
  p6 <- ggplot(df, aes(x = nCount_RNA, y = .data[['KCNIP4']], color = ident)) +
        geom_point(alpha = 0.5) +
        labs(x = "nCount_RNA", y = paste("Normalized", 'KCNIP4'), title = 'KCNIP4') +
        theme_minimal()

  ggsave(paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/plots/",tissue_name,"_",gamma,"/kcnip4.png"),plot=p6)
}

# Save object
# saving normalized counts
convert_seurat_to_h5ad(junk, paste0("/brahms/lis/pan-human/neuralnet/training_obj/simulated/tsv1_", tissue_name, "_", gamma, ".h5ad"), use_counts = FALSE, use_data = TRUE, reductions = FALSE, metadata = FALSE)

