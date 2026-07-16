library(Matrix)
library(Seurat)
library(ggplot2)

find_inflection_point <- function(df) {
  #Filter out non-numbers
  df <- df[!is.na(df$rank) & !is.na(df$total) & df$rank > 0 & df$total > 0, ]
  
  #Sort by ascending barcode rank
  df <- df[order(df$rank), ]
  
  #Log10-transform
  log_rank <- log10(df$rank)
  log_total <- log10(df$total)
  
  #Get second derivative: most prominent point of inflection 
  curvature <- diff(diff(log_total)) / diff(diff(log_rank))
  
  #Pad with NA to match original length
  curvature_full <- c(NA, curvature, NA)
  
  #Inflection point = index where curvature is minimized
  inflection_index <- which.min(curvature_full)
  inflection_rank <- df$rank[inflection_index]
  
  return(inflection_rank)
}

#Set directory containing 10X gene expression h5 files
input_dir <- "BulkGeneExpressionData"
output_file <- "combined_junk_cells.rds"

#List all .h5 files in directory
h5_files <- list.files(input_dir, pattern = "\\.h5$", full.names = TRUE)
junk_list <- list()

#Loop through each h5 file
for (h5_file in h5_files) {
  message("Processing file: ", h5_file)
  
  #Read in raw counts
  raw_counts <- Read10X_h5(h5_file)
  
  #Skip if file is not matrix
  if (!inherits(raw_counts, "dgCMatrix")) {
    message("File has multiple modalities/unsupported format: ", h5_file, " — skipping...")
    next
  }
  
  #Skip empty datasets
  if (ncol(raw_counts) == 0) {
    message("Dataset is empty ", h5_file, ", skipping...")
    next
  }
  
  #Get barcode ranks
  br <- barcodeRanks(raw_counts)
  #Get either knee/inflection points (inflection underestimates, knee overestimates)
  inflection <- metadata(br)$inflection
  knee <- metadata(br)$knee
  
  #Dataframe to filter and rank barcodes
  df <- data.frame(
    barcode = colnames(raw_counts),
    rank = br$rank,
    total = br$total
  )
  
  #Find inflection point through derivatives
  changepoint <- tryCatch(find_inflection_point(df), error = function(e) NA)
  #Otherwise, use default inflection/knee point
  if (is.na(changepoint)) changepoint <- inflection
  
  junk_barcodes <- df$barcode[df$rank > changepoint]
  message("Junk barcodes found: ", length(junk_barcodes))
  
  #Create and subset Seurat object to the identified junk barcodes
  seurat_obj <- CreateSeuratObject(counts = raw_counts, min.features = 0, min.cells = 0)
  junk_cells <- subset(seurat_obj, cells = intersect(junk_barcodes, colnames(seurat_obj)))
  sample_name <- tools::file_path_sans_ext(basename(h5_file))
  junk_cells$orig.ident <- sample_name
  junk_list[[sample_name]] <- junk_cells
}

#Combine all junk cells into one Seurat object
if (length(junk_list) > 0) {
  combined_junk <- merge(junk_list[[1]], junk_list[-1])
  saveRDS(combined_junk, file = output_file)
  message("Saved combined junk cells: ", output_file)
  #Check if junk identified
  message("Junk cells/debris found: ", length(Cells(combined_junk)))
} else {
  message("No junk cells/debris found across any files.")
}
