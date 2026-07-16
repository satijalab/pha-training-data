# applying one vs all models 

# Function to apply model and predict
apply_model_and_predict_per_dataset <- function(fit, data) {
  coef_fit <- coef(fit, s = "lambda.min")
  markers <- rownames(as.matrix(coef_fit))[-1]
  markers <- gsub("`", "", markers)
  if(length(grep("\\.AS1",markers)) > 0){
    # fix the AS1 markers to have periods instead of - to work with disco format
    names_to_change <- rownames(data)
    modified_rownames <- gsub("-AS1", ".AS1", names_to_change)
    dimnames(data) <- list(modified_rownames, colnames(data))
  }
  for (original_name in setdiff(markers, rownames(data))) {
    # Attempt to find a corrected name for each mismatched marker
    corrected_name <- gsub("\\.", "-", original_name)
    # If the corrected name exists in the current rownames, prepare to update it
    if (corrected_name %in% rownames(data)) {
      # Find the index of the corrected name in rownames(data)
      index_in_data <- which(rownames(data) == corrected_name)
      cat("Changing", rownames(data)[index_in_data], "to", original_name, "\n")
      # Update the rowname
      rownames(data)[index_in_data] <- original_name
    }
  }
  X_new <- as(data[markers, ,drop = F], "dgCMatrix")
  probabilities <- predict(fit, newx = t(X_new), type = "response", s = "lambda.min")
  return(probabilities)
}

identify_markers_across_bins <- function(tissue_all_disco, celltype) {
  Idents(tissue_all_disco) <- "updated_annotations_ridge_score_bin"
  conditions <- c("Lowest", "Low", "High", "Highest")
  bins <- c("[0-0.25)", "[0.25-0.5)", "[0.5-0.75)", "[0.75-1)")
  
  # find markers for different conditions
  markers_list <- lapply(bins, function(bin) {
    FindMarkers(tissue_all_disco, ident.1 = paste0(celltype, bin), logfc.threshold = 0.3, min.pct = 0.05)
  })
  
  # combine avg_log2FC from each condition into a single data frame
  genes <- c(rownames(markers_list[[4]])[1:6]) 
  avg_log2FC_data <- data.frame(
    Gene = rep(genes, 4),
    Condition = factor(rep(conditions, each = length(genes)),
                       levels = conditions),
    avg_log2FC = unlist(lapply(markers_list, function(markers) {
      markers[genes, "avg_log2FC"]
    }))
  )
  
  # plot
  p1 <- ggplot(avg_log2FC_data, aes(x = Condition, y = avg_log2FC, group = Gene, color = Gene)) +
    geom_line() +
    geom_point() +
    theme_minimal() +
    labs(title = paste(celltype, ": Gene Expression Change Across Conditions"),
         x = "Condition",
         y = "Average Log2 Fold Change")
  
  return(list(plot = p1, markers_list = markers_list))
}


###### Main function  ######
apply_one_vs_all_models <- function(tissue_all_disco, ref_source, one_vs_all_models, merged_query, plot_directory, object_directory){
  
  # but now want to get them all into one column again 
  tissue_all_disco$one_vs_all_score <- NA
  for (cell_type in unique(tissue_all_disco$updated_annotations_full)) {
    for (dataset in unique(tissue_all_disco$source)){
      print(paste0(cell_type, "_", dataset))
      valid_cells <-  tissue_all_disco$source == as.character(dataset) & tissue_all_disco$updated_annotations_full == as.character(cell_type)
      if (any(valid_cells)){
        print("valid cells")
        cells <- colnames(subset(tissue_all_disco, source == as.character(dataset) & updated_annotations_full == as.character(cell_type)))
        model_name <- check_markers_by_celltype(tissue_all_disco, "sketch", dataset, cell_type)
        fit <- one_vs_all_models[[model_name]]
        if (is.null(fit)){
          print("no model found")
          next
        }
        data <- tissue_all_disco[["RNA"]]$data[, cells, drop = F]  #
        # Prediction step
        probabilities <- apply_model_and_predict_per_dataset(fit, data)
        if (anyNA(probabilities)){
          print(paste0(cell_type, " has NA values in probabilities"))
        }
        tissue_all_disco$one_vs_all_score[cells] <- probabilities
      } else{
        cat("No cells found for cell type", cell_type, "and dataset", dataset, "\n")
      }
    }
  }
  
  # and do the same for original cell types 
  ### THIS IS PURELY FOR VISUILIZATION PURPOSES
  tissue_all_disco$one_vs_all_score_ogct <- NA
  for (cell_type in unique(tissue_all_disco$predicted.celltype)) {
    for (dataset in unique(tissue_all_disco$source)){
      print(paste0(cell_type, "_", dataset))
      valid_cells <-  tissue_all_disco$source == as.character(dataset) & tissue_all_disco$predicted.celltype == as.character(cell_type)
      if (any(valid_cells)){
        print("valid_cells")
        cells <- colnames(subset(tissue_all_disco, source == as.character(dataset) & predicted.celltype == as.character(cell_type)))
        model_name <- paste0("model_", cell_type, "_dataset_", dataset)
        fit <- one_vs_all_models[[model_name]]
        if (is.null(fit)){
          next
        }
        data <- tissue_all_disco[["RNA"]]$data[, cells, drop = F]  #
        # Prediction step
        probabilities <- apply_model_and_predict_per_dataset(fit, data)
        if (anyNA(probabilities)){
          print(paste0(cell_type, " has NA values in probabilities"))
        }
        tissue_all_disco$one_vs_all_score_ogct[cells] <- probabilities
      } else{
        cat("No cells found for cell type", cell_type, "and dataset", dataset, "\n")
      }
    }
  }
  
  # ########## Compute module scores #########
  # marker_list <- readRDS(paste0(object_directory, "/", tissue, "all_disco_markers.rds"))
  # # Module Score 
  # for (i in names(marker_list)){
  #   tissue_all_disco <- AddModuleScore(tissue_all_disco, features = list(marker_list[[i]]$gene[1:50]), name = paste0(i, "_sig"))
  # }
  # 
  # ######### Plotting ########
  # # One vs. all score vs. Module Score
  # library(ggpubr)
  # cell_type = "Vascular smooth muscle cell"
  # score_name = "one_vs_all_score"
  # y_var_name = paste0(cell_type, "_sig1")
  # ct_sub <- tissue_all_disco@meta.data[tissue_all_disco$updated_annotations_full == cell_type,]
  # p <- ggplot(data = ct_sub, aes(x = !!syms(score_name), y = !!sym(y_var_name), color = source)) +
  #   geom_point(alpha = 0.6) +
  #   geom_smooth(method = "lm", se = FALSE, color = "blue") +
  #   stat_cor(method = "pearson", label.x = 0.05, label.y = 3.5, color = "black") +
  #   ggtitle(cell_type)
  # p
  # 
  # # How features change across score bins
  breaks <- seq(from = 0, to = 1, by = 0.25)
  tissue_all_disco$ridge_score_bin <- cut(tissue_all_disco$one_vs_all_score, breaks, include.lowest = TRUE, right = FALSE,
                                         labels = paste0("[", seq(0, 0.75, by = 0.25), "-", seq(0.25, 1, by = 0.25), ")"))
  # tissue_all_disco$updated_annotations_ridge_score_bin <- paste0(tissue_all_disco$updated_annotations_full, tissue_all_disco$ridge_score_bin)
  # 
  # Idents(tissue_all_disco) <- "updated_annotations_ridge_score_bin"
  # results <- identify_markers_across_bins(tissue_all_disco, "Vascular smooth muscle cell")
  # 
  # 
  # vsmc_lowest <- FindMarkers(tissue_all_disco, ident.1 = "Vascular smooth muscle cell[0-0.25)", logfc.threshold = 0.3, min.pct = 0.05)
  # vsmc_low <- FindMarkers(tissue_all_disco, ident.1 = "Vascular smooth muscle cell[0.25-0.5)", logfc.threshold = 0.3, min.pct = 0.05)
  # vsmc_high <- FindMarkers(tissue_all_disco, ident.1 = "Vascular smooth muscle cell[0.5-0.75)", logfc.threshold = 0.3, min.pct = 0.05)
  # vsmc_highest <- FindMarkers(tissue_all_disco, ident.1 = "Vascular smooth muscle cell[0.75-1)", logfc.threshold = 0.3, min.pct = 0.05)
  # 
  # # assuming vsmc_highest, vsmc_high, vsmc_low, and vsmc_lowest are data frames with genes as rows and columns including avg_log2FC
  # # ensure the gene names (row names) are consistent across all data frames
  # 
  # # combine avg_log2FC from each condition into a single data frame
  # genes <- c(rownames(vsmc_highest)[1:6], "MYH11")
  # conditions <- c("Highest", "High", "Low", "Lowest")
  # avg_log2FC_data <- data.frame(
  #   Gene = rep(genes, 4),
  #   Condition = factor(rep(conditions, each = length(genes)),
  #                      levels = c("Highest", "High", "Low", "Lowest")),
  #   avg_log2FC = c(
  #     vsmc_highest[genes, "avg_log2FC"],
  #     vsmc_high[genes, "avg_log2FC"],
  #     vsmc_low[genes, "avg_log2FC"],
  #     vsmc_lowest[genes, "avg_log2FC"]
  #   )
  # )
  # # plot
  # p1 <- ggplot(avg_log2FC_data, aes(x = Condition, y = avg_log2FC, group = Gene, color = Gene)) +
  #   geom_line() +
  #   geom_point() +
  #   theme_minimal() +
  #   labs(title = "VSMC: Gene Expression Change Across Conditions",
  #        x = "Condition",
  #        y = "Average Log2 Fold Change")
  # 
  # AT2_lowest <- FindMarkers(tissue_all_disco, ident.1 = "AT2[0-0.25)", logfc.threshold = 0.3, min.pct = 0.05)
  # AT2_low <- FindMarkers(tissue_all_disco, ident.1 = "AT2[0.25-0.5)", logfc.threshold = 0.3, min.pct = 0.05)
  # AT2_high <- FindMarkers(tissue_all_disco, ident.1 = "AT2[0.5-0.75)", logfc.threshold = 0.3, min.pct = 0.05)
  # AT2_highest <- FindMarkers(tissue_all_disco, ident.1 = "AT2[0.75-1)", logfc.threshold = 0.3, min.pct = 0.05)
  # 
  # # combine avg_log2FC from each condition into a single data frame
  # genes <- c(rownames(AT2_highest)[1:6])
  # conditions <- c("Highest", "High", "Low", "Lowest")
  # avg_log2FC_data <- data.frame(
  #   Gene = rep(genes, 4),
  #   Condition = factor(rep(conditions, each = length(genes)),
  #                      levels = c("Highest", "High", "Low", "Lowest")),
  #   avg_log2FC = c(
  #     AT2_highest[genes, "avg_log2FC"],
  #     AT2_high[genes, "avg_log2FC"],
  #     AT2_low[genes, "avg_log2FC"],
  #     AT2_lowest[genes, "avg_log2FC"]
  #   )
  # )
  # # plot
  # p2 <- ggplot(avg_log2FC_data, aes(x = Condition, y = avg_log2FC, group = Gene, color = Gene)) +
  #   geom_line() +
  #   geom_point() +
  #   theme_minimal() +
  #   labs(title = "AT2: Gene Expression Change Across Conditions",
  #        x = "Condition",
  #        y = "Average Log2 Fold Change")
  # 
  # 
  # Idents(tissue_all_disco) <- "updated_annotations_ridge_score_bin"
  # Alveolar_macrophage_lowest <- FindMarkers(tissue_all_disco, ident.1 = "Alveolar macrophage[0-0.25)", logfc.threshold = 0.3, min.pct = 0.05)
  # Alveolar_macrophage_low <- FindMarkers(tissue_all_disco, ident.1 = "Alveolar macrophage[0.25-0.5)", logfc.threshold = 0.3, min.pct = 0.05)
  # Alveolar_macrophage_high <- FindMarkers(tissue_all_disco, ident.1 = "Alveolar macrophage[0.5-0.75)",  logfc.threshold = 0.3, min.pct = 0.05)
  # Alveolar_macrophage_highest <- FindMarkers(tissue_all_disco, ident.1 = "Alveolar macrophage[0.75-1)", logfc.threshold = 0.3, min.pct = 0.05)
  # 
  # # combine avg_log2FC from each condition into a single data frame
  # genes <- c(rownames(Alveolar_macrophage_highest)[1:6])
  # conditions <- c("Highest", "High", "Low", "Lowest")
  # avg_log2FC_data <- data.frame(
  #   Gene = rep(genes, 4),
  #   Condition = factor(rep(conditions, each = length(genes)),
  #                      levels = c("Highest", "High", "Low", "Lowest")),
  #   avg_log2FC = c(
  #     Alveolar_macrophage_highest[genes, "avg_log2FC"],
  #     Alveolar_macrophage_high[genes, "avg_log2FC"],
  #     Alveolar_macrophage_low[genes, "avg_log2FC"],
  #     Alveolar_macrophage_lowest[genes, "avg_log2FC"]
  #   )
  # )
  # # plot
  # p3 <- ggplot(avg_log2FC_data, aes(x = Condition, y = avg_log2FC, group = Gene, color = Gene)) +
  #   geom_line() +
  #   geom_point() +
  #   theme_minimal() +
  #   labs(title = "Alveolar macrophage: Gene Expression Change Across Conditions",
  #        x = "Condition",
  #        y = "Average Log2 Fold Change")
  # 
  # Look at how scores change after switching 
  # subset to just the switched or just a specific cell type
  b <- subset(tissue_all_disco@meta.data, Original_Class_new_full != Balanced_Prediction_Class_full)
  
  p1 <- plot_classifier_scores_density(b, original_score_col = "one_vs_all_score_ogct", switched_score_col = "one_vs_all_score")
  plot_filename <- paste(plot_directory, "/", tissue, "_scores_after_switching_density.png", sep="")
  ggsave(plot_filename, plot = p1, width = 10, height = 8)
  p2 <- plot_classifier_scores(b, original_score_col = "one_vs_all_score_ogct", switched_score_col = "one_vs_all_score", cell_type_col = "Balanced_Prediction_Class_full")
  plot_filename <- paste(plot_directory, "/", tissue, "_scores_after_switching.png", sep="")
  ggsave(plot_filename, plot = p2, width = 10, height = 8)
  p3 <- plot_binned_scores(b, original_score_col = "one_vs_all_score_ogct", switched_score_col = "one_vs_all_score")
  plot_filename <- paste(plot_directory, "/", tissue, "_scores_after_switching_binned.png", sep="")
  ggsave(plot_filename, plot = p3, width = 10, height = 8)
  
  tissue_all_pseudobulk_dataset <- AggregateExpression(tissue_all_disco, assays = "RNA", group.by = c("updated_annotations_full", "dataset_id"), return.seurat = T)
  Idents(tissue_all_pseudobulk_dataset) <- "updated_annotations_full"
  tissue_all_pseudobulk_dataset <- BuildClusterTree(tissue_all_pseudobulk_dataset, features = VariableFeatures(tissue_all_disco), reorder = T)
  # get top 3 markers for each annotation and against each closest neighbor
  dist_matrix <- cophenetic(tissue_all_pseudobulk_dataset@tools$BuildClusterTree)
  closest_neighbors <- apply(dist_matrix, 1, function(x) names(sort(x)[2]))
  closest_neighbors <- closest_neighbors[closest_neighbors != "root"]
  closest_neighbors <- data.frame(
    Cluster = names(closest_neighbors),
    NearestNeighbor = unname(closest_neighbors)
  )


  types <- levels(tissue_all_pseudobulk_dataset)
  Idents(tissue_all_disco) <- "updated_annotations_full"
  markers <- c()
  markers_output <- list()
  for (i in seq_along(types)){
    model_name <- paste0("model_", types[i], "_dataset_", ref_source)
    coef_fit <- coef(one_vs_all_models[[model_name]], s = "lambda.min")
    type_markers <- rownames(as.matrix(coef_fit))[-1]
    combo <- closest_neighbors[i,]
    closest_markers <- FindMarkers(tissue_all_disco, ident.1 = combo$Cluster, ident.2 = combo$NearestNeighbor, 
                                  logfc.threshold = 1, min.pct = 0.1, max.cells.per.ident = 10000, only.pos = T)
    markers <- c(markers, c(type_markers[1:3], rownames(closest_markers)[1:3]))
    markers_output[[types[i]]]$against_all <- type_markers[1:10]
    markers_output[[types[i]]]$nearest_neighbor <- combo$NearestNeighbor
    markers_output[[types[i]]]$against_neighbor <- rownames(closest_markers)[1:10]
  }
  saveRDS(markers_output, paste0(plot_directory, "/", tissue, "_markers_against_all_and_neighbors.rds"))
  
  p1 <- DoHeatmap(tissue_all_pseudobulk_dataset, features = markers, draw.lines = F) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_pseudobulk_annotations_dataset_id.png", sep="")
  ggsave(plot_filename, plot = p1, width = 12, height = 20)
  
  # Pseudobulk heatmap of all cells in heart
  tissue_all_pseudobulk_ct <- AggregateExpression(tissue_all_disco, assays = "RNA", group.by = c("updated_annotations_full"), return.seurat = T)
  Idents(tissue_all_pseudobulk_ct) <- "updated_annotations_full"
  levels(tissue_all_pseudobulk_ct) <- levels(tissue_all_pseudobulk_dataset)

  p2 <- DoHeatmap(tissue_all_pseudobulk_ct, features = unique(markers), draw.lines = F) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_pseudobulk_annotations.png", sep="")
  ggsave(plot_filename, plot = p2, width = 12, height = 20)
  
  tissue_all_pseudobulk_source <- AggregateExpression(tissue_all_disco, assays = "RNA", group.by = c("updated_annotations_full", "source"), return.seurat = T)
  Idents(tissue_all_pseudobulk_source) <- "updated_annotations_full"
  levels(tissue_all_pseudobulk_source) <- levels(tissue_all_pseudobulk_dataset)

  p3 <- DoHeatmap(tissue_all_pseudobulk_source, features = markers, draw.lines = F) + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_pseudobulk_annotations_source.png", sep="")
  ggsave(plot_filename, plot = p3, width = 12, height = 20)
  

  #Confusion matrix: previous vs. new annotation 
  # All
  vec1 <- tissue_all_disco$cell_type
  vec2 <- tissue_all_disco$updated_annotations_full
  cm <- table(vec1, vec2)
  cm <- as.data.table(cm)
  # Filter for only combinations with at least 100 cells total
  filtered_cm <- cm[N >= 100]
  p1 <- ggplot(filtered_cm, aes(x=vec1, y=vec2, fill = N)) + 
    geom_tile() + 
    scale_fill_distiller(palette = "Reds", direction = 1) + 
    geom_text(aes(label = ifelse(N > 0, N, "")), color="black", size=3) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size=10), 
          axis.text.y = element_text(size=10)) + 
    labs(x = "Original Class", y = "New Class")
  plot_filename <- paste(plot_directory, "/", tissue, "_confusion_matrix_ALL_at_least_20.png", sep="")
  ggsave(plot_filename, plot = p1, width = 10, height = 8)
  # Per source
  for (source in unique(tissue_all_disco$source)){
    vec1 <- tissue_all_disco@meta.data[tissue_all_disco$source == source,]$cell_type
    vec2 <- tissue_all_disco@meta.data[tissue_all_disco$source == source,]$updated_annotations_full
    if (all(is.na(vec1))){
      print(paste0(source, " has no original annotations"))
      next
    }
    cm <- table(vec1, vec2)
    p2 <- ggplot(as.data.table(cm), aes(x=vec1, y=vec2, fill = N)) + geom_tile() + scale_fill_distiller(palette = "Reds", direction = 1) + geom_text(aes(label = ifelse(N > 0, N, "")), color="black", size = 2) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = "Original Class", y = "New Class")
    plot_filename <- paste(plot_directory, "/", tissue, "_confusion_matrix_", source, ".png", sep="")
    ggsave(plot_filename, plot = p2, width = 12, height = 12)
  }
  
  # Cells that pass certain annotation score
  for (i in c(0.25, 0.5, 0.75)){
    vec1 <- tissue_all_disco@meta.data[tissue_all_disco$one_vs_all_score > i,]$cell_type
    vec2 <- tissue_all_disco@meta.data[tissue_all_disco$one_vs_all_score > i,]$updated_annotations_full
    cm <- table(vec1, vec2)
    p3 <- ggplot(as.data.table(cm), aes(x=vec1, y=vec2, fill = N)) + geom_tile() + scale_fill_distiller(palette = "Reds", direction = 1) + geom_text(aes(label = ifelse(N > 0, N, "")), color="black", size = 2) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = "Original Class", y = "New Class")
    plot_filename <- paste(plot_directory, "/", tissue, "_confusion_matrix_greater_than_", i, ".png", sep="")
    ggsave(plot_filename, plot = p3, width = 12, height = 12)
  }
  

  # UMAPS  

  # this to have a full somewhat unsupervised pca 
  # in the future could just run these directly on the sketched assay here
  tissue_all_disco[["merged.pca"]] <- merged_query[["merged.pca"]]
  tissue_all_disco[["merged.umap"]] <- merged_query[["merged.umap"]]
  tissue_all_disco <- ProjectData(
    object = tissue_all_disco,
    assay = "RNA",
    full.reduction = "pca.full",
    sketched.assay = "sketch",
    sketched.reduction = "merged.pca",
    umap.model = "merged.umap",
    dims = 1:50
  )
  
  p1 <- DimPlot(tissue_all_disco, reduction = "full.merged.umap", label = T, repel = T, alpha = 0.1, group.by = "updated_annotations_full") + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_UMAP_final_annot.png", sep="")
  ggsave(plot_filename, plot = p1, width = 10, height = 8)
  
  p2 <- DimPlot(tissue_all_disco, reduction = "full.merged.umap", label = T, repel = T, alpha = 0.1, group.by = "cell_type") + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_UMAP_og_annot.png", sep="")
  ggsave(plot_filename, plot = p2, width = 10, height = 8)
  
  p3 <- DimPlot(tissue_all_disco, reduction = "full.merged.umap", label = T, repel = T, alpha = 0.1, group.by = "updated_annotations_full", split.by = "source") + NoLegend()
  plot_filename <- paste(plot_directory, "/", tissue, "_full_UMAP_final_annot_split.png", sep="")
  ggsave(plot_filename, plot = p3, width = 10, height = 8)
  
  # Dataset specific umaps 
  dataset_umap_dir <- paste(plot_directory, "/dataset_umaps", sep="")
  if (!dir.exists(dataset_umap_dir)) {
    dir.create(dataset_umap_dir)
  }
  for (dataset in unique(tissue_all_disco$dataset_id)){
    p <- DimPlot(tissue_all_disco, cells = rownames(tissue_all_disco@meta.data[tissue_all_disco@meta.data$dataset_id == dataset, ]), 
              group.by = "updated_annotations_full", reduction = "full.merged.umap", 
              label = T, repel = T, alpha = 0.1) + NoLegend() + ggtitle(paste("Dataset", dataset))
    plot_filename <- paste(dataset_umap_dir, "/", dataset, "_umap.png", sep="")
    ggsave(plot_filename, plot = p, width = 10, height = 8)

  }
  # Top assessed by pairwise
  top_assessed_pairwise <- head(sort(table(tissue_all_disco$Type_comparison_new_full), decreasing = T), n = 20)
  write.csv(top_assessed_pairwise,  paste(plot_directory, "/", tissue, "_top_assessed_pairwise.csv", sep=""))
  
  # How many annotations switch
  switching <- as.data.frame(table(tissue_all_disco$predicted.celltype, tissue_all_disco$updated_annotations_full))
  mismatches <- switching %>%
    filter(Var1 != Var2)
  number_switch <- sum(mismatches$Freq)
  mismatches_ranked <- mismatches %>%
    arrange(desc(Freq))
  write.csv(head(mismatches_ranked, n = 20), paste(plot_directory, "/", tissue, "_switching_mismatches_ranked.csv", sep=""))
  
  # One vs. all score bins by source
  score_bins <- table(tissue_all_disco$ridge_score_bin, tissue_all_disco$source)
  write.csv(score_bins,  paste(plot_directory, "/", tissue, "_score_bins.csv", sep=""))
  
  return(tissue_all_disco)

}


####### Looking at how the switching impacts one vs. all scores ############

plot_binned_scores <- function(data, original_score_col, switched_score_col, bin_width = 0.1) {
  # Bin scores into intervals
  data$Bin_Original <- cut(data[[original_score_col]], breaks = seq(0, 1, by = bin_width), include.lowest = TRUE, labels = paste("[", seq(0, 0.9, by = bin_width), ",", seq(bin_width, 1, by = bin_width), ")", sep = ""))
  data$Bin_Switched <- cut(data[[switched_score_col]], breaks = seq(0, 1, by = bin_width), include.lowest = TRUE, labels = paste("[", seq(0, 0.9, by = bin_width), ",", seq(bin_width, 1, by = bin_width), ")", sep = ""))
  
  # Combine the binned data into a single column for plotting
  data_long <- tidyr::pivot_longer(data, cols = c("Bin_Original", "Bin_Switched"), names_to = "Score_Type", values_to = "Score_Bin")
  
  # Calculate the count of cells in each bin for both original and switched scores
  count_data <- data_long %>%
    dplyr::group_by(Score_Type, Score_Bin) %>%
    dplyr::summarise(Count = n(), .groups = 'drop')
  
  # Adjust Score_Type for clear labeling
  count_data$Score_Type <- dplyr::recode(count_data$Score_Type, "Bin_Original" = "Original", "Bin_Switched" = "Switched")
  
  # Plotting
  ggplot2::ggplot(count_data, ggplot2::aes(x = Score_Bin, y = Count, fill = Score_Type)) +
    ggplot2::geom_bar(stat = "identity", position = ggplot2::position_dodge()) +
    ggplot2::labs(x = "Score Bin", y = "Count", title = "Comparison of Binned Scores for Original vs. Switched Cell Types") +
    ggplot2::scale_fill_manual(values = c("Original" = "red", "Switched" = "blue")) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 65, vjust = 0.6))
  
  

  
}

plot_classifier_scores_density <- function(data, original_score_col, switched_score_col) {
  # Load necessary library
  library(ggplot2)
  
  # Create the scatter plot where overlapping points increase the density appearance
  ggplot(data, aes_string(x = original_score_col, y = switched_score_col)) +
    geom_point(alpha = 0.1, size = 2) +  # Adjust alpha for transparency, size as needed
    scale_color_gradient(low = "blue", high = "red") +  # Optional, if you have other coloring needs
    xlim(c(0, 1)) +  # Limit x-axis from 0 to 1
    ylim(c(0, 1)) +  # Limit y-axis from 0 to 1
    labs(x = "Original Cell Type Score", 
         y = "Switched Cell Type Score", 
         title = "Comparison of Classifier Scores") +
    theme_minimal() +
    theme(legend.position = "none")  # Hide legend, adjust as needed
}

plot_classifier_scores <- function(data, original_score_col, switched_score_col, cell_type_col) {
  # Load necessary library inside the function to ensure it's available
  library(ggplot2)
  
  # Create the scatter plot
  ggplot(data, aes_string(x = original_score_col, 
                          y = switched_score_col, 
                          color = cell_type_col)) +  # Dynamic column names
    geom_point(alpha = 0.6) +  # Adjust point transparency with alpha
    xlim(c(0, 1)) +  # Limit x-axis from 0 to 1
    ylim(c(0, 1)) +  # Limit y-axis from 0 to 1
    labs(x = "Original Cell Type Score", 
         y = "Switched Cell Type Score", 
         title = "Comparison of Classifier Scores",
         color = "Cell Type") +  # Label for the color legend
    theme_minimal()
}

plot_classifier_scores_cont <- function(data, original_score_col, switched_score_col, continuous_col) {
  # Load necessary library
  library(ggplot2)
  
  # Create a custom color scale
  # Let's assume high scores are "red", middle scores are "blue", and low scores are "green"
  custom_color_scale <- scale_color_gradientn(colors = c("green", "blue", "red"),
                                              values = scales::rescale(c(0, 0.4, 0.6, 1)), # Adjust the middle range if necessary
                                              limits = c(0, 1),
                                              name = "Score Intensity")
  
  # Create the scatter plot
  ggplot(data, aes_string(x = original_score_col, 
                          y = switched_score_col, 
                          color = continuous_col)) +  # Use the continuous value for coloring
    geom_point(alpha = 0.6) +  # Adjust point transparency with alpha
    xlim(c(0, 1)) +  # Limit x-axis from 0 to 1
    ylim(c(0, 1)) +  # Limit y-axis from 0 to 1
    labs(x = "Original Cell Type Score", 
         y = "Switched Cell Type Score", 
         title = "Comparison of Classifier Scores") +
    custom_color_scale +  # Apply the custom color scale
    theme_minimal()
}


