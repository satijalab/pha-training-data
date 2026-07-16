# applying pairwise models

apply_pairwise_models <- function(pairwise_models, tissue_all_disco, object_directory, plot_directory){
  all_query_full <- readRDS(paste0(object_directory, "/", tissue, "_full_dataset_objects_list.rds"))
  for (i in names(all_query_full)){ 
    print(paste0("on ", i))
    for (cluster in unique(all_query_full[[i]]$clusters_full)){
      # subset
      sub_cluster <- subset(all_query_full[[i]], clusters_full == cluster)
      # Calculate cell type frequencies within this cluster and filter out zero counts
      celltypes_df <- sub_cluster@meta.data %>%
        count(Cluster = clusters_full, CellType = predicted.celltype) %>%
        filter(n > 0)
      
      # Identify the majority cell type
      majority_celltype <- celltypes_df[which.max(celltypes_df$n), "CellType"]
      
      # Identify minority cell types
      minority_celltypes <- celltypes_df[celltypes_df$CellType != majority_celltype & celltypes_df$n > 0, "CellType"]
      
      # Identify the second most common cell type (most common minority) to compare to for majority cells
      most_common_minority_celltype <- celltypes_df$CellType[order(-celltypes_df$n)[2]]
      
      # get new annotations
      for (minority in minority_celltypes) {
        # get model
        model_name_1 <- paste(majority_celltype, minority, sep = "_") 
        model_name_2 <- paste(minority, majority_celltype, sep = "_") 
        majority_to_minority_order <- TRUE
        
        # Attempt to retrieve the first non-null model and determine the order
        if (!is.null(pairwise_models[[model_name_1]])) {
          fit <- pairwise_models[[model_name_1]]
          model_name <- model_name_1
          majority_to_minority_order <- TRUE  # Majority to minority order
        } else if (!is.null(pairwise_models[[model_name_2]])) {
          fit <- pairwise_models[[model_name_2]]
          model_name <- model_name_2
          majority_to_minority_order <- FALSE  # Minority to majority order
        } else {
          fit <- NULL  # No model found
        }
        
        if (is.null(fit)) {
          warning(paste("No model found for", model_name_1, "or", model_name_2))
        } else {
          coef_fit <- coef(fit, s = "lambda.min")
          markers <- rownames(as.matrix(coef_fit))[-1]
          cells <- rownames(sub_cluster@meta.data[sub_cluster$predicted.celltype == minority,])
          Y_new <- sub_cluster@meta.data[cells,]$predicted.celltype
          X_new <- sub_cluster[["RNA"]]$data[markers,cells, drop = F]
          # Predict probabilities for new data
          X_new <- as(X_new, "dgCMatrix")
          probabilities <- predict(fit, newx = t(X_new), type = "response", s = "lambda.min")
          
          # Switch prediction based on the order
          if (majority_to_minority_order) {
            # If the model was trained with majority as '1', then predictions align directly
            class_predictions <- ifelse(probabilities > 0.5, majority_celltype, minority)
          } else {
            # If the model was trained with minority as '1', switch the predictions
            class_predictions <- ifelse(probabilities > 0.5, minority, majority_celltype)
          }
          df_predictions <- data.frame(Lambda_Min_balanced = probabilities, 
                                       Class_Prediction_balanced = class_predictions, 
                                       Original_Class_new = Y_new,
                                       Type_comparison_new = rep(model_name, length(class_predictions)))
          names(df_predictions) <- c("Balanced_Prediction_Score_full", "Balanced_Prediction_Class_full", "Original_Class_new_full", "Type_comparison_new_full")
          
          all_query_full[[i]] <- AddMetaData(all_query_full[[i]], df_predictions)
          # if minority_celltype is the same as second majority, we'll also run the model on the majority cells
          if (minority == most_common_minority_celltype){
            print("running majority cells")
            coef_fit <- coef(fit, s = "lambda.min")
            markers <- rownames(as.matrix(coef_fit))[-1]
            cells <- rownames(sub_cluster@meta.data[sub_cluster$predicted.celltype == majority_celltype,])
            Y_new <- sub_cluster@meta.data[cells,]$predicted.celltype
            X_new <- sub_cluster[["RNA"]]$data[markers,cells, drop = F]
            # Predict probabilities for new data
            X_new <- as(X_new, "dgCMatrix")
            probabilities <- predict(fit, newx = t(X_new), type = "response", s = "lambda.min")
            
            # Switch prediction based on the order
            if (majority_to_minority_order) {
              # If the model was trained with majority as '1', then predictions align directly
              class_predictions <- ifelse(probabilities > 0.5, majority_celltype, minority)
            } else {
              # If the model was trained with minority as '1', switch the predictions
              class_predictions <- ifelse(probabilities > 0.5, minority, majority_celltype)
            }
            df_predictions <- data.frame(Lambda_Min_balanced = probabilities, 
                                         Class_Prediction_balanced = class_predictions, 
                                         Original_Class_new = Y_new,
                                         Type_comparison_new = rep(model_name, length(class_predictions)))
            names(df_predictions) <- c("Balanced_Prediction_Score_full", "Balanced_Prediction_Class_full", "Original_Class_new_full", "Type_comparison_new_full")
            
            all_query_full[[i]] <- AddMetaData(all_query_full[[i]], df_predictions)
            
          }
        }
      }
    }
  }
  DefaultAssay(tissue_all_disco) <- "RNA"
  
  # Add all the metadata annotations back onto merged_query
  for (i in names(all_query_full)){
    if(all(c("Balanced_Prediction_Score_full", "Balanced_Prediction_Class_full", 
             "Original_Class_new_full", "Type_comparison_new_full") %in% names(all_query_full[[i]]@meta.data) == TRUE)){
      
      tissue_all_disco <- AddMetaData(tissue_all_disco, all_query_full[[i]]@meta.data[,c("Balanced_Prediction_Score_full", "Balanced_Prediction_Class_full", 
                                                                           "Original_Class_new_full", "Type_comparison_new_full")])
    } else {
      print(i)
    }
  }
  
  tissue_all_disco@meta.data <- tissue_all_disco@meta.data %>%
    mutate(updated_annotations_full = if_else(is.na(Original_Class_new_full), predicted.celltype, Balanced_Prediction_Class_full))
  
  tissue_all_disco$predicted.celltype_updated_annotations_full <- paste0(tissue_all_disco$predicted.celltype, "_", tissue_all_disco$updated_annotations_full)
  
  top_3 <- names(sort(table(tissue_all_disco$Type_comparison_new_full), decreasing = T))[1:3]
  # assess 
  for (type_comparison in top_3){
    # Make heatmap sorting 
    sub <- subset(tissue_all_disco, Type_comparison_new_full == type_comparison)
    breaks <- seq(from = 0, to = 1, by = 0.1)
    sub$binned_scores_new <- cut(sub$Balanced_Prediction_Score_full, breaks, include.lowest = TRUE, right = FALSE,
                                 labels = paste0("[", seq(0, 0.9, by = 0.1), "-", seq(0.1, 1, by = 0.1), ")"))
    fit = pairwise_models[[type_comparison]]
    coef_fit <- coef(fit, s = "lambda.min")
    markers <- rownames(as.matrix(coef_fit))[-1]
    
    sub <- ScaleData(sub, markers)
    table(sub$Original_Class_new_full, sub$Balanced_Prediction_Class_full)
    # too many cells for these - should downsample if want to see sc-level 
    #p1 <- DoHeatmap(sub, features = markers[c(1:20, 100:120)],cells = names(sort(sub$Balanced_Prediction_Score_full)), group.by = "binned_scores_new", draw.lines = F)
    #p2 <- DoMultiBarHeatmap(sub, features = markers[c(1:20, 100:120)] ,cells = names(sort(sub$Balanced_Prediction_Score)), group.by = "updated_annotations", additional.group.by = "binned_scores_new", draw.lines = F)
    
    sub_pseudobulk_new <- AggregateExpression(sub, assays = "RNA", group.by = c("predicted.celltype_updated_annotations_full"), return.seurat = T)
    p1 <- DoHeatmap(sub_pseudobulk_new, features = markers[c(1:30, 100:130)], group.by = "predicted.celltype_updated_annotations_full", draw.lines = F)
    plot_filename <- paste(plot_directory, "/", tissue, "_", type_comparison, "_pseudobulk_pairwise_heatmap.png", sep="")
    ggsave(plot_filename, plot = p1, width = 10, height = 8)
    
    if (length(unique(sub$source)) > 1){
      sub_pseudobulk_new <- AggregateExpression(sub, assays = "RNA", group.by = c("predicted.celltype_updated_annotations_full", "source"), return.seurat = T)
      p2 <- DoMultiBarHeatmap(sub_pseudobulk_new, features = markers[c(1:30, 100:130)], group.by = "predicted.celltype_updated_annotations_full", additional.group.by = "source", draw.lines = F)
      plot_filename <- paste(plot_directory, "/", tissue, "_", type_comparison, "_pseudobulk_pairwise_source_heatmap.png", sep="")
      ggsave(plot_filename, plot = p2, width = 10, height = 8)
    }
    
    sub_pseudobulk_new <- AggregateExpression(sub, assays = "RNA", group.by = c("predicted.celltype_updated_annotations_full", "dataset_id"), return.seurat = T)
    p3 <- DoHeatmap(sub_pseudobulk_new, features = markers[c(1:30, 100:130)], group.by = "predicted.celltype_updated_annotations_full", draw.lines = F)
    plot_filename <- paste(plot_directory, "/", tissue,"_", type_comparison, "_pseudobulk_pairwise_dataset_id_heatmap.png", sep="")
    ggsave(plot_filename, plot = p3, width = 10, height = 8)
    
    if (length(unique(sub$source)) > 1){
      sub_pseudobulk_new <- AggregateExpression(sub, assays = "RNA", group.by = c("updated_annotations_full", "source", "binned_scores_new"), return.seurat = T)
      p4 <- DoMultiBarHeatmap(sub_pseudobulk_new, features = markers[c(1:30, 100:130)], group.by = "source", additional.group.by = "updated_annotations_full", draw.lines = F, names(sort(sub_pseudobulk_new$binned_scores_new)))
      plot_filename <- paste(plot_directory, "/", tissue,"_", type_comparison, "_pseudobulk_pairwise_scores_source_heatmap.png", sep="")
      ggsave(plot_filename, plot = p4, width = 10, height = 8)
    }
    
    sub_pseudobulk_new <- AggregateExpression(sub, assays = "RNA", group.by = c("updated_annotations_full", "dataset_id", "binned_scores_new"), return.seurat = T)
    p5 <- DoMultiBarHeatmap(sub_pseudobulk_new, features = markers[c(1:20, 100:120)] ,cells = names(sort(sub_pseudobulk_new$binned_scores_new)), group.by = "updated_annotations_full", additional.group.by = "binned_scores_new", draw.lines = F)
    plot_filename <- paste(plot_directory, "/", tissue,"_", type_comparison, "_pseudobulk_pairwise_scores_dataset_id_heatmap.png", sep="")
    ggsave(plot_filename, plot = p5, width = 10, height = 8)
    
  }
  return(tissue_all_disco)
}