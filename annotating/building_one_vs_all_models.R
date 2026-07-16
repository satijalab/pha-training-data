# one vs. all models 
# this has to be run after the pairwise models have been applied to the original predicted annotations

# this previously included the ability to modify a lot of options, but ive removed those as we've kind of settled on this
# but in case we want to bring some of those options back (like weighting) the code is near the bottom of verifying_annotations.R
create_models_with_markers_per_dataset <- function(ref, merged_query, assay, dataset, cell_type, markers) {
  selected_markers <- unique(c(markers$pos_markers, markers$neg_markers))
  # get the specific dataset by subsetting 
  X <- subset(merged_query, source == as.character(dataset))
  Y <- ifelse(X@meta.data$updated_annotations_full == cell_type, 1, 0)
  X <- as.data.frame(t(X[[assay]]$data[selected_markers, ]))
  data_df <- cbind(X, Class = factor(Y))
  
  # Check imbalance
  majority_count <- sum(Y == 0)
  minority_count <- sum(Y == 1)
  imbalance_ratio <- majority_count / minority_count
  if (imbalance_ratio > 2) {
    print("data is imbalanced")
    # Separate majority and minority samples
    majority_samples <- filter(data_df, Class == 0)
    minority_samples <- filter(data_df, Class == 1)
    # Check if minority samples need to be duplicated to reach a minimum count
    min_minority_count <- 10
    if (nrow(minority_samples) < min_minority_count) {
      times_to_duplicate <- ceiling(min_minority_count / nrow(minority_samples))
      print(paste("Number of minority samples before duplication:", nrow(minority_samples)))
      minority_samples <- do.call("rbind", replicate(times_to_duplicate, minority_samples, simplify = FALSE))
      print(paste("Number of minority samples after duplication:", nrow(minority_samples)))
    }
    # Determine new size for the majority class (aka all the other cells)
    # so if there were 200 minority cells, we would upsample 800 from the majority class (or however many there are)
    new_majority_size <- 4 * nrow(minority_samples)
    # if(cell_type %in% c("Alveolar macrophage", "Ventricular cardiomyocyte")){ # these cell types are really large so 
    #   new_majority_size <- 2 * nrow(minority_samples)
    # } else{ 
    #   new_majority_size <- 4 * nrow(minority_samples)
    # }
    # Sample from the majority class
    new_majority_size <- min(new_majority_size, nrow(majority_samples))
    
    set.seed(123)
    new_majority_samples <- sample_n(majority_samples, new_majority_size)
    
    # Combine back with the minority class
    balanced_data <- bind_rows(new_majority_samples, minority_samples)
    
    # Create and prep a recipe for the balanced data
    rec <- recipe(Class ~ ., data = balanced_data) %>%
      step_smote(Class)
    prep_rec <- prep(rec)
    smote_data <- bake(prep_rec, new_data = NULL)
    
    # Prepare X_balanced and Y_balanced
    Y_balanced <- as.numeric(as.character(smote_data$Class))  
    X_balanced <- dplyr::select(smote_data, -Class) %>% as.matrix()
  } else{
    # If imbalance is within acceptable range, use the original data
    Y_balanced <- as.numeric(as.character(data_df$Class))
    X_balanced <- dplyr::select(data_df, -Class) %>% as.matrix()
  }
  # Fit model based on regularization_type
  fit <- cv.glmnet(X_balanced, Y_balanced, family = "binomial", alpha = 0)
  print(fit)
  return(fit)
}

# Code to call the create model function - so I can parallelize it 
create_model_wrapper <- function(task, marker_list, merged_query, ref) {
  cell_type <- task$cell_type
  dataset <- task$dataset
  model_name <- model_name <- paste0("model_", cell_type, "_dataset_", dataset)
  
  cat("Working on", model_name, "\n")
  result <- tryCatch({
    fit <- create_models_with_markers_per_dataset(ref, merged_query = merged_query, 
                                                  assay = "sketch", dataset = dataset, 
                                                  cell_type = cell_type, markers = marker_list[[cell_type]])
    list(model_name = model_name, fit = fit, error = NULL)
  }, error = function(e) {
    cat("Error in creating model for", cell_type, ": ", e$message, "\n")
    list(model_name = model_name, fit = NULL, error = e$message)
  })
  
  return(result)
}

# Main function
get_one_vs_all_models <- function(merged_query, ref){
  # find markers for each cell type in disco ref and store them
  Idents(ref) <- "ct"
  cell_types <- unique(ref$ct)
  marker_list <- list()
  
  for (i in cell_types) {
    print(paste0("Finding markers for ", i))
    markers_one_vs_all <- FindMarkers(ref, ident.1 = i)
    
    # Positive markers
    pos_markers <- rownames(markers_one_vs_all[order(markers_one_vs_all$p_val, -(markers_one_vs_all$pct.1 - markers_one_vs_all$pct.2)),][1:60,])
    
    # Negative markers
    neg_markers <- rownames(markers_one_vs_all[order(-(markers_one_vs_all$pct.2 - markers_one_vs_all$pct.1), markers_one_vs_all$p_val),][1:40,])
    
    marker_list[[i]] <- list(pos_markers = pos_markers, neg_markers = neg_markers)
  }
  
  saveRDS(marker_list, paste0(object_directory, "/", tissue, "all_ref_markers.rds"))
  
  all_models_best_dataset <- list()
  # models that error out
  models_with_errors_dataset <- list()
  
  # get all combinations of celltype and dataset
  tasks <- expand.grid(cell_type = names(marker_list), dataset = unique(tissue_all_disco$source))
  
  # Number of cores
  num_cores <- 8
  
  # Run in parallel
  results <- mclapply(1:nrow(tasks), function(i) create_model_wrapper(tasks[i, ], marker_list, merged_query, ref), mc.cores = num_cores)
  for (res in results) {
    if (!is.null(res$error)) {
      models_with_errors_dataset[[res$model_name]] <- res$error
    } else {
      all_models_best_dataset[[res$model_name]] <- res$fit
    }
  }
  
  saveRDS(all_models_best_dataset, paste0(object_directory, "/", tissue, "_onevsall_models.rds"))
  return(all_models_best_dataset)
}
