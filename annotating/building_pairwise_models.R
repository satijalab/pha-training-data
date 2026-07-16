# Building pairwise models 
# just creating unique models so will have to take into account which way the classification is going when the majority and minority are switched

build_pairwise_models <- function(i, final_unique_combos, ref){
  major_ct <- as.character(final_unique_combos$Majority[i])
  minor_ct <- as.character(final_unique_combos$Minority[i])
  print(paste0("working on ", major_ct, " and ", minor_ct))
  model_name <- paste0(major_ct, "_", minor_ct)
  
  markers_major_minor <- FindMarkers(ref, ident.1 = major_ct, ident.2 = minor_ct, only.pos = TRUE)
  markers_minor_major <- FindMarkers(ref, ident.1 = minor_ct, ident.2 = major_ct, only.pos = TRUE)
  markers <- c(rownames(markers_major_minor[1:100, ]), rownames(markers_minor_major[1:100, ]))
  
  cells <- rownames(ref@meta.data[ref$ct %in% c(major_ct, minor_ct), ])
  
  X <- ref[["RNA"]]$data[markers, cells]
  Y <- ifelse(ref@meta.data[cells, ]$ct == major_ct, 1, 0)
  
  # Convert to dataframe for balancing
  if (class(X) == "RenameDims"){
    data_df <- as.data.frame(t(as(X, "dgCMatrix")))
  } else{
    data_df <- as.data.frame(t(X))
  }
  data_df$Class <- factor(Y)  # Ensure the class variable is a factor
  
  # Check imbalance and apply balancing if necessary
  majority_count <- sum(Y == 1)
  minority_count <- sum(Y == 0)
  if (majority_count > 20 * minority_count) {
    print("balancing classes, majority class > minority")
    majority_samples <- filter(data_df, Class == '1')
    minority_samples <- filter(data_df, Class == '0')
    
    new_majority_size <- 10 * nrow(minority_samples)  # Example threshold
    set.seed(123)
    new_majority_samples <- sample_n(majority_samples, new_majority_size)
    
    balanced_data <- bind_rows(new_majority_samples, minority_samples)
    
    rec <- recipe(Class ~ ., data = balanced_data) %>%
      step_smote(Class)
    prep_rec <- prep(rec)
    smote_data <- bake(prep_rec, new_data = NULL)
    
    Y_balanced <- smote_data$Class
    X_balanced <- dplyr::select(smote_data, -Class) %>% as.matrix()
  } else if (minority_count > 20 * majority_count) {
    print("balancing classes, minority class > majority")
    majority_samples <- filter(data_df, Class == '1')
    minority_samples <- filter(data_df, Class == '0')
    
    new_minority_size <- 10 * nrow(majority_samples)  # Example threshold
    set.seed(123)
    new_minority_samples <- sample_n(minority_samples, new_minority_size)
    
    balanced_data <- bind_rows(new_minority_samples, majority_samples)
    
    rec <- recipe(Class ~ ., data = balanced_data) %>%
      step_smote(Class)
    prep_rec <- prep(rec)
    smote_data <- bake(prep_rec, new_data = NULL)
    
    Y_balanced <- smote_data$Class
    X_balanced <- dplyr::select(smote_data, -Class) %>% as.matrix()
  } else {
    Y_balanced <- Y
    X_balanced <- as.matrix(t(X))
  }
  
  fit <- cv.glmnet(X_balanced, as.numeric(as.character(Y_balanced)), family = "binomial", alpha = 0)
  list(model_name = model_name, fit = fit)
  
}

get_pairwise_models <- function(final_unique_combos, tissue, ref){
  Idents(ref) <- "ct"
  DefaultAssay(ref) <- "RNA"
  
  models_pairwise_balanced <- list()

  # Number of cores
  num_cores <- 8
  
  # Run in parallel
  results <- mclapply(1:nrow(final_unique_combos), function(i) build_pairwise_models(i, final_unique_combos, ref), mc.cores = num_cores)
  # turn into list
  for (res in results) {
    if (!is.null(res)) {
      models_pairwise_balanced[[res$model_name]] <- res$fit
    }
  }
  
  saveRDS(models_pairwise_balanced, paste0(object_directory, "/", tissue, "_pairwise_models.rds"))
  return(models_pairwise_balanced)
}



