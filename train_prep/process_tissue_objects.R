library(Seurat)
library(SeuratDisk)
library(BPCells)
library(dplyr)
library(tibble)
library(ggplot2)

# Set up paths and tissue names
config <- read.csv("/brahms/lis/pan-human/neuralnet/training_obj/data/filter_config.csv")
tissue_name1 <- "" # changed to desired tissue name

tissue_row <- config[config$tissue == tissue_name1, ]
num_cells <- tissue_row$top
path_type <- tissue_row$path

path <- paste0("/brahms/mollag/meta_analysis/pan-human/outputs/",tissue_name1,"/",tissue_name1,"_final_object.rds")
slpath <- paste0("/brahms/lis/pan-human/outputs/",tissue_name1,"/",tissue_name1,"_final_object.rds")

tissue_name1 <- gsub(" ","", tissue_name1)
save_path <- paste0("/brahms/lis/pan-human/neuralnet/training_obj/unfiltered/",tissue_name1,".hdf5")
metadata_save_path <- paste0("/brahms/lis/pan-human/neuralnet/training_obj/unfiltered/",tissue_name1,"_metadata.csv")

if (path_type == "2") {
    path <- slpath
} 

obj <- readRDS(path)

# Filtering
## If filtering
## Filter for only cells with 0.75-1 score
save_path <- paste0("/brahms/lis/pan-human/neuralnet/training_obj/filtered/orignorm/",tissue_name1,".hdf5")
metadata_save_path <- paste0("/brahms/lis/pan-human/neuralnet/training_obj/filtered/orignorm/",tissue_name1,"_metadata.csv")

table(obj$ridge_score_bin, obj$updated_annotations_full)

Idents(obj) <- "ridge_score_bin"
obj_filtered <- subset(obj, ident = "[0.75-1)")

## Alternate option if too many cells (> 1m)
#OR
top_cells_all <- obj_filtered@meta.data %>%
  rownames_to_column(var = "cell_names") %>%
  group_by(updated_annotations_full) %>%
  arrange(desc(one_vs_all_score)) %>%
  slice_head(n = 25000) 

obj_filtered <- subset(obj_filtered, cells = top_cells_all$cell_names)

# Plot filtered obj
counts_obj <- obj[[]] %>%
  count(updated_annotations_full) %>%
  mutate(Source = "Before filtering")

counts_obj_filtered <- obj_filtered[[]] %>%
  count(updated_annotations_full) %>%
  mutate(Source = "Filtered")

combined_counts <- bind_rows(counts_obj,counts_obj_filtered)

total_before <- sum(counts_obj$n)
total_after <- sum(counts_obj_filtered$n)

p <- ggplot(combined_counts, aes(x = updated_annotations_full, y = n, fill = Source)) +
  geom_bar(stat = "identity", position = "identity") +
  theme_minimal() +
  labs(x = "Cell Type", y = "Number of Cells", fill = "Source") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  +
  annotate("text", x = Inf, y = Inf, label = paste("Total Before Filtering:", total_before), 
           hjust = 1.1, vjust = 2, size = 4, color = "red") +
  annotate("text", x = Inf, y = Inf, label = paste("Total After Filtering:", total_after), 
           hjust = 1.1, vjust = 4, size = 4, color = "blue")
p

# Write normalized matrix out 
write_matrix_anndata_hdf5(obj_filtered[['RNA']]$data, save_path, group='X')
metadata <- as.data.frame(obj_filtered[[]])
write.csv(metadata, metadata_save_path)

barplot_save_path <- paste0("/brahms/lis/pan-human/neuralnet/training_obj/filtered/orignorm/plots/",tissue_name1,"_top_quartile_filtering.png")
ggsave(barplot_save_path, plot=p)
