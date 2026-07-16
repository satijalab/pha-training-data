# The aim of this script is to choose the best one_vs_all model for each cell type based on the quality of the annotations provided by pairwise comparisions
# If the markers for a cell type are not representative of its identity, we will not use a model built using cells from that source (i.e. CZI, HUBMAP, etc.), but use DISCO instead
# Markers will be assessed altogether and then by source 
# Markers will be checked for "junky" genes, e.g. ribosomal, housekeeping

check_markers_by_celltype <- function(merged_query, assay, dataset, cell_type) {
    Idents(merged_query) <- "source"
    temp_obj <- subset(merged_query, ident = dataset)
    Idents(temp_obj) <- "updated_annotations_full"
    if (sum(temp_obj$updated_annotations_full == cell_type) > 100){
        mk <- FindMarkers(temp_obj, assay = assay, ident.1 = cell_type, only.pos = T, max.cells.per.ident = 5000)
        top_20_mk <- head(rownames(mk), 20)
        junky_mk <- top_20_mk[grepl("^RPS|^RPL|^RP11|^HIST|^HSP|^LINC|^GAPDH|^MT|^ATP|ENSG", top_20_mk)]
        if (length(junky_mk) < 10){
            model_name <- paste0("model_", cell_type, "_dataset_", dataset)
            print("Using standard model")
        } else {
            model_name <- paste0("model_", cell_type, "_dataset_disco")
            print("Using DISCO model")
        }
    } else {
        model_name <- paste0("model_", cell_type, "_dataset_", dataset)
    }
    return(model_name)
}