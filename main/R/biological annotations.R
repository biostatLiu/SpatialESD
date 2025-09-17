
############ Biological annotations of spots
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(SummarizedExperiment)
load(paste0(data_dir="??\\","data-SCTransform.RData"))
brain=read.csv('??\data.csv')
brain <- RunPCA(brain, assay = "SCT", verbose = FALSE)
brain <- FindNeighbors(brain, reduction = "pca", dims = 1:30)
brain <- FindClusters(brain, verbose = FALSE)
brain <- RunUMAP(brain, reduction = "pca", dims = 1:30)
cortex <- brain  
load("??/ref_Human_all.Rdata") ### celldex reference data packages
counts_matrix <- assay(ref_Human_all, "logcounts")
col_data <- colData(ref_Human_all)
label_main <- col_data$label.main
label_fine <- col_data$label.fine
allen_reference <- CreateSeuratObject(counts = counts_matrix)
allen_reference$label.main <- label_main
allen_reference$label.fine <- label_fine
str(allen_reference)
allen_reference <- SCTransform(allen_reference, ncells = 3000, verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:30)
colnames(allen_reference@meta.data)
head(allen_reference@meta.data)
DimPlot(allen_reference, group.by = "label.main", label = F)
anchors <- FindTransferAnchors(reference = allen_reference, query = cortex, normalization.method = "SCT")
colnames(allen_reference@meta.data)[colnames(allen_reference@meta.data) == "label.main"] <- "subclass"
predictions.assay <- TransferData(anchorset = anchors, refdata = allen_reference$subclass, prediction.assay = TRUE,weight.reduction = cortex[["pca"]], dims = 1:30)
cortex[["predictions"]] <- predictions.assay
DefaultAssay(cortex) <- "predictions"
all_features <- rownames(cortex)
predictions_values <- cortex[["predictions"]]@data
cortex@meta.data$predictions <- predictions_values
head(cortex@meta.data)
DimPlot(cortex, group.by = "predictions", label = F)
cortex
