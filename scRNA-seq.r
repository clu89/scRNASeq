

## Install Library
  if (!requireNamespace('BiocManager', quietly = TRUE))
    install.packages('BiocManager')
BiocManager::install("EnhancedVolcano", dependencies = TRUE)
install.packages("pacman", dependencies = TRUE)

library(pacman, quietly = TRUE)
p_load(BiocManager, Seurat, patchwork, tidyverse, ggplot2, cowplot, harmony, SingleR, celldex, msigdbr, fgsea, EnhancedVolcano,update = FALSE)

## Load dataset
getwd()
setwd("/mnt/c/Users/caspe/OneDrive/Desktop/Casper/Emory University/Global Health/Fall 2/BIOS-555 High throughput data and Bioconductor/Final Project")

data_dir <- "GSE121638_RAW"

sample_ids <- c('GSM3440844_GU0700_T', 'GSM3440845_GU0715_T', 'GSM3440846_GU0744_T', 
               'GSM3440847_GU0700_P', 'GSM3440848_GU0715_P', 'GSM3440849_GU0744_P')

obj_list <- list()
for(sid in sample_ids){
    expression_matrix <- ReadMtx(
        mtx = sprintf("%s/%s_matrix.mtx.gz", data_dir, sid), 
        features = sprintf("%s/%s_genes.tsv.gz", data_dir, sid),
        cells = sprintf('%s/%s_barcodes.tsv.gz', data_dir, sid)
    )
    obj_list[[sid]] <- CreateSeuratObject(counts = expression_matrix)
}

print(obj_list)

## Merge dataset
merged_obj <- merge(x = obj_list[[1]], y = obj_list[-1], add.cell.ids = ls(obj_list))
View(merged_obj@meta.data)

## Split column names
merged_obj$sample <- rownames(merged_obj@meta.data)
merged_obj@meta.data <- separate(merged_obj@meta.data, col = "sample",
                                 into = c("sample", "patient", "type", "barcode"), sep = "_")

View(merged_obj@meta.data)
unique(merged_obj$sample)
unique(merged_obj$patient)
unique(merged_obj$type)

# calculate MT percentage
merged_obj$percent_mt <- PercentageFeatureSet(merged_obj, pattern = "^MT-")

head(merged_obj$percent_mt)

## Violin Plot
VlnPlot(merged_obj, 
        features = c("nFeature_RNA", "nCount_RNA", "percent_mt"), 
        ncol = 3,
        layer = 'counts',
        split.by = "sample")

## Subset dataset
merged_obj <- subset(merged_obj,
                     nCount_RNA < 5000 & percent_mt < 15)
merged_obj

## Normalization
## Highly Variable Gene Selection
## Data Scaling
## PCA analysis
## Find nearest neighbors
## Clustering
## Run UMAP
merged_obj <- NormalizeData(object = merged_obj)
merged_obj <- FindVariableFeatures(object = merged_obj)
merged_obj <- ScaleData(object = merged_obj)
merged_obj <- RunPCA(object = merged_obj)
merged_obj <- FindNeighbors(merged_obj, dim = 1:30)
merged_obj <- FindClusters(merged_obj, resolution = 0.1)
merged_obj <- RunUMAP(merged_obj, dims = 1:30)

## Dimension plot group by patient and tissue type
p1 <- DimPlot(merged_obj, reduction = "umap")
p2 <- DimPlot(merged_obj, reduction = "umap", group.by = "patient")
p1
p2

# Batch effect correction using Harmony and data integration using SeuratWrappers

## Correction for batch effect
obj.harmony <- RunHarmony(merged_obj, group.by.vars = "patient")
obj.harmony.emb <- Embeddings(obj.harmony, "harmony")
obj.harmony <- FindNeighbors(obj.harmony, reduction = "harmony", dim = 1:30)
obj.harmony <- FindClusters(obj.harmony, resolution = 0.1)
obj.harmony <- RunUMAP(obj.harmony, reduction = "harmony", dims = 1:30)

## Dimension plot
p4 <- DimPlot(obj.harmony, reduction = "umap", group.by = "patient")
p4

## Data integration:
obj_merged <- IntegrateLayers(object = obj.harmony, 
                              method = HarmonyIntegration,
                              orig.reduction = "pca",
                              new.reduction = "harmony")

p5 <- DimPlot(obj_merged, reduction = "umap", group.by = "patient")
p6 <- DimPlot(obj_merged, reduction = "umap")
p5
p6

# Cell type annotation and differential gene expression analysis

## Cell type annotation using reference dataset
ref <- celldex::HumanPrimaryCellAtlasData()
View(colData(ref))

obj_merged <- JoinLayers(obj_merged)
PBMC_count <- LayerData(obj_merged, layer = "counts")
pred <- SingleR(test = PBMC_count,
                ref = ref,
                labels = ref$label.main)
obj_merged$SingleR.labels <- pred$labels[match(rownames(obj_merged@meta.data), rownames(pred))]
p7 <- DimPlot(obj_merged, reduction = "umap", group.by = "SingleR.labels")
ggsave(p7, filename = "Cell_type_annotation.png", width = 8, height = 6)
p7

# Differential gene expression analysis between cancer and PBMC in each cell type
## Create labels for tisssues and cell type
obj_merged$Infer.sample <- paste(obj_merged$SingleR.labels, obj_merged$type, sep = "_")
head(obj_merged$Infer.sample)
Idents(obj_merged) <- obj_merged$Infer.sample
Idents(obj_merged)

DimPlot(obj_merged, reduction = "umap")

## Differentially gene expression between cancer and PBMC
T_cell.markers <- FindMarkers(obj_merged, ident.1 = "T_cells_T", ident.2 = "T_cells_P", test.use = "wilcox")
NK_cell.markers <- FindMarkers(obj_merged, ident.1 = "NK_cell_T", ident.2 = "NK_cell_P", test.use = "wilcox")
B_cell.markers <- FindMarkers(obj_merged, ident.1 = "B_cell_T", ident.2 = "B_cell_P", test.use = "wilcox")
Monocyte.markers <- FindMarkers(obj_merged, ident.1 = "Monocyte_T", ident.2 = "Monocyte_P", test.use = "wilcox")
head(T_cell.markers)
head(NK_cell.markers)
head(B_cell.markers)
head(Monocyte.markers)

## Create volcano plot for each cell type
DE_T <- EnhancedVolcano(T_cell.markers, lab = rownames(T_cell.markers), x = 'avg_log2FC', y = 'p_val_adj',
                        title = 'T cell: Tumor vs PBMC', pCutoff = 0.05, FCcutoff = 0.25, pointSize = 2.0, labSize = 3.0)
DE_NK <- EnhancedVolcano(NK_cell.markers, lab = rownames(NK_cell.markers), x = 'avg_log2FC', y = 'p_val_adj',
                        title = 'NK cell: Tumor vs PBMC', pCutoff = 0.05, FCcutoff = 0.25, pointSize = 2.0, labSize = 3.0)
DE_B <- EnhancedVolcano(B_cell.markers, lab = rownames(B_cell.markers), x = 'avg_log2FC', y = 'p_val_adj',
                        title = 'B cell: Tumor vs PBMC', pCutoff = 0.05, FCcutoff = 0.25, pointSize = 2.0, labSize = 3.0)
DE_Monocyte <- EnhancedVolcano(Monocyte.markers, lab = rownames(Monocyte.markers), x = 'avg_log2FC', y = 'p_val_adj',
                               title = 'Monocyte: Tumor vs PBMC', pCutoff = 0.05, FCcutoff = 0.25, pointSize = 2.0, labSize = 3.0)
ggsave(DE_T, filename = "DE_T.png", width = 8, height = 6)
ggsave(DE_NK, filename = "DE_NK.png", width = 8, height = 6)
ggsave(DE_B, filename = "DE_B.png", width = 8, height = 6)
ggsave(DE_Monocyte, filename = "DE_Monocyte.png", width = 8, height = 6)

p8 <- DE_T + DE_NK + DE_B + DE_Monocyte + plot_layout(ncol = 2)
ggsave(p8, filename = "DE_all.png", width = 16, height = 12)
p8

## Create table for cell markers
T_cell.markers <- T_cell.markers[order(T_cell.markers$avg_log2FC, decreasing = FALSE),]
NK_cell.markers <- NK_cell.markers[order(NK_cell.markers$avg_log2FC, decreasing = FALSE),]
B_cell.markers <- B_cell.markers[order(B_cell.markers$avg_log2FC, decreasing = FALSE),]
Monocyte.markers <- Monocyte.markers[order(Monocyte.markers$avg_log2FC, decreasing = FALSE),]

write.csv(T_cell.markers, "T_cell.markers.csv")
write.csv(NK_cell.markers, "NK_cell.markers.csv")
write.csv(B_cell.markers, "B_cell.markers.csv")
write.csv(Monocyte.markers, "Monocyte.markers.csv")

## Create heat map for top 10 DE genes in each cell type
top20_T <- head(rownames(T_cell.markers), 10)
top20_NK <- head(rownames(NK_cell.markers), 10)
top20_B <- head(rownames(B_cell.markers), 10)
top20_Monocyte <- head(rownames(Monocyte.markers), 10)
top20 <- c(top20_T, top20_NK, top20_B, top20_Monocyte)
heatmap_ident <- c("T_cells_T", "T_cells_P", "NK_cell_T", "NK_cell_P", "B_cell_T", "B_cell_P", "Monocyte_T", "Monocyte_P")
heatmap_cells <- CellsByIdentities(obj_merged, idents = heatmap_ident) |> unlist()
DoHeatmap(obj_merged, features = top20, cells = heatmap_cells, group.by = "Infer.sample")

# Pathway analysis using GSEA
set.seed(42)

msigdb <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
gs_list <- split(msigdb$gene_symbol, msigdb$gs_name)

GSEA <- function(data, title) {
    data_GSEA <- data %>% ## Use avg_log2FC to replace p value ranking to avoid infinite value
        arrange(desc(avg_log2FC)) %>%
        distinct(rownames(data), .keep_all = TRUE) %>%
        rownames_to_column(var = 'gene') %>%
        select(gene, avg_log2FC)
    data_GSEA <- deframe(data_GSEA)
    head(data_GSEA) 
    gsea <- fgseaMultilevel(pathway = gs_list,
                            stats = data_GSEA,
                            minSize = 15,
                            maxSize = 500,
	                        nPermSimple = 100000) %>%
            arrange(padj) %>%
            filter(!is.na(pval)) %>%
	        mutate(pathway = str_remove_all(pathway, "KEGG"),
                   pathway = str_replace_all(pathway, "_", " "),
                   pathway = str_to_title(pathway),
	               pathway = str_trim(pathway))

    print(dim(gsea))
    print(head(gsea))
    write.csv(gsea[, -8], paste0(title, ".csv"))

}

GSEA(T_cell.markers, "GSEA_KEGG_T")
GSEA(NK_cell.markers, "GSEA_KEGG_NK")
GSEA(B_cell.markers, "GSEA_KEGG_B")
GSEA(Monocyte.markers, "GSEA_KEGG_Monocyte")

gsea_T <- read.csv("GSEA_KEGG_T.csv")
gsea_NK <- read.csv("GSEA_KEGG_NK.csv")
gsea_B <- read.csv("GSEA_KEGG_B.csv")
gsea_Monocyte <- read.csv("GSEA_KEGG_Monocyte.csv")

join_list <- list("T cell" = gsea_T, "NK cell" = gsea_NK, "B cell" = gsea_B, "Monocyte" = gsea_Monocyte)
plot_list <- list()

for (i in seq_along(join_list)) {
    df <- join_list[[i]]
    name <- names(join_list)[i]
    df <- df %>% mutate(cell_type = name)
    plot <- ggplot(df %>% filter(padj < 0.05) %>% slice_max(n = 30, order_by = NES),
       aes(reorder(pathway, NES), NES)) +
       geom_col(aes(fill = NES > 0)) +
       coord_flip() +
       labs(x = "Pathway", y = "Normalized Enrichment Score",
            title = paste0("Top 30 Enriched KEGG Pathways in ", name)) +
       scale_fill_manual(name = "Direction", values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
            labels = c("Upregulated", "Downregulated")) +
       theme_bw() +
       theme(legend.position = "none")
    print(plot)
    plot_list[[name]] <- plot
    ggsave(paste0("GSEA_KEGG_", name, ".png"), plot = plot, width = 8, height = 6)
}
p9 <- plot_list[["T cell"]] + plot_list[["NK cell"]] + plot_list[["B cell"]] + plot_list[["Monocyte"]] + plot_layout(ncol = 2)
p9
ggsave("GSEA_KEGG_all.png", plot = p9, width = 16, height = 12)