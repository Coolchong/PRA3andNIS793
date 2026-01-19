#merged tumor
file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds"

tumortotal <- readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds")
tumortotal<-JoinLayers(tumortotal)
CD8 <- subset(
  tumortotal,
  subset = (CD8A > 0 & seurat_clusters %in% c(1,6,13,14,0,8) & CD4 == 0)
)
#CD8[["RNA"]]@layers$`scale.data.1` <- NULL
#CD8[["RNA"]]@layers$`scale.data` <- NULL

#Two patient have only 1 CD8
cell_counts <- table(CD8 $hash.ID)
print(cell_counts)

# Identify IDs with >= 5 cells
valid_ids <- names(cell_counts[cell_counts >= 5])
CD8 <- subset(CD8, subset = hash.ID %in% valid_ids)
CD8[["RNA"]] <- split(CD8[["RNA"]], f = CD8$hash.ID)
CD8 <- NormalizeData(CD8)
CD8 <- FindVariableFeatures(CD8, selection.method = "vst", nfeatures = 3000)
CD8 <- ScaleData(CD8)
CD8 <- RunPCA(CD8)
CD8 <- IntegrateLayers(
  object = CD8, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
CD8 <- FindNeighbors(CD8, reduction = "harmony", dims = 1:15)
CD8 <- FindClusters(CD8, resolution = 0.8, cluster.name = "harmonyT_clusters")
CD8 <- RunUMAP(CD8, reduction = "harmony", dims = 1:15, reduction.name = "umap.harmony")
saveRDS(CD8,"/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/CD8.rds")

CD8<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/CD8.rds")
cluster.ids <- c("CD8Tpex","CD8Tcm","CD8Tem","CD8Tem","CD8Tex","CD16+NK","CD8naivelike","CD8Tpex2","CD8Tem","CD8Tem_2","MAIT","CD8Tem","CD8Tpro","CD56+NK","CD8Tpex3") 
names(cluster.ids) <- levels(CD8)
CD8 <- RenameIdents(CD8, cluster.ids)
CD8$rename_celltype <- Idents(CD8)
CD8$Treatment <- factor(CD8$Treatment,
                        levels = c("Naive", "Folfirinox","TGFBi"))

dot_plot_data <- DotPlot(CD8, features = features)$data

desired_order <- c(
  "CD8naivelike","CD8Tcm","CD8Tem","CD8Tem_2","CD8Tpro",
  "CD8Tpex","CD8Tpex2","CD8Tpex3","CD8Tex",
  "MAIT","CD16+NK","CD56+NK"
)

dot_plot_data$id <- factor(dot_plot_data$id, levels = desired_order)

ggplot(dot_plot_data, aes(x = features.plot, y = id, fill = avg.exp.scaled, size = pct.exp)) +
    geom_point(shape = 21, color = "black") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    scale_size(range = c(1, 10)) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank(),
        axis.line = element_line(color = "black", size = 0.5)
    ) +
    labs(title = "Customized Dot Plot", x = "Features", y = "Cell Identities") +
    guides(
        fill = guide_colorbar(title = "Average Expression"),
        size = guide_legend(title = "Percent Expressed")
    )


tumor<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumoronly.rds")
    KRT19,KRT10
KRT17
KRT5

CLDN18
TFF1
GATA6
S100A2
MKI67
SPP1
C3
C6
CFTR
PTF1A
VlnPlot(
  tumor,
  features = c("KRT19","KRT10","KRT17","KRT5","CLDN18","ACTA2","TFF1","GATA6","S100A2","MKI67","SPP1","C3","C6","CFTR","PTF1A","TCN1","CRISP3"),
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()

Idents(tumor) <- tumor$seurat_clusters
cluster.ids <- c("Classical","Ductal_like","RPLh_Mixture","Pro_Tumor","Ptf1a_progenitor","CRISP3_aggressive","Basal")
names(cluster.ids) <- levels(tumor)
tumor <- RenameIdents(tumor, cluster.ids)
tumor$rename_celltype <- Idents(tumor)
tumor<-subset(tumor,rename_celltype %in% c( "Classical" , "RPLh_Mixture" , "Pro_Tumor"  ,  "CRISP3_aggressive" ,"Basal"))
cell_counts <- table(tumor$hash.ID)
print(cell_counts)
# Identify IDs with >= 5 cells
valid_ids <- names(cell_counts[cell_counts >= 5])
# Subset your Seurat object to keep only those IDs
tumor <- subset(tumor, subset = hash.ID %in% valid_ids)
tumor <- NormalizeData(tumor)
tumor <- FindVariableFeatures(tumor, selection.method = "vst", nfeatures = 500)
tumor <- ScaleData(tumor)
tumor <- RunPCA(tumor)
tumor <- IntegrateLayers(
  object = tumor, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
tumor <- FindNeighbors(tumor, reduction = "harmony", dims = 1:5)
tumor <- FindClusters(tumor, resolution = 0.1, cluster.name = "harmonyT_clusters")
tumor <- RunUMAP(tumor, reduction = "harmony", dims = 1:5, reduction.name = "umap.harmony")
tumor$Treatment <- factor(tumor$Treatment,
                        levels = c("Naive", "Folfirinox","TGFBi"))
saveRDS(tumor,"/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor_subclustered.rds")



tumortotal <- readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds")
tumortotal$Treatment <- dplyr::recode(
  tumortotal$Treatment,
  "Folfirinox" = "FFX",
  "TGFBi"      = "FFX + NIS793",
  "Naive"      = "Naive"
)
cluster.ids <- c("CD4","CD8","Macs/DC","Tumor2","Bcell","Plasma","NK/NKT","Fibroblast2","Treg","Macs/DC","Tumor1","EndothelialCell","Fibroblast","ProliferatingCell","CD8","MastCell","Tumor1","ProliferatingCell2","Tumor2","EndothelialCell") 
names(cluster.ids) <- levels(tumortotal)
tumortotal <- RenameIdents(tumortotal, cluster.ids)
tumortotal$rename_celltype <- Idents(tumortotal)
tumortotal$rename_celltype <- as.character(tumortotal$rename_celltype)


cells_to_update <- colnames(tumor)
updated_annotations <- as.character(tumor$rename_celltype)
names(updated_annotations) <- cells_to_update
tumortotal$rename_celltype[cells_to_update] <- updated_annotations
tumortotal$rename_celltype <- as.factor(tumortotal$rename_celltype)
tumortotal<-JoinLayers(tumortotal)
infer<-subset(tumortotal,rename_celltype %in% c( "Classical" , "Ductal_like", "RPLh_Mixture" , "Pro_Tumor"  , "Ptf1a_progenitor" , "CRISP3_aggressive" ,"Basal" ,"EndothelialCell","Fibroblast","Fibroblast2")) 
Idents(infer) <- "rename_celltype"
#Infercna
normal_cell_types <- c("EndothelialCell", "Fibroblast", "Fibroblast2")
ref_cell_ids <- colnames(tumortotal)[tumortotal$rename_celltype %in% normal_cell_types]
refCells <- list(Normal = ref_cell_ids)
message(paste("Number of cells identified as normal reference:", length(unlist(refCells))))
useGenome('hg19')
retrieveGenome()
m <- GetAssayData(infer, assay = "RNA", slot = "data")
m_dense <- as.matrix(m)
cna <- infercna(m = m_dense,
                refCells = refCells,
                n = 5000,
                noise = 0.1,
                isLog = TRUE,
                verbose = TRUE)


# 1. Extract Cell Type Metadata from the 'infer' Seurat object
cell_type_df <- data.frame(
    # Get the cell type annotation
    CellType = infer$rename_celltype,
    # Ensure the rownames are the cell barcodes (matching cna columns)
    row.names = colnames(infer) 
)

cell_order <- order(cell_type_df$CellType)
annotation_col_ordered <- cell_type_df[cell_order, , drop = FALSE]

cna_ordered <- cna[, rownames(cell_type_df)][, cell_order]
cna_final <- infercna::orderGenes(cna_ordered)
annotation_col_final <- annotation_col_ordered # Annotation already matches cell order
library(pheatmap)
library(RColorBrewer) # Recommended for better color schemes
message(paste("Original gene count:", nrow(cna_final)))
hotspot_genes <- infercna::cnaHotspotGenes(cna = cna_final, gene.quantile = 0.5)
cna_filtered <- cna_final[hotspot_genes, ] 
message(paste("Filtered gene count:", nrow(cna_filtered)))

anno_colors <- RColorBrewer::brewer.pal(n = length(unique(annotation_col_final$CellType)), name = "Set3")
names(anno_colors) <- unique(annotation_col_final$CellType)
annotation_colors <- list(CellType = anno_colors)

# 2. Define the Color Scale for CNAs (Blue-White-Red gradient)
# Determine the max magnitude for a symmetric scale, limiting it to 2.0 for visualization
max_cna_mag <- 1 

# Create the color gradient (Blue=Loss, White=Neutral, Red=Gain)
cna_colors <- colorRampPalette(c("blue", "white", "red"))(100)

# Define breaks centered at zero (the log2 neutral ratio)
cna_breaks <- seq(-max_cna_mag, max_cna_mag, length.out = 100)
pheatmap(
    mat = cna_filtered, # Uses the significantly smaller matrix!
    color = cna_colors,
    breaks = cna_breaks, 
    # Disable clustering since rows are ordered by Chr/Pos and columns by CellType
    cluster_rows = FALSE, 
    cluster_cols = FALSE, 
    show_rownames = FALSE, # Genes
    show_colnames = FALSE, # Cells
    annotation_col = annotation_col_final,
    annotation_colors = annotation_colors,
    main = "Filtered Inferred $\\log_{2}$ Ratio (CNA) Profiles by Cell Type"
)