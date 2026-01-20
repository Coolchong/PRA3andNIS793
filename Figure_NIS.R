library(ggplot2)
library(dplyr)
library("stringr")
library(Seurat)
library(SingleCellExperiment)
library(pheatmap)
library(DESeq2)
library(harmony)
#library(glmGamPoi)
library(ggrepel)
library(tibble)
library(tidyr)
library(GSEABase)
library(clusterProfiler)
library(patchwork)
library(rstatix)

outdir <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/FinalFigures"
#Figure 1
tumortotal<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds")
tumortotal$Treatment <- dplyr::recode(
  tumortotal$Treatment,
  "Folfirinox" = "FFX",
  "TGFBi"      = "FFX + NIS793",
  "Naive"      = "Naive"
)
cluster.ids <- c("CD4","CD8","Macs/DC","Tumor/PanIN","Bcell","Plasma","NK/NKT","Fibroblast","Treg","Macs/DC","Tumor/PanIN","EndothelialCell","Fibroblast","ProliferatingCell","CD8","MastCell","Tumor/PanIN","ProliferatingCell2","Tumor/PanIN","EndothelialCell") 
names(cluster.ids) <- levels(tumortotal)
tumortotal <- RenameIdents(tumortotal, cluster.ids)
tumortotal$rename_celltype <- Idents(tumortotal)
cluster_levels <- c(
       "CD4",
        "CD8",
        "Macs/DC",
        "Bcell",
        "Plasma",
        "NK/NKT",
        "Treg",
        "Tumor/PanIN",
        "EndothelialCell",
        "Fibroblast",
        "MastCell",
        "ProliferatingCell",
        "ProliferatingCell2"
)
names(default_cluster_color_panel) <- cluster_levels

tumortotal$Treatment <- factor(
  tumortotal$Treatment,
  levels = c("Naive", "FFX", "FFX + NIS793")
)


p<- DimPlot_with_labels(tumortotal, reduction = "umap.harmony", label = FALSE) +
    ggtitle("Compostition of Immune cells")

ggsave(
  filename = file.path(outdir, "Composition_of_Immune_cells_umap.pdf"),
  plot = p,
  width = 8,
  height = 6
)

ggsave(
  filename = file.path(outdir, "Split_Composition_of_Immune_cells_umap.pdf"),
  plot = p,
  width = 12,
  height = 6
)



#TGFB signaling
Tcells <- subset(
  tumortotal,
  subset = ((CD4 > 0 | CD8A > 0) & rename_celltype %in% c("CD4","CD8","Treg","ProliferatingCell") & LYZ == 0)
)

Fibroblast <- subset(
  tumortotal,
  subset = (rename_celltype %in% c("Fibroblast" ))
)
a<-colnames(Fibroblast)

Myeloid <- subset(
  tumortotal,
  subset = (rename_celltype %in% c("Macs/DC"))
)
a<-colnames(Myeloid)

Tumor <- subset(
  tumortotal,
  subset = (rename_celltype %in% c("Tumor/PanIN"))
)

signatures_to_plot_list <- c(
  "Elyada_iCAF",
  "Elyada_myCAF"
)
signatures_to_plot_list <- c(
  "KEGG_TGFB",
  "HALLMARK_TGFB",
  "BIOCARTA_TGFB",
  "Liu_TGFB"
)
Fibroblast <- subset(
  tumortotal,
  subset = (rename_celltype %in% c("Fibroblast" ))
)
a<-colnames(Fibroblast)
common_args <- list(
    seurat = tumortotal,
    cells = a,
    sig_csv = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
    # Add other common parameters here, e.g., group.colors = my_colors
)

# Use lapply to iterate through the signatures and generate plots
# The result will be a list of ggplot objects (one for each signature)
plot_list <- lapply(signatures_to_plot_list, function(sig) {
    
    # Temporarily set the current signature
    current_args <- c(common_args, signatures_to_plot = sig)
    
    # Call the function using do.call
    plot_object <- do.call(draw_score_comparison_by_group_violins_T3, current_args)
    
    # Optional: Add a title to the plot to reflect the signature name
    plot_object <- plot_object + ggplot2::ggtitle(paste0("Signature: ", sig))
    
    return(plot_object)
})

# Rename the plots in the list for easy access
names(plot_list) <- signatures_to_plot_list

print(wrap_plots(plot_list, ncol = 2))

signatures_to_plot_list <- c(
    "KEGG_TGFB",
    "HALLMARK_TGFB",
    "BIOCARTA_TGFB",
    "Liu_TGFB"
)

"Macs/DC"
celltype_name <- "Fibroblast"

subcell <- subset(
    tumortotal,
    subset = rename_celltype %in% celltype_name
)

cells_use <- colnames(subcell)

outdir <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/FinalFigures"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

common_args <- list(
    seurat = tumortotal,
    cells = cells_use,
    sig_csv = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
)

result_list <- lapply(signatures_to_plot_list, function(sig) {
    
    message("Processing signature: ", sig)
    
    current_args <- c(common_args, list(signatures_to_plot = sig))
    
    res <- do.call(draw_score_comparison_by_group_violins_T3, current_args)
    
    # Add informative title
    p <- res$plot +
        ggtitle(paste0(sig, " | ", celltype_name))
    
    # ---- Save plot ----
    pdf_file <- file.path(
        outdir,
        paste0("T3_", sig, "_", celltype_name, "_violin.pdf")
    )
    
    ggsave(
        filename = pdf_file,
        plot = p,
        width = 8,
        height = 6
    )
    
    # ---- Save CSV (cell-level data used for plotting) ----
    csv_file <- file.path(
        outdir,
        paste0("T3_", sig, "_", celltype_name, "_cell_scores.csv")
    )
    
    write.csv(
        res$patient_means,
        csv_file,
        row.names = FALSE
    )
    
    return(p)
})

names(result_list) <- signatures_to_plot_list

wrap_plots(result_list, ncol = 2)


#Figure 1B
tumortotal$rename_celltype <- factor(
    tumortotal$rename_celltype,
    levels = c(
        "CD4",
        "CD8",
        "Macs/DC",
        "Bcell",
        "Plasma",
        "NK/NKT",
        "Treg",
        "Tumor/PanIN",
        "EndothelialCell",
        "Fibroblast",
        "MastCell",
        "ProliferatingCell",
        "ProliferatingCell2"
    )
)
Idents(tumortotal) <- tumortotal$rename_celltype 

VlnPlot(
  tumortotal,
  features = c("CD4","CD8A","ITGAE","LYZ","C1QA","MS4A1","JCHAIN","FCGR3A","FOXP3","KRT19","KRT10","CFTR","KRT17","CLDN18","ACTA2","TFF1","S100A2","PECAM1","FAP","LMNA","PDPN","CPA3","KIT","MKI67"),
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",cols = default_cluster_color_panel,
  assay = "RNA"
) + NoLegend()

#Figure 1C
custom_colors <- c(
    "Naive"      = "lightgrey",
    "FFX"        = "brown4",
    "FFX + NIS793" = "purple3"
)

# 2. Call the function with your custom colors
results <- plot_cluster_percentages_2(
    seurat_obj = tumortotal,
    time_order = c("Naive", "FFX", "FFX + NIS793"), # Optional but recommended
    time_colors = custom_colors  # New parameter used here
)

results$plot + ggtitle("Major Cell Composition by Treatment")
results<- plot_cluster_percentages_2(
    seurat_obj = tumortotal,time_order = c("Naive", "FFX", "FFX + NIS793"),
    selected_cluster = "Tumor/PanIN" ,time_colors = custom_colors 
)
#Figure 2A
tumor<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor_subclustered.rds")
tumor$Treatment <- dplyr::recode(
  tumor$Treatment,
  "Folfirinox" = "FFX",
  "TGFBi"      = "FFX + NIS793",
  "Naive"      = "Naive"
)
cluster.ids <- c("Classical","Pro_Tumor","Co-expressor","Basal","Co-expressor") 
names(cluster.ids) <- levels(tumor)
tumor <- RenameIdents(tumor, cluster.ids)
tumor$rename_celltype <- Idents(tumor)
tumor <- JoinLayers(tumor)
tumor[["RNA"]] <- split(tumor[["RNA"]], f = tumor$hash.ID)
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
tumor<- CellCycleScoring(tumor, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
tumor <- ScaleData(tumor, vars.to.regress = c("percent.mt","S.Score", "G2M.Score"), features = VariableFeatures(tumor))
tumor <- RunPCA(tumor)
tumor <- IntegrateLayers(
  object = tumor, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
tumor <- FindNeighbors(tumor, reduction = "harmony", dims = 1:5)
tumor <- FindClusters(tumor, resolution = 0.5, cluster.name = "harmonyT_clusters")
tumor <- RunUMAP(tumor, reduction = "harmony", dims = 1:5, reduction.name = "umapT.harmony")
tumor <- JoinLayers(tumor)
#1,6,basal 0234 classical 5 co-expressor
cluster.ids <- c("Classical","Basal","Classical","Classical","Classical","Co-expressor","Basal") 
names(cluster.ids) <- levels(tumor)
tumor <- RenameIdents(tumor, cluster.ids)
tumor$rename_celltype <- Idents(tumor)
subtype_colors <- c(
  "Basal" = "#FFA500",      # Bright Orange
  "Co-expressor" = "#006400", # Dark Green
  "Classical" = "#0000FF"  # Bright Blue
)

p <- DimPlot_with_labels(tumor, reduction = "umapT.harmony", label = FALSE,colors = subtype_colors) +
    ggtitle("Tumor and cell subtypes")
ggsave(
    filename = file.path(outdir, "Tumor_composition.pdf"),
    plot = p,
    width = 12,
    height = 6
)
# Start from the tumor object
seurat <- tumor

# Raghavan scIC
gene_set <- getGenelist(Celltype = "Raghavan_scIC")
gene_set <- intersect(gene_set, rownames(seurat))
if (length(gene_set) > 0) {
  seurat <- AddModuleScore(
    seurat,
    features = list(gene_set),
    name = "Raghavan_scIC",
    assay = "RNA"
  )
}

# Raghavan scClassical
gene_set <- getGenelist(Celltype = "Raghavan_scClassical")
gene_set <- intersect(gene_set, rownames(seurat))
if (length(gene_set) > 0) {
  seurat <- AddModuleScore(
    seurat,
    features = list(gene_set),
    name = "Raghavan_scClassical",
    assay = "RNA"
  )
}

# Raghavan scBasal
gene_set <- getGenelist(Celltype = "Raghavan_scBasal")
gene_set <- intersect(gene_set, rownames(seurat))
if (length(gene_set) > 0) {
  seurat <- AddModuleScore(
    seurat,
    features = list(gene_set),
    name = "Raghavan_scBasal",
    assay = "RNA"
  )
}
VlnPlot(
    seurat,
    features = c("Raghavan_scBasal1","Raghavan_scClassical1","Raghavan_scIC1","KRT19","KRT17","CLDN18","TFF1","GATA6","S100A2"),
    flip = TRUE,
    stack = TRUE,
    fill.by = "ident",
    assay = "RNA",cols = subtype_colors
) + NoLegend()



results <- plot_cluster_percentages_2(
    seurat_obj = tumor,
    time_order = c("Naive", "FFX", "FFX + NIS793"), # Optional but recommended
    time_colors = custom_colors  # New parameter used here
)
results$plot + ggtitle("Tumor and cell subtypes")


fraction_data<-results$summary_df
colnames(fraction_data)<-c("rename_celltype","Treatment","n","Fraction","SE")
fraction_data$rename_celltype <- factor(fraction_data$rename_celltype,
                                            levels = c("Basal", "Co-expressor", "Classical", "Pro_Tumor"))
subtype_colors <- c(
  "Basal" = "#FFA500",      # Estimated Orange
  "Co-expressor" = "#008000", # Estimated Dark Green
  "Classical" = "#0000FF",  # Estimated Bright Blue
  "Pro_Tumor" = "#800080"    # Purple
)

# Define the order for the x-axis groups (treatment groups)
# Replace these with the actual levels in your treatment_group column
x_axis_order <- c("Naive", "FFX", "FFX + NIS793")

# Generate the stacked bar plot
p <- ggplot(fraction_data, aes(x = factor(Treatment, levels = x_axis_order), 
                               y = Fraction, 
                               fill = rename_celltype)) +
  
  # 1. Add the stacked bars
  geom_bar(stat = "identity", width = 0.7) +
  
  # 2. Add the percentage labels inside the bars
  geom_text(aes(label = paste0(round(Fraction), "%")), 
            position = position_stack(vjust = 0.5), # Center the labels vertically
            color = "white", 
            fontface = "bold",
            size = 5) +
  
  # 3. Apply the custom colors
  scale_fill_manual(values = subtype_colors, name = "Cell subtype:") +
  
  # 4. Set the y-axis limits and labels
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0))) +
  
  # 5. Set the x-axis labels and title
  labs(x = NULL, y = "Co-expressor class fraction\n% of total co-expressor cells") +
  
  # 6. Apply a minimal theme and adjust text size
  theme_classic() +
  theme(
    axis.line.x = element_blank(), 
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold"),
    plot.margin = unit(c(1, 1, 1, 1), "cm") # Add margin for titles/p-values
  )

print(p)


#Figure 2B
draw_score_corrected(
    seurat = seurat_obj,
    sig_csv = sig_path,
    signatures_to_plot = "Raghavan_scClassical",
    group.by = "Treatment",custom_colors = custom_colors
)

draw_score_corrected(
    seurat = seurat_obj,
    sig_csv = sig_path,
    signatures_to_plot = "Raghavan_scIC",
    group.by = "Treatment",custom_colors = custom_colors
)

draw_score_corrected(
    seurat = seurat_obj,
    sig_csv = sig_path,
    signatures_to_plot = "Raghavan_scBasal",
    group.by = "Treatment"
)

#Figure 3
plot_patient_gene_percentage(
    seurat_object = Fibroblast,
    gene = "ACTA2",
    threshold = 0.1
)
plot_patient_gene_percentage(
    seurat_object = Fibroblast,
    gene = "FAP",
    threshold = 0.1
)
message("Added score columns:")
print(score_cols)
#Figure 4
seurat_obj<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/fibroblast_processed.rds")

Idents(seurat_obj) <- seurat_obj$seurat_clusters
cluster.ids <- c("myCAF","iCAF","myCAF","apCAF") 
names(cluster.ids) <- levels(seurat_obj)
seurat_obj <- RenameIdents(seurat_obj, cluster.ids)
seurat_obj$rename_celltype <- Idents(seurat_obj)

cluster_levels <- c(
      "myCAF",
      "iCAF",
      "apCAF"
)
names(default_cluster_color_panel) <- cluster_levels
seurat_obj$Treatment <- factor(
  seurat_obj$Treatment,
  levels = c("Naive", "FFX", "FFX + NIS793")
)
p <- DimPlot_with_labels(seurat_obj, reduction = "umap.harmony", label = FALSE) +
    ggtitle("Tumor and cell subtypes")

ggsave(
  filename = file.path(outdir, "CAF_composition.pdf"),
  plot = p,
  width = 12,
  height = 6
)

a<-plot_cluster_percentages_2(
    seurat_obj = seurat_obj,
    time_order = c("Naive", "FFX","FFX + NIS793"), # Optional but recommended
    time_colors = custom_colors  # New parameter used here
)
csv_file <- file.path(
        outdir,
        paste0("Cafcomposition.csv")
    )
    
write.csv(
        a$patient_means,
        csv_file,
        row.names = FALSE
    )






# --- 5) Plot all module scores on the same stacked violin plot ---
VlnPlot(
    seurat_obj,
    features = c(score_cols[5:6],"ACTA2","FAP","LMNA","CD74","IL6","CXCL12"),
    flip = TRUE,
    stack = TRUE,
    fill.by = "ident",
    assay = "RNA",cols = default_cluster_color_panel
) + NoLegend()

myCAF<-subset(seurat_obj,rename_celltype %in% c("myCAF"))

#Figure 5
Macs<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/Macs_processed.rds")
cluster_levels <- c(
    "Neutrophil",
    "cDC1",
    "cDC2",
    "Macs",
    "MigratoryDC",
    "pDC"
)
names(default_cluster_color_panel) <- cluster_levels

Macs$Treatment <- factor(
  Macs$Treatment,
  levels = c("Naive", "FFX", "FFX + NIS793")
)
VlnPlot(
    Macs,
    features = c("S100A8","S100A9","CD1C","LYZ","HLA-DQA1","XCR1","CCR7","CLEC9A","SPIB"),
    flip = TRUE,
    stack = TRUE,
    fill.by = "ident",cols = default_cluster_color_panel,
    assay = "RNA"
) + NoLegend()


p<- DimPlot_with_labels(Macs, reduction = "umap.harmony", label = FALSE) +
    ggtitle("Compostition of Immune cells")

ggsave(
  filename = file.path(outdir, "Split_Composition_of_Myeloid_umap.pdf"),
  plot = p,
  width = 12,
  height = 6
)



plot_cluster_percentages_2(
    seurat_obj = Macs,
    time_order = c("Naive", "FFX","FFX + NIS793"), # Optional but recommended
    time_colors = custom_colors  # New parameter used here
)$plot + ggtitle("Myeloid Composition by Treatment")

#Figure out of CD45
celltypes_use <- c(
  "Bcell",
  "ProliferatingCell",
  "Macs/DC",
  "CD4",
  "CD8",
  "Treg",
  "NK/NKT",
  "Plasma",
  "MastCell"
)

a <- subset(
  tumortotal,
  subset = ((PTPRC > 0) & rename_celltype %in% celltypes_use)
)

MacscDC2<-subset(Macs,rename_celltype %in% c("cDC2","Macs"))
MacscDC2<-JoinLayers(MacscDC2)

res1<-run_pseudobulk_deseq2(MacscDC2,
                           assay_name = "RNA",
                           slot_name = "counts",
                           design_formula = ~ treatment,
                           comparison_pair = c("treatment", "FFX", "Naive"),
                           all_levels = c("Naive", "FFX", "FFX + NIS793"))

res1<- res1 %>%
  filter(baseMean > 40)
hla_genes <- c(
    # Class I – classical
    "HLA-A", "HLA-B", "HLA-C",
    
    # Class I – non-classical
    "HLA-E", "HLA-F", "HLA-G",
    
    # Class I – pseudogenes / minor
    "HLA-H", "HLA-J", "HLA-K", "HLA-L",
    "HLA-P", "HLA-V",
    
    # Class II – HLA-DP
    "HLA-DPA1", "HLA-DPA2",
    "HLA-DPB1", "HLA-DPB2",
    
    # Class II – HLA-DQ
    "HLA-DQA1", "HLA-DQA2",
    "HLA-DQB1", "HLA-DQB2",
    
    # Class II – HLA-DR
    "HLA-DRA",
    "HLA-DRB1", "HLA-DRB2", "HLA-DRB3",
    "HLA-DRB4", "HLA-DRB5", "HLA-DRB6",
    "HLA-DRB7", "HLA-DRB8", "HLA-DRB9",
    
    # Class II – HLA-DM
    "HLA-DMA", "HLA-DMB",
    
    # Class II – HLA-DO
    "HLA-DOA", "HLA-DOB",
    "CD80","CD86"
)

filtered_df <- res1[2*res1$log2FoldChange > 2 & res1$padj < 0.05, ]
upgene<-rownames(filtered_df)
filtered_df <- res1[2*res1$log2FoldChange < -2 & res1$padj < 0.05, ]
downgene<-rownames(filtered_df)


p<- create_plot_volcano_sc(res1,g=hla_genes, l =NULL,max_overlaps = Inf) + ggtitle("FFX vs upfrontresect")
ggsave(
  filename = file.path(outdir, "FFXvsupfrontresect.pdf"),
  plot = p,
  width = 8,
  height = 6
)
#Figure 5
seurat_obj<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/fibroblast_processed.rds")

Idents(seurat_obj) <- seurat_obj$seurat_clusters
cluster.ids <- c("myCAF","iCAF","myCAF_2","apCAF") 
names(cluster.ids) <- levels(seurat_obj)
seurat_obj <- RenameIdents(seurat_obj, cluster.ids)
seurat_obj$rename_celltype <- Idents(seurat_obj)

DimPlot_with_labels(seurat_obj, reduction = "umap.harmony", label = TRUE) +
    ggtitle("Tumor and cell subtypes")

cluster_levels <- c(
      "myCAF",
      "iCAF",
      "apCAF",
      "myCAF_2"
)
names(default_cluster_color_panel) <- cluster_levels
scRNA.markers <- FindAllMarkers(seurat_obj, only.pos = TRUE,min.pct = 0.2,logfc.threshold = 0.5)
scRNA.markers %>% group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup() -> top10

cluster_levels <- c("myCAF", "iCAF", "apCAF", "myCAF_2")
seurat_obj <- SetIdent(seurat_obj, value = factor(Idents(seurat_obj), levels = cluster_levels))


#M1, M2 evaluation
genes<- c("CD68","CD163","CD86","MRC1","IRF5","APOD","CCL2","CPB1","CXCL12","CXCL14","FOS","GADD45B","GAS6","GPNMB","IL1R1","MGP","PRSS2","REG1A","SELENOP","THBS1","TIMP1")
