library(ggplot2)
library(dplyr)
install.packages("stringr", repos='http://cran.us.r-project.org')
library("stringr")
library(Seurat)
library(SingleCellExperiment)
library("Matrix")
library(pheatmap)
library(DESeq2)
library(harmony)
library(ggrepel)
library(tibble)
library(rstatix)
library(patchwork)
library(infercna)
#Part1 Healthy PBMC
# Define base paths
base_gene_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/healthy"
base_hto_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/healthy/HTO"

# List of sample IDs
samples <- c("hw1", "hw2", "hw3", "hw4")

# Initialize list to hold Seurat objects
seurat_list <- list()

for (sample in samples) {
  
  # ----- Load gene expression -----
  gene_dir <- file.path(base_gene_path, sample, "sample_filtered_feature_bc_matrix")
  gene_counts <- Read10X(data.dir = gene_dir)
  
  # ----- Load HTO counts manually -----
  hto_dir <- file.path(base_hto_path, paste0(sample, "_hto_count_output"), "read_count")
  hto_mtx <- readMM(file.path(hto_dir, "matrix.mtx.gz"))
  barcodes <- readLines(gzfile(file.path(hto_dir, "barcodes.tsv.gz")))
  features <- read.table(gzfile(file.path(hto_dir, "features.tsv.gz")), header = FALSE)
  
  rownames(hto_mtx) <- make.unique(as.character(features$V1))
  colnames(hto_mtx) <- paste0(barcodes, "-1")  # Add suffix to match gene barcodes
  
  # ----- Create Seurat object -----
  seurat_obj <- CreateSeuratObject(counts = gene_counts, project = sample)
  seurat_obj[["HTO"]] <- CreateAssayObject(counts = hto_mtx)
  
  # ----- Process HTO -----
  seurat_obj <- NormalizeData(seurat_obj, assay = "HTO", normalization.method = "CLR")
  seurat_obj <- HTODemux(seurat_obj, assay = "HTO", positive.quantile = 0.99)
  
  # ----- Keep only singlets -----
  Idents(seurat_obj) <- "HTO_classification.global"
  seurat_singlets <- subset(seurat_obj, idents = "Singlet")
  
  # ----- Add to list -----
  seurat_list[[sample]] <- seurat_singlets
  
  cat("Finished processing", sample, "\n")
}

# ----- Merge all samples -----
combined_seurat <- merge(seurat_list[[1]], y = seurat_list[2:4], add.cell.ids = samples, project = "Combined_Healthy")

saveRDS(combined_seurat, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/healthy/dehashed/raw.rds")

cat("✅ Combined Seurat object created and saved!\n")
a<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/healthy/dehashed/raw.rds")
a$Patient<-sub("-.*", "", a$HTO_classification)
a$dataset<-"h_PBMC"

#
# Replace the path with your actual HDF5 file path
h5_file <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/F/raw_feature_bc_matrix.h5"
data <- Read10X_h5(filename = h5_file)

# 3️⃣ Create Seurat object for RNA
# 'Gene Expression' assay contains standard RNA counts
seurat_obj <- CreateSeuratObject(counts = data[["Gene Expression"]])
seurat_obj[["HTO"]] <- CreateAssayObject(counts = data[["Antibody Capture"]])
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  
  # Normalize and scale HTO
  seurat_obj <- NormalizeData(seurat_obj, assay = "HTO", normalization.method = "CLR")
  seurat_obj <- ScaleData(seurat_obj, assay = "HTO")
  
  # Remove cells with zero HTO counts
  zero_cells <- colnames(seurat_obj)[Matrix::colSums(GetAssayData(seurat_obj, assay = "HTO")) == 0]
  if (length(zero_cells) > 0) {
    seurat_obj <- subset(seurat_obj, cells = setdiff(colnames(seurat_obj), zero_cells))
  }
   seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 1000 & percent.mt < 10)

  # Demultiplex HTO
  seurat_obj <- HTODemux(seurat_obj, assay = "HTO", positive.quantile = 0.9)
    # Filter out low-quality cells
  seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 1000 & percent.mt < 10)
  Idents(seurat_obj) <- "HTO_classification.global"
  
  # Keep singlets only
  singlets <- subset(seurat_obj, idents = "Singlet")
  a<-singlets




b <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/E_blood/sample_filtered_feature_bc_matrix/"
)

c <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/PRA3-EXT/count/sample_filtered_feature_bc_matrix/",
  add_prefix = TRUE,
  hash_map = c(
    "ID3856" = "ID3856_T2",
    "ID5631" = "ID5631",
    "ID90136" = "ID90136"
  )
)

d <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/MSP15/MSP15_runs/outs/per_sample_outs/MSP15_runs/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE,
  hash_map = c(
    "Patient1" = "ID3952_T3",
    "Patient2" = "ID3491",
    "Patient3" = "ID4080"
  )
)

e <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/MSP6/MSP6_runs/outs/per_sample_outs/MSP6_runs/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE,
  hash_map = c(
    "Patient1" = "ID4050",
    "Patient2" = "ID90136",
    "Patient3" = "ID4116"
  )
)

rna_counts <- Read10X("/n/data1/dfci/cancerimm/dougan/Chong_Zuo/MSIHpaper/raw_data/ms13/sample_filtered_feature_bc_matrix/")
hto_counts <- Read10X("/n/data1/dfci/cancerimm/dougan/Chong_Zuo/MSIHpaper/raw_data/ms13_hto_count_output/umi_count/",gene.column = 1)
seurat_table <- CreateSeuratObject(counts = rna_counts, project = "MS13")
common_cells <- intersect(colnames(seurat_table), paste0(colnames(hto_counts),"-1"))
seurat_table <- subset(seurat_table, cells = common_cells)
colnames(hto_counts) <- paste0(colnames(hto_counts),"-1")
hto_counts <- hto_counts[, common_cells]
seurat_table[["HTO"]] <- CreateAssayObject(counts = hto_counts)
seurat_table <- NormalizeData(seurat_table, assay = "HTO", normalization.method = "CLR")
seurat_table <- ScaleData(seurat_table, assay = "HTO")
zero_cells <- colnames(seurat_table)[Matrix::colSums(GetAssayData(seurat_table, assay = "HTO", slot = "counts")) < 5]
length(zero_cells)
seurat_table <- subset(seurat_table, cells = setdiff(colnames(seurat_table), zero_cells))
seurat_table <- HTODemux(seurat_table, assay = "HTO", positive.quantile = 0.99)
keep <- vector(mode="logical", length=ncol(seurat_table))
Idents(seurat_table) <- "HTO_maxID"
Idents(seurat_table) <- "HTO_classification.global"
seurat_singlets <- subset(seurat_table, idents = "Singlet")
seurat_singlets$type<-"blood"
seurat_singlets$hash.ID <- recode(seurat_singlets$hash.ID,
                                 "p0447-GTCAACTCTTTAGCG" = "ID447_T2",
                                 "p4785-TGATGGCCTATTGGG" = "ID4785",
                                 "p4815-TTCCGCCTCTCTTTG" = "ID4815")
f<-seurat_singlets

g <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/A/outs/per_sample_outs/A/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE
  )

h <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/D/outs/per_sample_outs/D/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE
  )

I <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/C/outs/per_sample_outs/C/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE
  )

J <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/B/outs/per_sample_outs/B/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE
  )

K <- process_hto_sample(
  path = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/MS5/MS5_runs/outs/per_sample_outs/MS5_runs/count/sample_filtered_feature_bc_matrix/",
  add_prefix = FALSE,
   hash_map = c(
    "Patient1" = "ID3435_T2",
    "Patient2" = "ID3468_T2",
    "Patient3" = "ID3856"
  )
  )
  
z<-readRDS("/n/data1/dfci/cancerimm/dougan/Chong_Zuo/Aria_Jiao_merged/R.rds")
z<-JoinLayers(z)
counts <- GetAssayData(z, assay = "RNA", slot = "counts")
meta   <- z@meta.data
z <- CreateSeuratObject(counts = counts, meta.data = meta, project = "NIS793")
z <- subset(z,subset = Source =="Jiao")
z$type<-"blood"
z$hash.ID <- gsub("^Blood_", "ID", z$Batch)

merged_seurat <- merge(
  x = a,
  y = list(b, c, d, e, f, g, h, I, J, K, z),
  add.cell.ids = NULL, # optional: you can give a vector of prefixes for cell names
  project = "NIS793"
)

#base_gene_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/healthy"

cols_to_remove <- c(
  "Tissue", "Batch", "Source", "harmony_clusters", "seurat_clusters",
  "HTO_maxID", "HTO_secondID", "HTO_margin",
  "HTO_classification", "HTO_classification.global","PID","perc_mito","rename_celltype","Treatment"
)
merged_seurat@meta.data <- merged_seurat@meta.data[, !colnames(merged_seurat@meta.data) %in% cols_to_remove]

merged_seurat <- NormalizeData(merged_seurat)
merged_seurat <- FindVariableFeatures(merged_seurat, selection.method = "vst", nfeatures = 3000)
all.genes <- rownames(merged_seurat)
merged_seurat <- ScaleData(merged_seurat, features = VariableFeatures(merged_seurat))
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(object = merged_seurat))
merged_seurat <- IntegrateLayers(
    object = merged_seurat,
    method = HarmonyIntegration,
    orig.reduction = "pca",
    new.reduction = "harmony",
    verbose = TRUE
)
merged_seurat <- FindNeighbors(merged_seurat, reduction = "harmony", dims = 1:15)
merged_seurat <- FindClusters(merged_seurat, resolution = 0.5, cluster.name = "harmonyT_clusters")
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:15, reduction.name = "umap.harmony")
saveRDS(merged_seurat, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/blood.rds")
blood<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/blood.rds")
scRNA.markers <- FindAllMarkers(blood, only.pos = TRUE,min.pct = 0.2,logfc.threshold = 0.5)
saveRDS(scRNA.markers, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/blood_markers.rds")
scRNA.markers<-scRNA.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
scRNA.markers %>% group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup() -> top10

tgfbi_ids     <- c("ID4213","ID5556","ID5555","ID4797")
folfirinox_ids <- c("ID4228","ID3491","ID4081","ID3962","ID4114",
                    "ID4179","ID4271","ID3856","ID3856_T2","ID4228")
naive_ids     <- c("ID4080","ID90136","ID5631","ID4785","ID4815","ID4158","ID4050",
                    "ID4164","ID4830","ID4832","ID5638","ID5676","ID5713","ID5812","ID7549")
all_ids <- c(tgfbi_ids, folfirinox_ids, naive_ids)

blood_subset <- subset(blood, subset = hash.ID %in% all_ids)
blood_subset$Treatment <- ifelse(blood_subset$hash.ID %in% tgfbi_ids, "TGFBi",
                        ifelse(blood_subset$hash.ID %in% folfirinox_ids, "Folfirinox",
                        ifelse(blood_subset$hash.ID %in% naive_ids, "Naive", NA)))

blood_subset <- subset(blood_subset, seurat_clusters != 18) 

blood_subset$Treatment <- factor(blood_subset$Treatment,
                        levels = c("Naive", "Folfirinox","TGFBi"))

plot_cluster_percentages(blood_subset,patient_col = "hash.ID",time_col = "Treatment",cluster_col = "seurat_clusters",time_order = c("Naive","Folfirinox","TGFBi"))

#Analyzing CD8
CD8 <- subset(
  blood_subset,
  subset = (CD8A > 0 | seurat_clusters %in% c(1,2,5,8,9,11,14,15,10)) & CD4 == 0
)
CD8 <- JoinLayers(CD8)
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
CD8 <- FindNeighbors(CD8, reduction = "harmony", dims = 1:10)
CD8 <- FindClusters(CD8, resolution = 0.5, cluster.name = "harmonyT_clusters")
CD8 <- RunUMAP(CD8, reduction = "harmony", dims = 1:10, reduction.name = "umap.harmony")
CD8<-subset(CD8,seurat_clusters != 9)
saveRDS(CD8,"/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/CD8.rds")


features = c("CD3D","CD8A","CD8B","CD4","PDCD1","HAVCR2","LAG3","CTLA4","TIGIT","HLA-DRA","MKI67","STMN1","TUBB","PRF1","GNLY","NKG7","GZMB","GZMA","GZMH","GZMK","CXCL13","IL2","TNF","RORA","GATA3","TBX21","CXCR6","KLRB1","IL7R","CCR7","LEF1","TCF7","SELL","FCGR3A","NCAM1","TRAV1-2")

dot_plot_data <- DotPlot(CD8, features = features)$data
ggplot(dot_plot_data, aes(x = features.plot, y = id, fill = avg.exp.scaled, size = pct.exp)) +
  geom_point(shape = 21, color = "black") + # Stroke proportional to Percent Expressed
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size(range = c(1, 10)) + # Adjust size range for Percent Expressed
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotate x-axis labels
    axis.text.y = element_text(size = 10),             # Adjust y-axis text size
    panel.grid = element_blank(),                      # Remove grid lines
    axis.line = element_line(color = "black", size = 0.5) # Add axis lines
  ) +
  labs(title = "Customized Dot Plot", x = "Features", y = "Cell Identities") +
  guides(
    fill = guide_colorbar(title = "Average Expression"), 
    size = guide_legend(title = "Percent Expressed")
  )

cluster.ids <- c("CD8Tact","CD8Tcm","CD8TpreEXT","CD16+NK","CD8Tcm","MAIT","CD8Tem","CD16-NK","proCD8") 
names(cluster.ids) <- levels(CD8)
CD8 <- RenameIdents(CD8, cluster.ids)
CD8$rename_celltype <- Idents(CD8)


#load existing tumor data
#this object contain 3491,4081,3962,4114,4179,4271,3856
a<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/Original_seurat/tumor_integrated_allsamples_celltypes.rds")
a[["percent.mt"]] <- PercentageFeatureSet(a, pattern = "^MT-")
Tumor_filtered <- subset(a, percent.mt< 10)
Tumor_filtered$type<-"Tumor"

tumor_part1 <- subset(Tumor_filtered, PID %in% c("3491", "4080", "3962", "4114","4179", "4271", "3856","90136"))
colnames(tumor_part1@meta.data)[
  colnames(tumor_part1@meta.data) == "PID"
] <- "hash.ID"
tumor_part1$hash.ID <- paste0("ID", tumor_part1$hash.ID)
colnames(tumor_part1@meta.data)[
  colnames(tumor_part1@meta.data) == "tissue"
] <- "type"
tumor_part1@meta.data <- tumor_part1@meta.data[, !colnames(tumor_part1@meta.data) %in% 
  c("RNA_snn_res.0.6", "seurat_clusters", "integrated_snn_res.0.6","perc_mito")]
#Load extra libraries

samples <- list(
  "ID4228_P2"   = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/4228_Tumor_P2_P22/P2/sample_filtered_feature_bc_matrix/",
  "ID4228_P2-2" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/4228_Tumor_P2_P22/P2-2/sample_filtered_feature_bc_matrix/",
  "ID4080"      = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4080/raw_feature_bc_matrix/",
  "ID90136"     = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID90136/raw_feature_bc_matrix/",
  "ID5631"     = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID5631/raw_feature_bc_matrix/",
  "ID4785"     = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/MS12/MS12_runs/outs/per_sample_outs/MS12_runs/count/sample_filtered_feature_bc_matrix/",
  "ID4158"     = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4158/raw_feature_bc_matrix/",
  "ID4050"     = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4050/raw_feature_bc_matrix/",
  "ID4164"    = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4164/raw_feature_bc_matrix/",
  "ID4830"    = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4830/raw_feature_bc_matrix/",
  "ID4832"    = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID4832/raw_feature_bc_matrix/",
  "ID5638"   = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID5638/raw_feature_bc_matrix/",
  "ID5676"   = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID5676/raw_feature_bc_matrix/",
  "ID5713"  = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID5713/raw_feature_bc_matrix/",
  "ID5812" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID5812/raw_feature_bc_matrix/",
  "ID7549" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/ID7549/raw_feature_bc_matrix/",
  "ID4213" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/4213_Tumor_P1_P12/P1/sample_filtered_feature_bc_matrix/",
  "ID4213_2" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/4213_Tumor_P1_P12/P1-2/sample_filtered_feature_bc_matrix/",
  "ID5556" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/P4/",
  "ID5555" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/P5-1/",
  "ID5555_2" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/P5-2/",
  "ID4797" = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3_NIS793_matrix/P8/"
)

# Load and process all samples
seurat_list <- lapply(names(samples), function(id) {
  load_and_process(samples[[id]], hash_id = id)
})

# Combine them into one Seurat object (if desired)
tumor_part2 <- merge(seurat_list[[1]], y = seurat_list[-1])
tumortotal <- merge(tumor_part1, y = tumor_part2)

tumortotal <- NormalizeData(tumortotal)
tumortotal <- FindVariableFeatures(tumortotal, selection.method = "vst", nfeatures = 3000)
all.genes <- rownames(tumortotal)
tumortotal <- ScaleData(tumortotal, features = VariableFeatures(tumortotal))
tumortotal <- RunPCA(tumortotal, features = VariableFeatures(object = tumortotal))
tumortotal <- IntegrateLayers(
    object = tumortotal,
    method = HarmonyIntegration,
    orig.reduction = "pca",
    new.reduction = "harmony",
    verbose = TRUE
)
tumortotal <- FindNeighbors(tumortotal, reduction = "harmony", dims = 1:15)
tumortotal <- FindClusters(tumortotal, resolution = 0.5, cluster.name = "harmonyT_clusters")
tumortotal <- RunUMAP(tumortotal, reduction = "harmony", dims = 1:15, reduction.name = "umap.harmony")
tumortotal$hash.ID <- sub("_.*", "", tumortotal$hash.ID)


tgfbi_ids     <- c("ID4213","ID5556","ID5555","ID4797")
folfirinox_ids <- c("ID4228","ID3491","ID4081","ID3962","ID4114",
                    "ID4179","ID4271","ID3856","ID4228")
naive_ids     <- c("ID4080","ID90136","ID5631","ID4785","ID4815","ID4158","ID4050",
                    "ID4164","ID4830","ID4832","ID5638","ID5676","ID5713","ID5812","ID7549")

# add a new column 'treatment' to your Seurat object metadata
tumortotal$Treatment <- ifelse(tumortotal$hash.ID %in% tgfbi_ids, "TGFBi",
                        ifelse(tumortotal$hash.ID %in% folfirinox_ids, "Folfirinox",
                        ifelse(tumortotal$hash.ID %in% naive_ids, "Naive", NA)))
                        
saveRDS(tumortotal, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds")
tumortotal <- JoinLayers(tumortotal)
scRNA.markers <- FindAllMarkers(tumortotal, only.pos = TRUE,min.pct = 0.2,logfc.threshold = 0.5)
saveRDS(scRNA.markers, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor_markers.rds")
scRNA.markers<-scRNA.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
scRNA.markers %>% group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup() -> top10
#7 Acinar cell, #11 Endothelial cell
cluster.ids <- c("CD4","CD8","Macs/DC","proTumor","Bcell","Plasma","NK/NKT","Fibroblast2","Treg","Macs/DC","Tumor","EndothelialCell","Fibroblast","ProliferatingCell","CD8","MastCell","Tumor","ProliferatingCell2","Tumor","EndothelialCell") 
names(cluster.ids) <- levels(tumortotal)
tumortotal <- RenameIdents(tumortotal, cluster.ids)
tumortotal$rename_celltype <- Idents(tumortotal)


#Quantificaiton plot
#Quantification among different timepoint, plot would be each time point at each cluster and each timepoint
meta <- tumortotal@meta.data
# Adjust these names if your columns are different
# Expected columns: Patient (patient ID), Timepoint (time label), rename_celltype (cluster id)
expected <- c("hash.ID", "Treatment", "rename_celltype")
missing_cols <- setdiff(expected, colnames(meta))
if(length(missing_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "),
       ". Rename accordingly (or change 'expected' above).")
}

# Normalize types and create a simple working metadata frame
meta2 <- as.data.frame(tumortotal@meta.data) %>% 
  mutate(
    Patient   = as.character(hash.ID),
    Timepoint = as.character(Treatment),
    Cluster   = as.character(rename_celltype)
  ) %>%
  select(Patient, Timepoint, Cluster)

# Optional: show a quick table to verify
table(meta2$Patient, meta2$Timepoint)   # how many cells per patient x timepoint

# --- 2) counts per patient x timepoint x cluster (include zeros) -------------
# counts where cluster is present
meta2 <- meta2 %>% as.data.frame() %>% tibble::as_tibble()
counts <- meta2 %>%
  dplyr::count(Patient, Timepoint, Cluster, name = "CellCount")

# create full grid so missing cluster occurrences become zeros (important!)
all_combos <- expand_grid(
  Patient = unique(meta2$Patient),
  Timepoint = unique(meta2$Timepoint),
  Cluster = unique(meta2$Cluster)
)

counts_all <- all_combos %>%
  left_join(counts, by = c("Patient", "Timepoint", "Cluster")) %>%
  mutate(CellCount = replace_na(CellCount, 0L))

# totals per patient x timepoint (only timepoints actually present for that patient)
totals <- meta2 %>%
  group_by(Patient, Timepoint) %>%
  summarise(TotalCells = n(), .groups = "drop")

# compute Percent (NA if that patient doesn't have that timepoint at all)
perc_df <- counts_all %>%
  left_join(totals, by = c("Patient", "Timepoint")) %>%
  mutate(
    Percent = if_else(is.na(TotalCells) | TotalCells == 0,
                      NA_real_,
                      (CellCount / TotalCells) * 100)
  )
  perc_df <- tidyr::drop_na(perc_df)

# --- 3) summary (mean ± SE across patients) ----------------------------------
summary_df <- perc_df %>%
  group_by(Cluster, Timepoint) %>%
  summarise(
    n = sum(!is.na(Percent)),                           # number of patients contributing
    Mean = ifelse(n > 0, mean(Percent, na.rm = TRUE), NA_real_),
    SE   = ifelse(n > 1, sd(Percent, na.rm = TRUE) / sqrt(n), NA_real_),
    .groups = "drop"
  )

# --- 4) optional: set factor ordering for plot --------------------------------
# Customize these to your desired chronological order
desired_time_order <- c("Naive","Folfirinox", "TGFBi")  # change to your actual timepoint labels
# If desired_time_order doesn't match exactly, fallback to sorted unique
if(!all(desired_time_order %in% unique(meta2$Timepoint))) {
  desired_time_order <- sort(unique(meta2$Timepoint))
}

# Optional cluster ordering (uses natural order unless you specify)
desired_cluster_order <- c("CD4", "Treg", "CD8","NK/NKT","Bcell","MastCell","Plasma","Macs/DC","Tumor","proTumor","Fibroblast","EndothelialCell","Acinar","ProliferatingCell","17")   # change if needed

summary_df <- summary_df %>%
  mutate(
    Timepoint = factor(Timepoint, levels = desired_time_order),
    Cluster   = factor(Cluster, levels = desired_cluster_order)
  )

perc_df <- perc_df %>%
  mutate(
    Timepoint = factor(Timepoint, levels = desired_time_order),
    Cluster   = factor(Cluster, levels = desired_cluster_order)
  )

# --- 5) plotting: bars = group mean, errorbars = SE, points = patient perc ----
p <- ggplot() +
  # bars & errorbars use summary frame (one row per cluster x timepoint)
  geom_bar(data = summary_df,
           aes(x = Cluster, y = Mean, fill = Timepoint),
           stat = "identity",
           position = position_dodge(width = 0.9),
           color = "black", alpha = 0.8) +
  geom_errorbar(data = summary_df,
                aes(x = Cluster, ymin = Mean - SE, ymax = Mean + SE, group = Timepoint),
                position = position_dodge(width = 0.9),
                width = 0.25, na.rm = TRUE) +
  # individual patient points (one dot per patient for that cluster & timepoint)
  geom_point(data = perc_df %>% filter(!is.na(Percent)),
             aes(x = Cluster, y = Percent, color = Timepoint, group = Timepoint),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
             size = 2, alpha = 0.9) +
  labs(x = "Cluster", y = "Percent of cells (%)",
       title = "Per-patient percentage of each cluster — mean ± SE with patient dots") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2")

perc_df <- perc_df %>% 
  mutate(
    Cluster = factor(Cluster, levels = desired_cluster_order),
    Timepoint = factor(Timepoint, levels = desired_time_order)
  )

# ------------------------------------------
# 1) Perform the two comparisons per cluster
# ------------------------------------------
stat_tests <- perc_df %>%
  group_by(Cluster) %>%
  filter(Timepoint %in% c("Naive", "Folfirinox", "TGFBi")) %>%
  pairwise_wilcox_test(
    Percent ~ Timepoint,
    comparisons = list(
      c("Naive", "Folfirinox"),
      c("Naive", "TGFBi")
    ),
    p.adjust.method = "BH"
  ) %>%
  ungroup()

# ------------------------------------------
# 2) Prepare stat labels for ggpubr
# ------------------------------------------
# compute proper y.position for each cluster individually

max_y <- perc_df %>%
  group_by(Cluster) %>%
  summarise(max_percent = max(Percent, na.rm = TRUE))

stat_tests <- stat_tests %>%
  left_join(max_y, by = "Cluster") %>%
  group_by(Cluster) %>%
  mutate(
    # rank comparisons within each cluster so they get different heights
    comp_rank = row_number(),

    # comparison 1 gets lower bracket, comparison 2 gets higher bracket
    y.position = case_when(
      comp_rank == 1 ~ max_percent + 0.08 * max_percent,    # lower bracket
      comp_rank == 2 ~ max_percent + 0.20 * max_percent     # higher bracket
    ),

    p.label = case_when(
      p.adj <= 0.001 ~ "***",
      p.adj <= 0.01  ~ "**",
      p.adj <= 0.05  ~ "*",
      TRUE           ~ "ns"
    )
  ) %>%
  ungroup()
# Compute true x-axis numeric positions for timepoints within each Cluster
time_offsets <- c(
  "Naive"      = -0.3,
  "TGFBi"      =  0.0,
  "Folfirinox" =  0.3
)

cluster_levels <- levels(summary_df$Cluster)

stat_tests <- stat_tests %>%
  mutate(
    # numeric index of cluster on x-axis
    cluster_index = match(Cluster, cluster_levels),

    # x positions for each comparison line
    xmin = cluster_index + time_offsets[group1],
    xmax = cluster_index + time_offsets[group2]
  )

p <- p +
  ggpubr::stat_pvalue_manual(
    stat_tests,
    label = "p.label",
    xmin = "xmin",
    xmax = "xmax",
    y.position = "y.position",
    tip.length = 0.01,
    size = 5
  )


 seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(gene_set),
    name = score_name
  )

# --- 1) Load required libraries ---
library(Seurat)
library(ggplot2)

# --- 2) Get all available cell types from the signature file ---
sig_gene_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
Sig_gene <- read.csv(sig_gene_path, stringsAsFactors = FALSE, check.names = FALSE)

celltypes <- colnames(Sig_gene)
message("Available cell types:")
print(celltypes)

# --- 3) Add module scores for each cell type ---
score_cols <- c()  # to store module score column names

for (cell in celltypes) {
  # use your existing getGenelist() function
  gene_set <- getGenelist(Celltype = cell)
  gene_set <- intersect(gene_set, rownames(seurat_obj))  # only genes present in object
  
  if (length(gene_set) == 0) {
    message("Skipping ", cell, ": no matching genes found in seurat_obj.")
    next
  }
  
  # make a clean name prefix
  score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
  
  message("Adding module score for: ", cell)
  
  seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(gene_set),
    name = score_name,
    assay = "RNA"
  )
  
  # AddModuleScore creates column name with “1” appended
  score_cols <- c(score_cols, paste0(score_name, "1"))
}

# --- 4) Check which scores were added ---
message("Added score columns:")
print(score_cols)

Idents(seurat_obj) <- factor(Idents(seurat_obj), levels = c("0","1","6","13","14","8","3","10","16","18","2","9","7","12","19","11","4","5","15","17"))


# --- 5) Plot all module scores on the same stacked violin plot ---
VlnPlot(
  seurat_obj,
  features = score_cols,
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()

#subset on Tumor cells
seurat_obj <- JoinLayers(seurat_obj)
tumor <- subset(
  seurat_obj,
  idents = c("3", "10", "16", "18"),
  subset = PTPRC == 0
)
tumor[["RNA"]] <- split(tumor[["RNA"]], f = tumor$hash.ID)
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
#cluster 3 is immune cell engulfment
tumor<-subset(tumor,seurat_clusters != 3)

tumor <- NormalizeData(tumor)
tumor <- FindVariableFeatures(tumor, selection.method = "vst", nfeatures = 1000)
tumor <- ScaleData(tumor)
tumor <- RunPCA(tumor)
tumor <- IntegrateLayers(
  object = tumor, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
tumor <- FindNeighbors(tumor, reduction = "harmony", dims = 1:8)
tumor <- FindClusters(tumor, resolution = 0.1, cluster.name = "harmonyT_clusters")
tumor <- RunUMAP(tumor, reduction = "harmony", dims = 1:8, reduction.name = "umap.harmony")

#pankeratin,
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
  seurat_obj,
  features = score_cols,
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()

scRNA.markers %>%
group_by(cluster) %>%
dplyr::filter(avg_log2FC > 0.5) %>%
slice_head(n = 10)  %>%
ungroup() -> top10
DoHeatmap(scRNA.list , features = top10$gene) + NoLegend()

C3,C6
p1 <- FeaturePlot(tumor, features = "TFF1",   label = TRUE,order = TRUE)
p2 <- FeaturePlot(tumor, features = "S100A2", label = TRUE,order = TRUE)
p3 <- FeaturePlot(tumor, features = "CLDN18",   label = TRUE,order = TRUE)
p4 <- FeaturePlot(tumor, features = "MKI67",  label = TRUE,order = TRUE)
p5 <- FeaturePlot(tumor, features = "KRT5",   label = TRUE,order = TRUE)
p6 <- FeaturePlot(tumor, features = "KRT17",  label = TRUE,order = TRUE)

# 2 × 3 layout
(p1 | p2 | p3) /
(p4 | p5 | p6)


seurat_obj<-tumor
sig_gene_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
Sig_gene <- read.csv(sig_gene_path, stringsAsFactors = FALSE, check.names = FALSE)

celltypes <- colnames(Sig_gene)
message("Available cell types:")
print(celltypes)

# --- 3) Add module scores for each cell type ---
score_cols <- c()  # to store module score column names

for (cell in celltypes) {
  # use your existing getGenelist() function
  gene_set <- getGenelist(Celltype = cell)
  gene_set <- intersect(gene_set, rownames(seurat_obj))  # only genes present in object
  
  if (length(gene_set) == 0) {
    message("Skipping ", cell, ": no matching genes found in seurat_obj.")
    next
  }
  
  # make a clean name prefix
  score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
  
  message("Adding module score for: ", cell)
  
  seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(gene_set),
    name = score_name,
    assay = "RNA"
  )
  
  # AddModuleScore creates column name with “1” appended
  score_cols <- c(score_cols, paste0(score_name, "1"))
}

# --- 4) Check which scores were added ---
message("Added score columns:")
print(score_cols)

Idents(seurat_obj) <- factor(Idents(seurat_obj), levels = c("9","7","2","6","4","10","5","0","1","11","3","8"))


# --- 5) Plot all module scores on the same stacked violin plot ---
VlnPlot(
  seurat_obj,
  features = score_cols,
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()

plot_module_scores <- function(
  seurat_obj,
  sig_csv,
  group_by = "Treatment",
  id_highlight = "hash.ID",
  signatures_to_plot = NULL  # Optional: vector of signatures to plot
) {
  
  # 1) Load signature CSV
  Sig_gene <- read.csv(sig_csv, stringsAsFactors = FALSE, check.names = FALSE)
  celltypes <- colnames(Sig_gene)
  
  # If signatures_to_plot is provided, filter
  if (!is.null(signatures_to_plot)) {
    celltypes <- intersect(celltypes, signatures_to_plot)
  }
  
  message("Signatures to compute:")
  print(celltypes)
  
  # 2) Compute module scores
  score_cols <- c()
  for (cell in celltypes) {
    gene_set <- getGenelist(Celltype = cell)
    gene_set <- intersect(gene_set, rownames(seurat_obj))
    
    if (length(gene_set) == 0) {
      message("Skipping ", cell, ": no matching genes found in seurat_obj.")
      next
    }
    
    score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
    
    message("Adding module score for: ", cell)
    
    seurat_obj <- AddModuleScore(
      object = seurat_obj,
      features = list(gene_set),
      name = score_name,
      assay = "RNA"
    )
    
    score_cols <- c(score_cols, paste0(score_name, "1"))
  }
  
  message("Added score columns:")
  print(score_cols)


# Path to your signature CSV
sig_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"

# Plot module scores for the "Raghavan_scBasal" signature
p <- draw_score_comparison_by_group_violins_T3(
    seurat = seurat_obj,
    sig_csv = sig_path,
    signatures_to_plot = "Raghavan_scBasal",
    group.by = "Treatment"
)

# Show the plot
p

#subset on fibroblast
seurat_obj<-readRDS("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/tumor.rds")
seurat_obj <- JoinLayers(seurat_obj)
Fibroblast <- subset(
  seurat_obj,
  idents = c("12","7"),
  subset = PTPRC == 0
)
#Two patient have only 1 fibroblast
cell_counts <- table(Fibroblast$hash.ID)
print(cell_counts)

# Identify IDs with >= 5 cells
valid_ids <- names(cell_counts[cell_counts >= 5])

# Subset your Seurat object to keep only those IDs
Fibroblast <- subset(Fibroblast, subset = hash.ID %in% valid_ids)
Fibroblast[["RNA"]] <- split(Fibroblast[["RNA"]], f = Fibroblast$hash.ID)
Fibroblast <- NormalizeData(Fibroblast)
Fibroblast <- FindVariableFeatures(Fibroblast, selection.method = "vst", nfeatures = 1000)
Fibroblast <- ScaleData(Fibroblast)
Fibroblast <- RunPCA(Fibroblast)
Fibroblast <- IntegrateLayers(
  object = Fibroblast, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
Fibroblast <- FindNeighbors(Fibroblast, reduction = "harmony", dims = 1:8)
Fibroblast <- FindClusters(Fibroblast, resolution = 0.1, cluster.name = "harmonyF_clusters")
Fibroblast <- RunUMAP(Fibroblast, reduction = "harmony", dims = 1:8, reduction.name = "umap.harmony")
Fibroblast<-JoinLayers(Fibroblast)





library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)

# NOTE: This code assumes the 'Fibroblast' Seurat object is loaded and contains 
# 'FAP' gene expression in the 'RNA' assay, and 'hash.ID' and 'Treatment' in @meta.data.

# --- 1. Data Preparation and Patient-Level FAP Calculation ---

# Get FAP expression data
fap_expression <- GetAssayData(Fibroblast, assay = "RNA", slot = "data")["FAP", , drop = FALSE]

# Create a data frame of FAP scores
fap_df <- as.data.frame(t(fap_expression)) %>%
    dplyr::rename(FAP_Score = FAP) %>%
    rownames_to_column(var = "Cell")

# We need both hash.ID (Patient) AND Treatment
metadata_df <- Fibroblast@meta.data %>%
    select(hash.ID, Treatment) %>%
    rownames_to_column(var = "Cell")

# Combine data and flag FAP-positive cells (expression > 1)
fap_data_combined <- metadata_df %>%
    left_join(fap_df, by = "Cell") %>%
    mutate(FAP_Positive = FAP_Score > 0.1)

# Calculate Patient-specific percentage FAP Positive
patient_fap_percentage <- fap_data_combined %>%
    group_by(hash.ID, Treatment) %>%
    summarise(
        Total_Cells = n(),
        FAP_Positive_Count = sum(FAP_Positive),
        Patient_FAP_Positive_Pct = (FAP_Positive_Count / Total_Cells) * 100,
        .groups = "drop"
    )

# --- 2. Calculate Mean Percentage (for Bar Heights) ---

mean_fap_pct_by_treatment <- patient_fap_percentage %>%
    group_by(Treatment) %>%
    summarise(
        Mean_FAP_Positive_Pct = mean(Patient_FAP_Positive_Pct, na.rm = TRUE),
        Count_Patients = n_distinct(hash.ID),
        Total_Cells_in_Group = sum(Total_Cells),
        .groups = "drop"
    ) %>%
    mutate(Mean_FAP_Negative_Pct = 100 - Mean_FAP_Positive_Pct)


# --- 3. STATISTICAL TESTING (Wilcoxon Rank Sum Test on Patient Means) ---

# Define the treatment groups
TREATMENT_UPFRONT <- "Naive" 
TREATMENT_FFX <- "FFX"
TREATMENT_FFX_NIS793 <- "FFX + NIS793"

p_values <- list()

# Define data vectors for each group
group_A_upfront <- patient_fap_percentage %>% filter(Treatment == TREATMENT_UPFRONT) %>% pull(Patient_FAP_Positive_Pct)
group_B_ffx <- patient_fap_percentage %>% filter(Treatment == TREATMENT_FFX) %>% pull(Patient_FAP_Positive_Pct)
group_C_nis <- patient_fap_percentage %>% filter(Treatment == TREATMENT_FFX_NIS793) %>% pull(Patient_FAP_Positive_Pct)


# Comparison 1: Upfront resected vs FFX
if (length(group_A_upfront) > 1 && length(group_B_ffx) > 1) {
    wtest_1 <- wilcox.test(group_A_upfront, group_B_ffx)
    p_values$Upfront_vs_FFX <- signif(wtest_1$p.value, 3)
}

# Comparison 2: FFX vs FFX + NIS793
if (length(group_B_ffx) > 1 && length(group_C_nis) > 1) {
    wtest_2 <- wilcox.test(group_B_ffx, group_C_nis)
    p_values$FFX_vs_NIS793 <- signif(wtest_2$p.value, 3)
}

# Comparison 3 (Top Line): Upfront resected vs FFX + NIS793
if (length(group_A_upfront) > 1 && length(group_C_nis) > 1) {
    wtest_3 <- wilcox.test(group_A_upfront, group_C_nis)
    p_values$Upfront_vs_NIS793 <- signif(wtest_3$p.value, 3)
}


# --- 4. Reshape Data for Plotting ---

treatment_order <- c(TREATMENT_UPFRONT, TREATMENT_FFX, TREATMENT_FFX_NIS793) 

plot_data_long <- mean_fap_pct_by_treatment %>%
    pivot_longer(
        cols = starts_with("Mean_FAP"),
        names_to = "FAP_Status",
        values_to = "Percentage"
    ) %>%
    mutate(
        FAP_Status = factor(recode(FAP_Status,
                                   "Mean_FAP_Positive_Pct" = "All FAP+ fibroblasts",
                                   "Mean_FAP_Negative_Pct" = "All FAP- fibroblasts"),
                            levels = c("All FAP- fibroblasts", "All FAP+ fibroblasts")),
        Treatment = factor(Treatment, levels = treatment_order)
    )

# Prepare labels for patient n=
patient_n_labels <- mean_fap_pct_by_treatment %>%
    mutate(label = paste0("n=", Count_Patients))


# --- 5. Plot Generation (Including Three P-value Annotations) ---

plot_colors <- c("All FAP+ fibroblasts" = "darkgreen", "All FAP- fibroblasts" = "black")
y_p_low <- 105   # Y position for the two lower bars
y_p_high <- 115 # Y position for the top bar (Upfront vs FFX + NIS793)


fap_plot <- ggplot(plot_data_long, aes(x = Treatment, y = Percentage, fill = FAP_Status)) +
    
    # Stacked Bars
    geom_bar(stat = "identity", position = "stack", width = 0.5) +
    
    # Custom Colors
    scale_fill_manual(values = plot_colors, name = "Aggregate\nfibroblasts (%)") +
    
    # Percentage Labels inside bars
    geom_text(aes(label = paste0(round(Percentage), "%")), 
              position = position_stack(vjust = 0.5), 
              color = "white", fontface = "bold", size = 5) +
    
    # N= labels at the bottom (Patient Count)
    geom_text(data = patient_n_labels, 
              aes(x = Treatment, y = -5, label = label), 
              inherit.aes = FALSE, size = 4, fontface = "bold") +
    
    # --- STATISTICAL ANNOTATIONS ---
    
    # Annotation 1 (Low Line): Upfront vs FFX 
    {if (!is.null(p_values$Upfront_vs_FFX)) 
        list(
            annotate("segment", x = 1, xend = 2, y = y_p_low, yend = y_p_low, color = "black", size = 1),
            annotate("text", x = 1.5, y = y_p_low * 1.02, label = paste0("p=", p_values$Upfront_vs_FFX), size = 4, fontface = "bold")
        )
    } +
    
    # Annotation 2 (Low Line): FFX vs FFX + NIS793 
    {if (!is.null(p_values$FFX_vs_NIS793)) 
        list(
            annotate("segment", x = 2, xend = 3, y = y_p_low, yend = y_p_low, color = "black", size = 1),
            annotate("text", x = 2.5, y = y_p_low * 1.02, label = paste0("p=", p_values$FFX_vs_NIS793), size = 4, fontface = "bold")
        )
    } +
    
    # Annotation 3 (High Line, spanning all): Upfront vs FFX + NIS793
    {if (!is.null(p_values$Upfront_vs_NIS793)) 
        list(
            annotate("segment", x = 1, xend = 3, y = y_p_high, yend = y_p_high, color = "black", size = 1),
            annotate("text", x = 2, y = y_p_high * 1.02, label = paste0("p=", p_values$Upfront_vs_NIS793), size = 4, fontface = "bold")
        )
    } +
    
    # Custom Axes and Theme
    scale_y_continuous(limits = c(-15, 125), expand = expansion(mult = c(0, 0))) + 
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(), 
        axis.ticks = element_blank(),
        axis.line.y = element_blank(),
        axis.line.x = element_line(size = 1.0, color = "black"),
        axis.text.x = element_text(size = 14, face = "bold", margin = margin(t=10)),
        legend.position = "right",
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 11)
    )

print(fap_plot)



res <- plot_cluster_percentages(
  seurat_obj = tumortotal,
  patient_col = "hash.ID",
  time_col = "Treatment",
  cluster_col = "rename_celltype",
  time_order = c("Naive","Folfirinox","TGFBi"),
  cluster_order = c("myCAF","iCAF","apCAF","7")
)


seurat_obj<-Fibroblast
sig_gene_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
Sig_gene <- read.csv(sig_gene_path, stringsAsFactors = FALSE, check.names = FALSE)

celltypes <- colnames(Sig_gene)
message("Available cell types:")
print(celltypes)

# --- 3) Add module scores for each cell type ---
score_cols <- c()  # to store module score column names

for (cell in celltypes) {
  # use your existing getGenelist() function
  gene_set <- getGenelist(Celltype = cell)
  gene_set <- intersect(gene_set, rownames(seurat_obj))  # only genes present in object
  
  if (length(gene_set) == 0) {
    message("Skipping ", cell, ": no matching genes found in seurat_obj.")
    next
  }
  
  # make a clean name prefix
  score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
  
  message("Adding module score for: ", cell)
  
  seurat_obj <- AddModuleScore(
    object = seurat_obj,
    features = list(gene_set),
    name = score_name,
    assay = "RNA"
  )
  
  # AddModuleScore creates column name with “1” appended
  score_cols <- c(score_cols, paste0(score_name, "1"))
}

# --- 4) Check which scores were added ---
message("Added score columns:")
print(score_cols)

# --- 5) Plot all module scores on the same stacked violin plot ---
VlnPlot(
  seurat_obj,
  features = score_cols[5:6],
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()

Fibroblast$Treatment <- factor(Fibroblast$Treatment,
                        levels = c("Naive", "Folfirinox","TGFBi"))


seurat_obj <- Fibroblast

features = c("ACTA2","FAP", "LMNA")

dot_plot_data <- DotPlot(
  seurat_obj,
  features = features,
  group.by = "seurat_clusters"
)$data
dot_plot_data$id <- factor(
  dot_plot_data$id,
  levels = c("0","5","3","7","4","6","1","2")
)
ggplot(dot_plot_data,
       aes(x = features.plot, y = id, fill = avg.exp.scaled, size = pct.exp)) +
  geom_point(shape = 21, color = "black", aes(stroke = pct.exp / 30)) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size(range = c(1, 10)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", size = 0.5)
  ) +
  labs(title = "Customized Dot Plot", x = "Features", y = "Cell Identities")

Idents(seurat_obj) <- seurat_obj$seurat_clusters
cluster.ids <- c("myCAF","iCAF","myCAF","apCAF") 
names(cluster.ids) <- levels(seurat_obj)
seurat_obj <- RenameIdents(seurat_obj, cluster.ids)
seurat_obj$rename_celltype <- Idents(seurat_obj)

saveRDS(seurat_obj,"/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/fibroblast_processed.rds")


#Signature comparison
sig_path <- "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv"
p <- draw_score_comparison_by_group_violins_T3(
    seurat = Fibroblast,
    sig_csv = sig_path,
    signatures_to_plot = "Elyada_iCAF",
    group.by = "Treatment"
)

plots <- lapply(
  c("KEGG_TGFB", "HALLMARK_TGFB", "BIOCARTA_TGFB", "Liu_TGFB"),
  function(sig) {
    draw_score_comparison_by_group_violins_T3(
      seurat = Fibroblast,
      sig_csv = sig_path,
      signatures_to_plot = sig,
      group.by = "Treatment"
    ) +
      ggtitle(sig) +
      theme(plot.title = element_text(hjust = 0.5))
  }
)

# Arrange in 2 rows, 2 columns
final_plot <- wrap_plots(plots, ncol = 2, nrow = 2)

final_plot







Fibroblast <- JoinLayers(Fibroblast)
scRNA.markers <- FindAllMarkers(Fibroblast, only.pos = TRUE,min.pct = 0.2,logfc.threshold = 0.5)
saveRDS(scRNA.markers, file = "/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/fibroblast_markers.rds")
scRNA.markers<-scRNA.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
scRNA.markers %>% group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup() -> top10


#Macs DC
tumortotal<-JoinLayers(tumortotal)
Macs <- subset(
  tumortotal,
  subset = (rename_celltype %in% c("Macs/DC")) 
)
#Two patient have only 1 fibroblast
cell_counts <- table(Macs$hash.ID)
print(cell_counts)

# Identify IDs with >= 5 cells
valid_ids <- names(cell_counts[cell_counts >= 5])
Macs <- subset(Macs, subset = hash.ID %in% valid_ids)
Macs[["RNA"]] <- split(Macs[["RNA"]], f = Macs$hash.ID)
Macs <- NormalizeData(Macs)
Macs <- FindVariableFeatures(Macs, selection.method = "vst", nfeatures = 3000)
Macs <- ScaleData(Macs)
Macs <- RunPCA(Macs)
Macs <- IntegrateLayers(
  object = Macs, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
Macs <- FindNeighbors(Macs, reduction = "harmony", dims = 1:10)
Macs <- FindClusters(Macs, resolution = 0.3, cluster.name = "harmonyT_clusters")
Macs <- RunUMAP(Macs, reduction = "harmony", dims = 1:10, reduction.name = "umap.harmony")
#0 cDC2, 1 Macs 2Neutrophil 3 T cell remove #10 junk remove 11 pDC
#xCR1 DC1
Macs <- subset(Macs, !seurat_clusters %in% c(3, 10))
Macs <- NormalizeData(Macs)
Macs <- FindVariableFeatures(Macs, selection.method = "vst", nfeatures = 1000)
Macs <- ScaleData(Macs)
Macs <- RunPCA(Macs)
Macs <- IntegrateLayers(
  object = Macs, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
Macs <- FindNeighbors(Macs, reduction = "harmony", dims = 1:10)
Macs <- FindClusters(Macs, resolution = 0.3, cluster.name = "harmonyT_clusters")
Macs <- RunUMAP(Macs, reduction = "harmony", dims = 1:10, reduction.name = "umap.harmony")
Macs <- subset(Macs, !seurat_clusters %in% c(6))
Macs <- FindNeighbors(Macs, reduction = "harmony", dims = 1:10)
Macs <- FindClusters(Macs, resolution = 0.3, cluster.name = "harmonyT_clusters")
Macs <- RunUMAP(Macs, reduction = "harmony", dims = 1:10, reduction.name = "umap.harmony")
#034Neutrophil, #1 cDC2, #2 5,6,7Macs, #8 cDC1, #9 Migratory DC #10 pDC
cluster.ids <- c("Neutrophil","cDC2","Macs","Neutrophil","Neutrophil","Macs","Macs","Macs","cDC1","MigratoryDC","pDC") 
names(cluster.ids) <- levels(Macs)
Macs <- RenameIdents(Macs, cluster.ids)
Macs$rename_celltype <- Idents(Macs)
Macs$Treatment <- factor(Macs$Treatment,
                        levels = c("Naive", "FFX","FFX + NIS793"))
saveRDS(Macs,"/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/Macs_processed.rds")
VlnPlot(
  seurat_obj,
  features = score_cols,
  flip = TRUE,
  stack = TRUE,
  fill.by = "ident",
  assay = "RNA"
) + NoLegend()






