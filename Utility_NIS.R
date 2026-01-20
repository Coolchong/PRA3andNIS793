default_cluster_color_panel <- c("0" = "#ADACCB", "1" = "#F9989A" , "2" =  "#68397A", 
                                 "4" = "#F5CB1A", "3" = "#CB449F", "5" = "mediumseagreen",
                                 "6" = "palevioletred", "7" = "skyblue4", "8" = "brown",
                                 "9" =  "skyblue2", "10" = "burlywood2", "11" = "#3D5EA9" , 
                                 "12" = "khaki", "13" = "darkviolet", "14" = "turquoise", 
                                 "15" = "#CBC8BB", "16" =  "royalblue"  , "17" = "#DF0000", 
                                 "18" = "peru", "19" = "orange", "20" = "grey30",
                                 "21" = "springgreen3" , "22" = "seagreen", "23" = "maroon4",
                                 "24" = "black", "25" = "hotpink") 
options(Seurat.DiscretePalette = default_cluster_color_panel)

DimPlot_with_labels <- function(
    seurat_obj,
    reduction = "umap",
    split.by = NULL,          # <--- NEW
    label = TRUE,
    repel = TRUE,             # <--- avoid labels overlapping
    legend = TRUE,
    colors = default_cluster_color_panel,
    pt_size = 0.3
){
    
    # Build arguments for DimPlot
    dimplot_args <- list(
        object    = seurat_obj,
        reduction = reduction,
        cols      = colors,
        pt.size   = pt_size
    )
    
    # Add split.by only if provided
    if (!is.null(split.by)) {
        dimplot_args$split.by <- split.by
    }
    
    # Base plot
    p <- do.call(DimPlot, dimplot_args) +
        labs(
            x = "UMAP_1",
            y = "UMAP_2"
        ) +
        theme_bw() +
        theme(
            panel.grid   = element_blank(),
            panel.border = element_rect(color = "black", size = 0.8, fill = NA),
            axis.line    = element_blank(),
            legend.position = ifelse(legend, "right", "none")
        )
    
    # Add cluster labels
    if (label) {
        emb <- Embeddings(seurat_obj, reduction = reduction) %>% as.data.frame()
        emb$Cluster <- Idents(seurat_obj)
        
        centers <- emb %>%
            dplyr::group_by(Cluster) %>%
            dplyr::summarise(
                x = mean(.data[[colnames(emb)[1]]]),
                y = mean(.data[[colnames(emb)[2]]]),
                .groups = "drop"
            )
        
        if (repel) {
            p <- p + ggrepel::geom_text_repel(
                data = centers,
                aes(x = x, y = y, label = Cluster),
                size = 6,
                fontface = "bold",
                box.padding = 0.7,
                min.segment.length = 0
            )
        } else {
            p <- p + geom_text(
                data = centers,
                aes(x = x, y = y, label = Cluster),
                size = 6,
                fontface = "bold"
            )
        }
    }
    
    return(p)
}



process_hto_sample <- function(path, project = "NIS793", type = "blood", hash_map = NULL, add_prefix = FALSE) {
  # Read 10X data
  data_list <- Read10X(data.dir = path)
  gene <- data_list[[1]]
  hashtag <- data_list[[2]]
  
  # Create Seurat object with RNA assay explicitly named
  seurat_obj <- CreateSeuratObject(counts = gene, project = project, assay = "RNA")
  
  # Add HTO assay explicitly
  seurat_obj[["HTO"]] <- CreateAssayObject(counts = hashtag)
  
  # Calculate mitochondrial percentage
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  

  # Normalize and scale HTO
  seurat_obj <- NormalizeData(seurat_obj, assay = "HTO", normalization.method = "CLR")
  seurat_obj <- ScaleData(seurat_obj, assay = "HTO")
  
  # Remove cells with zero HTO counts
  zero_cells <- colnames(seurat_obj)[Matrix::colSums(GetAssayData(seurat_obj, assay = "HTO")) == 0]
  if (length(zero_cells) > 0) {
    seurat_obj <- subset(seurat_obj, cells = setdiff(colnames(seurat_obj), zero_cells))
  }
  
  # Demultiplex HTO
  seurat_obj <- HTODemux(seurat_obj, assay = "HTO", positive.quantile = 0.99)
    # Filter out low-quality cells
  seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 1000 & percent.mt < 10)
  
  Idents(seurat_obj) <- "HTO_classification.global"
  
  # Keep singlets only
  singlets <- subset(seurat_obj, idents = "Singlet")
  singlets$type <- type
  
  # Optional: modify hash.ID
  if (add_prefix) {
    singlets$hash.ID <- paste0("ID", singlets$hash.ID)
  }
  if (!is.null(hash_map)) {
    singlets$hash.ID <- recode(singlets$hash.ID, !!!hash_map)
  }
  DefaultAssay(singlets) <- "RNA"
  return(singlets)
}


# Function to read, filter, and annotate one sample
load_and_process <- function(data_dir, hash_id, 
                             project = "NIS793", 
                             type = "Tumor",
                             mt_pattern = "^MT-",
                             mt_cutoff = 10,
                             nfeature_cutoff = 1000) {
  
  # Print progress message
  message("📦 Processing sample: ", hash_id, " | Path: ", data_dir)
  
  seurat_obj <- Read10X(data.dir = data_dir)
  seurat_obj <- CreateSeuratObject(counts = seurat_obj, project = project, assay = "RNA")
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = mt_pattern)
  seurat_obj <- subset(seurat_obj, percent.mt < mt_cutoff & nFeature_RNA > nfeature_cutoff)
  seurat_obj$type <- type
  seurat_obj$hash.ID <- hash_id
  
  message("✅ Finished sample: ", hash_id, 
          " | Cells retained: ", ncol(seurat_obj))
  
  return(seurat_obj)
}



getGenelist <- function(
    Celltype = NULL, 
    show_celltypes = FALSE,
    ...
) {
    Sig_gene <- read.csv("/n/data1/dfci/cancerimm/dougan/PRA3_seurat_object/PRA3-NIS-data/NIS_signature.csv")
    
    if (show_celltypes) {
        message("Available cell types:\n")
        print(colnames(Sig_gene))
        return(invisible(NULL))
    }
    
    if (is.null(Celltype)) {
        stop("Please specify a Celltype or set show_celltypes = TRUE to view available options.")
    }
    
    C1 <- as.character(Celltype)
    
    if (!C1 %in% colnames(Sig_gene)) {
        stop(paste("Celltype", C1, "not found in signature file. Use show_celltypes = TRUE to see valid names."))
    }
    
    tmp <- Sig_gene[[C1]]
    tmp <- tmp[tmp != ""]
    
    return(tmp)
}

draw_score_comparison_by_group_violins_T3 <- function(
        seurat, 
        sig_csv, 
        signatures_to_plot = NULL, 
        clusters = NULL, 
        cells = NULL, 
        group.by = c("Treatment", "hash.ID"),
        y.limits = NULL,
        show_lines = FALSE,
        group.colors = NULL      # <-- NEW: Parameter for custom colors
) { 
 group.by <- match.arg(group.by)

 # ---- 1) Read signature CSV ----
 Sig_gene <- read.csv(sig_csv, stringsAsFactors = FALSE, check.names = FALSE)
 celltypes <- colnames(Sig_gene)
 if (!is.null(signatures_to_plot)) {
 celltypes <- intersect(celltypes, signatures_to_plot)
}
 
# ---- 2) Compute module scores ----
score_cols <- c()
for (cell in celltypes) {
gene_set <- getGenelist(Celltype = cell, sig_path = sig_csv)
 gene_set <- intersect(gene_set, rownames(seurat))
 if (length(gene_set) == 0) { next }
 score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
seurat <- AddModuleScore(seurat, features = list(gene_set), name = score_name, assay = "RNA")
 score_cols <- c(score_cols, paste0(score_name, "1"))
 }

 # ---- 3) Long-format dataframe ----
 df_list <- lapply(score_cols, function(col) {
data.frame(
Cell = colnames(seurat),
 Score = seurat@meta.data[[col]],
Group = if (group.by == "Treatment") seurat$Treatment else seurat$hash.ID,
Patient = seurat$hash.ID,
Cluster = Idents(seurat),
Signature = col,
stringsAsFactors = FALSE
 )
 })
 cell_score_df <- do.call(rbind, df_list)
 
# ---- 4) Optional filters ----
if (!is.null(clusters)) cell_score_df <- subset(cell_score_df, Cluster %in% clusters)
 if (!is.null(cells)) cell_score_df <- subset(cell_score_df, Cell %in% cells)
 
 # ---- 5) Factor order ----
if (group.by == "Treatment") {
 cell_score_df$Group <- factor(cell_score_df$Group, levels = c("Naive", "FFX", "FFX + NIS793"))
 } else {
 cell_score_df$Group <- factor(cell_score_df$Group, levels = unique(cell_score_df$Group))
 }
 
# ---- 6) Count cells per group ----
 group_counts <- table(cell_score_df$Group)
 group_labels <- paste0(names(group_counts), "\n(n=", group_counts, ")")
 names(group_labels) <- names(group_counts)
 
# ---- 7) Compute mean per patient per group ----
library(dplyr)
 patient_means <- cell_score_df %>%
 group_by(Patient, Group, Signature) %>%
 summarise(mean_score = mean(Score, na.rm = TRUE), .groups = "drop")
 
 # ---- 8) Wilcoxon tests using per-patient means ----
 patient_means_for_stats <- patient_means %>%
group_by(Patient, Group) %>%
 summarise(mean_score = mean(mean_score), .groups = "drop")
 
 pvals <- list()
 if (all(c("Naive", "FFX") %in% patient_means_for_stats$Group)) {
 wtest <- wilcox.test(
 x = subset(patient_means_for_stats, Group == "Naive")$mean_score,
 y = subset(patient_means_for_stats, Group == "FFX")$mean_score
)
 pvals$Naive_Folfirinox <- signif(wtest$p.value, 3)
 }
 if (all(c("Naive", "FFX + NIS793") %in% patient_means_for_stats$Group)) {
 wtest <- wilcox.test(
 x = subset(patient_means_for_stats, Group == "Naive")$mean_score,
y = subset(patient_means_for_stats, Group == "FFX + NIS793")$mean_score
)
pvals$Naive_TGFBi <- signif(wtest$p.value, 3)
 }

# ---- 9) Plot ----
 library(ggplot2)
score_violin_plot <- ggplot(cell_score_df, aes(x = Group, y = Score, fill = Group)) +
 geom_violin(aes(color = Group), alpha = 0.8, draw_quantiles = 0.5, size = 0.5,
position = position_dodge(width = 0.9)) +
geom_point(data = patient_means,
aes(y = mean_score, group = Patient, color = Patient),
size = 2, shape = 21, fill = "white",
position = position_dodge(width = 0.9))

# ---- Optional connecting lines ----
if (show_lines) {
 score_violin_plot <- score_violin_plot +
geom_line(data = patient_means %>%
 group_by(Patient) %>% filter(n() > 1),
 aes(y = mean_score, group = Patient),
color = "black", size = 0.6, alpha = 0.5)
}
 
# --- Define colors (Default or Custom) ---
if (is.null(group.colors)) {
 # Default colors
plot_colors <- c("Naive" = "DarkGray", "FFX" = "RoyalBlue", "FFX + NIS793" = "Firebrick")
 } else {
 # Custom colors provided by the user
 plot_colors <- group.colors
 }
    
score_violin_plot <- score_violin_plot +
        scale_fill_manual(
            values = plot_colors,   # <-- Use the determined colors
            aesthetics = c("fill", "color"),
 guide = "none"
 ) +
ylab("Module Score") +
 xlab(group.by) +
scale_x_discrete(labels = group_labels) +
 theme_classic() +
 theme(
axis.title.x = element_text(size = 12, face = "bold"),
axis.title.y = element_text(size = 12, face = "bold"),
axis.text.x = element_text(size = 11),
axis.text.y = element_text(size = 11),
axis.line.x = element_line(size = 1.2),
axis.line.y = element_line(size = 1.2)
)

# ---- Add p-values ----
y_max <- max(cell_score_df$Score, na.rm = TRUE)
y_offset <- (y_max - min(cell_score_df$Score, na.rm = TRUE)) * 0.08

if (!is.null(pvals$Naive_Folfirinox)) {
score_violin_plot <- score_violin_plot +
 annotate("text", x = 1.5, y = y_max + y_offset,
label = paste0("Naive vs FFX p = ", pvals$Naive_Folfirinox),
size = 4, fontface = "italic")
 }
if (!is.null(pvals$Naive_TGFBi)) {
 score_violin_plot <- score_violin_plot +
 annotate("text", x = 2, y = y_max + 2*y_offset,
label = paste0("Naive vs FFX + NIS793 p = ", pvals$Naive_TGFBi),
size = 4, fontface = "italic")
}
 
# ---- Optional y-axis limits ----
 if (!is.null(y.limits)) {
 score_violin_plot <- score_violin_plot + ylim(y.limits)
 }

return(list(
  plot = score_violin_plot,
  cell_score_df = cell_score_df,
  patient_means = patient_means
))
}

plot_cluster_percentages <- function(
  seurat_obj,
  patient_col   = "hash.ID",
  time_col      = "Treatment",
  cluster_col   = "rename_celltype",
  time_order    = NULL,
  cluster_order = NULL
){

  meta <- seurat_obj@meta.data

  # --- 1) Check columns ----------------------------------------------------
  expected <- c(patient_col, time_col, cluster_col)
  missing_cols <- setdiff(expected, colnames(meta))
  if(length(missing_cols) > 0){
    stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
  }

  # --- 2) Extract metadata -------------------------------------------------
  meta2 <- meta %>%
    dplyr::mutate(
      Patient   = as.character(.data[[patient_col]]),
      Timepoint = as.character(.data[[time_col]]),
      Cluster   = as.character(.data[[cluster_col]])
    ) %>%
    dplyr::select(Patient, Timepoint, Cluster) %>%
    as_tibble()

  # --- 3) Cell counts ------------------------------------------------------
  counts <- meta2 %>%
    dplyr::count(Patient, Timepoint, Cluster, name = "CellCount")

  all_combos <- tidyr::expand_grid(
    Patient   = unique(meta2$Patient),
    Timepoint = unique(meta2$Timepoint),
    Cluster   = unique(meta2$Cluster)
  )

  counts_all <- all_combos %>%
    left_join(counts, by = c("Patient", "Timepoint", "Cluster")) %>%
    mutate(CellCount = tidyr::replace_na(CellCount, 0L))

  totals <- meta2 %>%
    group_by(Patient, Timepoint) %>%
    summarise(TotalCells = n(), .groups = "drop")

  perc_df <- counts_all %>%
    left_join(totals, by = c("Patient", "Timepoint")) %>%
    mutate(
      Percent = if_else(TotalCells == 0, NA_real_, (CellCount / TotalCells) * 100)
    ) %>%
    drop_na()

  # --- 4) Mean ± SE --------------------------------------------------------
  summary_df <- perc_df %>%
    group_by(Cluster, Timepoint) %>%
    summarise(
      n    = sum(!is.na(Percent)),
      Mean = mean(Percent, na.rm = TRUE),
      SE   = sd(Percent, na.rm = TRUE) / sqrt(n),
      .groups = "drop"
    )

  # --- 5) Factor ordering --------------------------------------------------
  if(is.null(time_order)){
    time_order <- sort(unique(meta2$Timepoint))
  }
  if(is.null(cluster_order)){
    cluster_order <- sort(unique(meta2$Cluster))
  }

  perc_df <- perc_df %>%
    mutate(
      Timepoint = factor(Timepoint, levels = time_order),
      Cluster   = factor(Cluster,   levels = cluster_order)
    )

  summary_df <- summary_df %>%
    mutate(
      Timepoint = factor(Timepoint, levels = time_order),
      Cluster   = factor(Cluster,   levels = cluster_order)
    )

  # --- 6) Main plot --------------------------------------------------------
  dodge_width <- 0.9

  p <- ggplot() +
    geom_bar(
      data = summary_df,
      aes(x = Cluster, y = Mean, fill = Timepoint),
      stat = "identity",
      position = position_dodge(width = dodge_width),
      color = "black", alpha = 0.85
    ) +
    geom_errorbar(
      data = summary_df,
      aes(x = Cluster, ymin = Mean - SE, ymax = Mean + SE, group = Timepoint),
      position = position_dodge(width = dodge_width),
      width = 0.25
    ) +
    geom_point(
      data = perc_df,
      aes(x = Cluster, y = Percent, color = Timepoint),
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = dodge_width),
      size = 2
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      x = "Cluster", y = "Percent of cells (%)",
      title = "Per-patient percentage of each cluster (mean ± SE)"
    ) +
     scale_fill_brewer(palette = "Set2", name = "Condition") +   # changed legend name
  scale_color_brewer(palette = "Set2", name = "Condition")  

  # --- 7) Pairwise stats ---------------------------------------------------
  if(length(time_order) < 3){
    stop("time_order must have ≥ 3 elements for default comparisons.")
  }

  comparisons <- list(
    c(time_order[1], time_order[2]),
    c(time_order[1], time_order[3])
  )

  stat_tests <- perc_df %>%
    filter(Timepoint %in% time_order[1:3]) %>%
    group_by(Cluster) %>%
    pairwise_wilcox_test(
      Percent ~ Timepoint,
      comparisons = comparisons,
      p.adjust.method = "BH"
    ) %>%
    ungroup()

  max_y <- perc_df %>%
    group_by(Cluster) %>%
    summarise(max_percent = max(Percent, na.rm = TRUE))

  stat_tests <- stat_tests %>%
    left_join(max_y, by = "Cluster") %>%
    group_by(Cluster) %>%
    mutate(
      comp_rank = row_number(),
      y.position = case_when(
        comp_rank == 1 ~ max_percent * 1.08,
        comp_rank == 2 ~ max_percent * 1.20
      ),
      p.label = case_when(
        p.adj <= 0.001 ~ "***",
        p.adj <= 0.01  ~ "**",
        p.adj <= 0.05  ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    ungroup()

  # --- 8) **Correct dodge offsets** (final fix) ------------------------------
  n_tp <- length(time_order)

  offset_values <- (seq_len(n_tp) - (n_tp + 1) / 2) * (dodge_width / n_tp)

  time_offsets <- setNames(offset_values, time_order)

  cluster_levels <- levels(summary_df$Cluster)

  stat_tests <- stat_tests %>%
    mutate(
      cluster_index = match(Cluster, cluster_levels),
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
      size = 5,
      tip.length = 0.01
    )

  # --- return ---------------------------------------------------------------
  return(list(
    plot       = p,
    perc_df    = perc_df,
    summary_df = summary_df,
    stats      = stat_tests
  ))
}

load_tcr_data <- function(path_list, tag = "T") {
  
  if (!tag %in% c("T", "B")) {
    stop('tag must be either "T" or "B".')
  }
  
  all_tcr <- list()
  
  for (id in names(path_list)) {
    
    folder <- path_list[[id]]
    
    filtered_file <- file.path(folder, "filtered_contig_annotations.csv")
    all_file      <- file.path(folder, "all_contig_annotations.csv")
    
    # --- Choose which file to load ---
    if (file.exists(filtered_file) && file.info(filtered_file)$size > 0) {
      message("Loading filtered: ", filtered_file)
      df <- read.csv(filtered_file)
    } else if (file.exists(all_file)) {
      message("Loading ALL: ", all_file)
      df <- read.csv(all_file)
    } else {
      message("❌ No TCR files found in: ", folder)
      next
    }
    
    # --- Modify barcode ---
    df$barcode <- paste0(id, "_", gsub("-1$", paste0("-", tag), df$barcode))
    
    # Store
    all_tcr[[id]] <- df
  }
  
  # Combine everything
  combined_df <- dplyr::bind_rows(all_tcr, .id = "SampleID")
  return(combined_df)
}


plot_cluster_percentages_2 <- function(
    seurat_obj,
    patient_col  = "hash.ID",
    time_col      = "Treatment",
    cluster_col   = "rename_celltype",
    time_order    = NULL,
    cluster_order = NULL,
    # 🌟 NEW PARAMETER: Define specific colors for Timepoint/Treatment
    time_colors   = NULL 
){

 meta <- seurat_obj@meta.data

 # --- 1) Check columns ----------------------------------------------------
 expected <- c(patient_col, time_col, cluster_col)
 missing_cols <- setdiff(expected, colnames(meta))
 if(length(missing_cols) > 0){
   stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
 } 
  # --- 2) Extract metadata -------------------------------------------------
  meta2 <- meta %>%
    dplyr::mutate(
      Patient   = as.character(.data[[patient_col]]),
      Timepoint = as.character(.data[[time_col]]),
      Cluster   = as.character(.data[[cluster_col]])
    ) %>%
    dplyr::select(Patient, Timepoint, Cluster) %>%
    as_tibble()
 # --- 3) Cell counts (Unchanged) ------------------------------------------
 counts <- meta2 %>%
 dplyr::count(Patient, Timepoint, Cluster, name = "CellCount")

  all_combos <- tidyr::expand_grid(
    Patient   = unique(meta2$Patient),
    Timepoint = unique(meta2$Timepoint),
    Cluster   = unique(meta2$Cluster)
 )

  counts_all <- all_combos %>%
    left_join(counts, by = c("Patient", "Timepoint", "Cluster")) %>%
    mutate(CellCount = tidyr::replace_na(CellCount, 0L))
totals <- meta2 %>%
 group_by(Patient, Timepoint) %>%
 summarise(TotalCells = n(), .groups = "drop")

 perc_df <- counts_all %>%
  left_join(totals, by = c("Patient", "Timepoint")) %>%
    mutate(
      Percent = if_else(TotalCells == 0, NA_real_, (CellCount / TotalCells) * 100)
    ) %>%
    drop_na()
 # --- 4) Mean ± SE (Unchanged) --------------------------------------------
  summary_df <- perc_df %>%
    group_by(Cluster, Timepoint) %>%
    summarise(
      n     = sum(!is.na(Percent)),
      Mean = mean(Percent, na.rm = TRUE),
      SE   = sd(Percent, na.rm = TRUE) / sqrt(n),
      .groups = "drop"
    )
 # --- 5) Factor ordering (Unchanged) --------------------------------------
if(is.null(time_order)){
 time_order <- sort(unique(meta2$Timepoint))
  }
  if(is.null(cluster_order)){
    cluster_order <- sort(unique(meta2$Cluster))
  }
  perc_df <- perc_df %>%
    mutate(
      Timepoint = factor(Timepoint, levels = time_order),
      Cluster   = factor(Cluster,   levels = cluster_order)
    )

  summary_df <- summary_df %>%
    mutate(
      Timepoint = factor(Timepoint, levels = time_order),
      Cluster   = factor(Cluster,   levels = cluster_order)
 )

  summary_df <- summary_df %>%
    mutate(
      Timepoint = factor(Timepoint, levels = time_order),
      Cluster   = factor(Cluster,   levels = cluster_order)
    )

  # --- 6) Main plot (MODIFIED) ---------------------------------------------
  dodge_width <- 0.9
 p <- ggplot() +
 geom_bar(
 data = summary_df,
 aes(x = Cluster, y = Mean, fill = Timepoint),
 stat = "identity",
 position = position_dodge(width = dodge_width),
 color = "black", alpha = 0.85
 ) +
geom_errorbar(
 data = summary_df,
aes(x = Cluster, ymin = Mean - SE, ymax = Mean + SE, group = Timepoint),
position = position_dodge(width = dodge_width),
width = 0.25
 ) +
 geom_point(
data = perc_df,
 aes(x = Cluster, y = Percent, color = Timepoint),
position = position_jitterdodge(jitter.width = 0.15, dodge.width = dodge_width),
size = 2
) +
theme_classic() + 
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5)
    ) +
labs(
x = "Cluster", y = "Percent of cells (%)",
title = "Per-patient percentage of each cluster (mean ± SE)"
 )

    # 🌟 NEW CODE: Use provided time_colors if the parameter is not NULL
 if (!is.null(time_colors)) {
# Use scale_fill_manual and scale_color_manual for custom colors
p <- p + 
 scale_fill_manual(values = time_colors, name = "Condition") +
 scale_color_manual(values = time_colors, name = "Condition")
} else {
# Fall back to the default brewer palette if no colors are provided
p <- p +
 scale_fill_brewer(palette = "Set2", name = "Condition") +
scale_color_brewer(palette = "Set2", name = "Condition")
}

 # --- 7) Pairwise stats (Unchanged) ---------------------------------------
if(length(time_order) < 3){
 stop("time_order must have ≥ 3 elements for default comparisons.")
}

 # (Remaining code for stats and stat_pvalue_manual is unchanged)

 comparisons <- list(
c(time_order[1], time_order[2]),
c(time_order[1], time_order[3])
)

 stat_tests <- perc_df %>%
 filter(Timepoint %in% time_order[1:3]) %>%
group_by(Cluster) %>%
 pairwise_wilcox_test(
Percent ~ Timepoint,
      comparisons = comparisons,
      p.adjust.method = "BH"
    ) %>%
    ungroup()
 max_y <- perc_df %>%
 group_by(Cluster) %>%
summarise(max_percent = max(Percent, na.rm = TRUE))

stat_tests <- stat_tests %>%
left_join(max_y, by = "Cluster") %>%
 group_by(Cluster) %>%
 mutate(
comp_rank = row_number(),
y.position = case_when(
        comp_rank == 1 ~ max_percent + 2.2,
        comp_rank == 2 ~ max_percent + 4
      ),
      p.label = case_when(
        p.adj <= 0.001 ~ "***",
        p.adj <= 0.01  ~ "**",
        p.adj <= 0.05  ~ "*",
        TRUE ~ "ns"
      ),p.size = case_when(
            p.adj <= 0.05 ~ 5, # Standard size for significant p-values
            TRUE ~ 3         # Smaller size for "ns" (non-significant)
        )
    ) %>%
    ungroup()

 # --- 8) **Correct dodge offsets** (Unchanged) ----------------------------
 n_tp <- length(time_order)

 offset_values <- (seq_len(n_tp) - (n_tp + 1) / 2) * (dodge_width / n_tp)

 time_offsets <- setNames(offset_values, time_order)

 cluster_levels <- levels(summary_df$Cluster)
stat_tests <- stat_tests %>%
 mutate(
cluster_index = match(Cluster, cluster_levels),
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
 size = 5,
 tip.length = 0.01
 )

 # --- return ---------------------------------------------------------------
  return(list(
 plot       = p,
 perc_df    = perc_df,
    summary_df = summary_df,
    stats = stat_tests
  ))
}

draw_score_corrected <- function(
    seurat, 
    sig_csv, 
    signatures_to_plot = NULL, 
    clusters = NULL, 
    cells = NULL, 
    group.by = c("Treatment", "hash.ID"),
    y.limits = NULL,
    show_lines = FALSE,
    # --- NEW PARAMETER FOR CUSTOM COLORS ---
    custom_colors = NULL 
) { 
    group.by <- match.arg(group.by)
    
    # Define default colors if custom_colors is not provided
    if (is.null(custom_colors)) {
        custom_colors <- c("Naive" = "brown4", "FFX" = "gold2", "FFX + NIS793" = "darkgreen")
    }
    
    # --- 1) Read signature CSV ---- (No Change)
    Sig_gene <- read.csv(sig_csv, stringsAsFactors = FALSE, check.names = FALSE)
    celltypes <- colnames(Sig_gene)
    if (!is.null(signatures_to_plot)) {
        celltypes <- intersect(celltypes, signatures_to_plot)
    }
    
    # ---- 2) Compute module scores ---- (No Change)
    score_cols <- c()
    for (cell in celltypes) {
        gene_set <- getGenelist(Celltype = cell, sig_path = sig_csv)
        gene_set <- intersect(gene_set, rownames(seurat))
        if (length(gene_set) == 0) { next }
        score_name <- paste0("NIS_", gsub("[^[:alnum:]_]", "_", cell))
        seurat <- AddModuleScore(seurat, features = list(gene_set), name = score_name, assay = "RNA")
        score_cols <- c(score_cols, paste0(score_name, "1"))
    }
    
    # ---- 3) Long-format dataframe ---- (No Change)
    df_list <- lapply(score_cols, function(col) {
        data.frame(
            Cell = colnames(seurat),
            Score = seurat@meta.data[[col]],
            Group = if (group.by == "Treatment") seurat$Treatment else seurat$hash.ID,
            Patient = seurat$hash.ID,
            Cluster = Idents(seurat),
            Signature = col,
            stringsAsFactors = FALSE
        )
    })
    cell_score_df <- do.call(rbind, df_list)
    
    # ---- 4) Optional filters ---- (No Change)
    if (!is.null(clusters)) cell_score_df <- subset(cell_score_df, Cluster %in% clusters)
    if (!is.null(cells)) cell_score_df <- subset(cell_score_df, Cell %in% cells)
    
    # ---- 5) Factor order (UPDATED TREATMENT NAMES) ----
    if (group.by == "Treatment") {
        cell_score_df$Group <- factor(cell_score_df$Group, levels = c("Naive", "FFX", "FFX + NIS793"))
    } else {
        cell_score_df$Group <- factor(cell_score_df$Group, levels = unique(cell_score_df$Group))
    }
    
    # ---- 6) Count cells per group ---- (No Change)
    group_counts <- table(cell_score_df$Group)
    group_labels <- paste0(names(group_counts), "\n(n=", group_counts, ")")
    names(group_labels) <- names(group_counts)
    
    # ---- 7) Compute mean per patient per group ----
    library(dplyr)
    patient_means <- cell_score_df %>%
        group_by(Patient, Group, Signature) %>%
        summarise(mean_score = mean(Score, na.rm = TRUE), .groups = "drop")
    
    # ---- 8) Wilcoxon tests using per-patient means (UPDATED TREATMENT NAMES) ----
    patient_means_for_stats <- patient_means %>%
        group_by(Patient, Group) %>%
        summarise(mean_score = mean(mean_score), .groups = "drop")
    
    TREATMENT_A <- "Naive"
    TREATMENT_B <- "FFX"
    TREATMENT_C <- "FFX + NIS793"
    
    pvals <- list()
    # Comparison 1: Naive vs FFX
    if (all(c(TREATMENT_A, TREATMENT_B) %in% patient_means_for_stats$Group)) {
        wtest <- wilcox.test(
            x = subset(patient_means_for_stats, Group == TREATMENT_A)$mean_score,
            y = subset(patient_means_for_stats, Group == TREATMENT_B)$mean_score
        )
        pvals$Naive_FFX <- signif(wtest$p.value, 3)
    }
    # Comparison 2: Naive vs FFX + NIS793
    if (all(c(TREATMENT_A, TREATMENT_C) %in% patient_means_for_stats$Group)) {
        wtest <- wilcox.test(
            x = subset(patient_means_for_stats, Group == TREATMENT_A)$mean_score,
            y = subset(patient_means_for_stats, Group == TREATMENT_C)$mean_score
        )
        pvals$Naive_NIS793 <- signif(wtest$p.value, 3)
    }
    
    # ---- 9) Plot (UPDATED COLOR MAPPING) ----
    library(ggplot2)
    score_violin_plot <- ggplot(cell_score_df, aes(x = Group, y = Score, fill = Group)) +
        geom_violin(aes(color = Group), alpha = 0.8, draw_quantiles = 0.5, size = 0.5,
                    position = position_dodge(width = 0.9)) +
        geom_point(data = patient_means,
                   aes(y = mean_score, group = Patient, color = Patient),
                   size = 2, shape = 21, fill = "white",
                   position = position_dodge(width = 0.9))
    
    # ---- Optional connecting lines ---- (No Change)
    if (show_lines) {
        score_violin_plot <- score_violin_plot +
            geom_line(data = patient_means %>%
                         group_by(Patient) %>% filter(n() > 1),
                      aes(y = mean_score, group = Patient),
                      color = "black", size = 0.6, alpha = 0.5)
    }
    
    score_violin_plot <- score_violin_plot +
        # --- APPLIED CUSTOM COLORS ---
        scale_fill_manual(
            values = custom_colors,
            aesthetics = c("fill", "color"),
            guide = "none"
        ) +
        ylab("Module Score") +
        xlab(group.by) +
        scale_x_discrete(labels = group_labels) +
        theme_classic() +
        theme(
            axis.title.x = element_text(size = 12, face = "bold"),
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 11),
            axis.text.y = element_text(size = 11),
            axis.line.x = element_line(size = 1.2),
            axis.line.y = element_line(size = 1.2)
        )
    
    # ---- Add p-values (UPDATED LABELS) ----
    y_max <- max(cell_score_df$Score, na.rm = TRUE)
    y_offset <- (y_max - min(cell_score_df$Score, na.rm = TRUE)) * 0.08

    # Naive vs FFX
    if (!is.null(pvals$Naive_FFX)) {
        score_violin_plot <- score_violin_plot +
            annotate("text", x = 1.5, y = y_max + y_offset,
                     label = paste0("Naive vs FFX p = ", pvals$Naive_FFX),
                     size = 4, fontface = "italic")
    }
    # Naive vs FFX + NIS793
    if (!is.null(pvals$Naive_NIS793)) {
        score_violin_plot <- score_violin_plot +
            annotate("text", x = 2, y = y_max + 2*y_offset,
                     label = paste0("Naive vs FFX + NIS793 p = ", pvals$Naive_NIS793),
                     size = 4, fontface = "italic")
    }
    
    # ---- Optional y-axis limits ---- (No Change)
    if (!is.null(y.limits)) {
        score_violin_plot <- score_violin_plot + ylim(y.limits)
    }
    
    return(score_violin_plot)
}


draw_single_gene <- function(
    seurat,
    gene,
    clusters = NULL,
    cells = NULL,
    group.by = c("Treatment", "hash.ID"),
    y.limits = NULL,
    show_lines = FALSE,
    custom_colors = NULL
){
    group.by <- match.arg(group.by)

    # Default colors
    if (is.null(custom_colors)) {
        custom_colors <- c("Naive" = "brown4", 
                           "FFX" = "gold2", 
                           "FFX + NIS793" = "darkgreen")
    }

    # ---- 1) Extract expression ----
    if (!(gene %in% rownames(seurat))) {
        stop(paste("Gene", gene, "not found in Seurat object"))
    }

    expr_values <- FetchData(seurat, vars = gene)

    df <- data.frame(
        Cell = rownames(expr_values),
        Score = expr_values[[gene]],
        Group = if (group.by == "Treatment") seurat$Treatment else seurat$hash.ID,
        Patient = seurat$hash.ID,
        Cluster = Idents(seurat),
        Signature = gene,
        stringsAsFactors = FALSE
    )

    # ---- 2) Optional subsetting ----
    if (!is.null(clusters)) df <- subset(df, Cluster %in% clusters)
    if (!is.null(cells)) df <- subset(df, Cell %in% cells)

    # ---- 3) Factor group order ----
    if (group.by == "Treatment") {
        df$Group <- factor(df$Group, 
                           levels = c("Naive", "FFX", "FFX + NIS793"))
    } else {
        df$Group <- factor(df$Group, 
                           levels = unique(df$Group))
    }

    # ---- 4) Count cells ----
    group_counts <- table(df$Group)
    group_labels <- paste0(names(group_counts), "\n(n=", group_counts, ")")
    names(group_labels) <- names(group_counts)

    # ---- 5) Compute mean per patient ----
    library(dplyr)
    patient_means <- df %>%
        group_by(Patient, Group) %>%
        summarise(mean_score = mean(Score, na.rm = TRUE), .groups = "drop")

    # ---- 6) t-tests (3 comparisons) ----
    T_A <- "Naive"
    T_B <- "FFX"
    T_C <- "FFX + NIS793"

    pvals <- list()

    # Naive vs FFX
    if (all(c(T_A, T_B) %in% patient_means$Group)) {
        ttest <- t.test(
            subset(patient_means, Group == T_A)$mean_score,
            subset(patient_means, Group == T_B)$mean_score
        )
        pvals$A_B <- signif(ttest$p.value, 3)
    }

    # Naive vs FFX + NIS793
    if (all(c(T_A, T_C) %in% patient_means$Group)) {
        ttest <- t.test(
            subset(patient_means, Group == T_A)$mean_score,
            subset(patient_means, Group == T_C)$mean_score
        )
        pvals$A_C <- signif(ttest$p.value, 3)
    }

    # ---- NEW ----
    # FFX vs FFX + NIS793
    if (all(c(T_B, T_C) %in% patient_means$Group)) {
        ttest <- t.test(
            subset(patient_means, Group == T_B)$mean_score,
            subset(patient_means, Group == T_C)$mean_score
        )
        pvals$B_C <- signif(ttest$p.value, 3)
    }

    # ---- 7) Plot ----
    library(ggplot2)
    p <- ggplot(df, aes(x = Group, y = Score, fill = Group)) +
        geom_violin(aes(color = Group), alpha = 0.8, draw_quantiles = 0.5, size = 0.5,
                    position = position_dodge(width = 0.9)) +
        geom_point(data = patient_means,
                   aes(y = mean_score, group = Patient, color = Patient),
                   size = 2, shape = 21, fill = "white",
                   position = position_dodge(width = 0.9))

    # Optional lines
    if (show_lines) {
        p <- p + geom_line(
            data = patient_means %>% group_by(Patient) %>% filter(n() > 1),
            aes(y = mean_score, group = Patient),
            color = "black", size = 0.6, alpha = 0.5
        )
    }

    # Colors
    p <- p +
        scale_fill_manual(values = custom_colors, 
                          aesthetics = c("fill", "color"),
                          guide = "none") +
        ylab(paste0(gene, " Expression")) +
        xlab(group.by) +
        scale_x_discrete(labels = group_labels) +
        theme_classic() +
        theme(
            axis.title.x = element_text(size = 12, face = "bold"),
            axis.title.y = element_text(size = 12, face = "bold"),
            axis.text.x = element_text(size = 11),
            axis.text.y = element_text(size = 11),
            axis.line.x = element_line(size = 1.2),
            axis.line.y = element_line(size = 1.2)
        )

    # ---- 8) Add p-values (three rows now) ----
    y_max <- max(df$Score, na.rm = TRUE)
    y_min <- min(df$Score, na.rm = TRUE)
    y_offset <- (y_max - y_min) * 0.08

    # Row 1: Naive vs FFX
    if (!is.null(pvals$A_B)) {
        p <- p + annotate("text", x = 1.5, 
                          y = y_max + y_offset,
                          label = paste0("Naive vs FFX p = ", pvals$A_B),
                          size = 4, fontface = "italic")
    }

    # Row 2: Naive vs FFX + NIS793
    if (!is.null(pvals$A_C)) {
        p <- p + annotate("text", x = 2,
                          y = y_max + 2*y_offset,
                          label = paste0("Naive vs FFX + NIS793 p = ", pvals$A_C),
                          size = 4, fontface = "italic")
    }

    # ---- NEW ROW ----
    # Row 3: FFX vs FFX + NIS793
    if (!is.null(pvals$B_C)) {
        p <- p + annotate("text", x = 2.5,
                          y = y_max + 3*y_offset,
                          label = paste0("FFX vs FFX + NIS793 p = ", pvals$B_C),
                          size = 4, fontface = "italic")
    }

    # ---- 9) Y limits ----
    if (!is.null(y.limits)) p <- p + ylim(y.limits)

    return(p)
}










plot_patient_gene_percentage <- function(
        seurat_object,
        gene,
        assay = "RNA",
        threshold = 0.1,
        patient_col = "hash.ID",
        treatment_col = "Treatment"
){
    expr <- GetAssayData(seurat_object, assay = assay, slot = "data")[gene, , drop = FALSE]
    
    expr_df <- as.data.frame(t(expr)) %>%
        rownames_to_column("Cell") %>%
        dplyr::rename(GeneScore = all_of(gene))
    
    # -------------------------
    # 2. Extract Metadata
    # -------------------------
    meta_df <- seurat_object@meta.data %>%
        rownames_to_column("Cell") %>%
        select(Cell, all_of(patient_col), all_of(treatment_col))
    
    # -------------------------
    # 3. Merge & define positive cells
    # -------------------------
    merged <- meta_df %>%
        left_join(expr_df, by = "Cell") %>%
        mutate(Gene_Positive = GeneScore > threshold)
    
    # -------------------------
    # 4. Patient-level percentages
    # -------------------------
    patient_pct <- merged %>%
        group_by(across(all_of(c(patient_col, treatment_col)))) %>%
        summarise(
            Total_Cells = n(),
            Positive_Count = sum(Gene_Positive),
            Positive_Pct = 100 * Positive_Count / Total_Cells,
            .groups = "drop"
        )
    
    # -------------------------
    # 5. Average percentage by treatment
    # -------------------------
    treatment_summary <- patient_pct %>%
        group_by(across(all_of(treatment_col))) %>%
        summarise(
            Mean_Positive = mean(Positive_Pct),
            n_patients = n_distinct(.data[[patient_col]]),
            .groups = "drop"
        ) %>%
        mutate(Mean_Negative = 100 - Mean_Positive)
    
    # -------------------------
    # 6. Statistics (Wilcoxon)
    # -------------------------
    treatments <- unique(meta_df[[treatment_col]])
    if (length(treatments) != 3){
        stop("This function currently expects EXACTLY 3 treatment groups.")
    }
    
    A <- treatments[1]; B <- treatments[2]; C <- treatments[3]
    
    vecA <- patient_pct %>% filter(.data[[treatment_col]] == A) %>% pull(Positive_Pct)
    vecB <- patient_pct %>% filter(.data[[treatment_col]] == B) %>% pull(Positive_Pct)
    vecC <- patient_pct %>% filter(.data[[treatment_col]] == C) %>% pull(Positive_Pct)
    
    pvals <- list()
    if (length(vecA)>1 && length(vecB)>1) pvals[[paste(A,"vs",B)]] <- signif(wilcox.test(vecA,vecB)$p.value,3)
    if (length(vecB)>1 && length(vecC)>1) pvals[[paste(B,"vs",C)]] <- signif(wilcox.test(vecB,vecC)$p.value,3)
    if (length(vecA)>1 && length(vecC)>1) pvals[[paste(A,"vs",C)]] <- signif(wilcox.test(vecA,vecC)$p.value,3)
    
    # -------------------------
    # 7. Prepare data for stacked plot
    # -------------------------
    plot_long <- treatment_summary %>%
        pivot_longer(
            cols = c("Mean_Positive", "Mean_Negative"),
            names_to = "Status",
            values_to = "Percentage"
        ) %>%
        mutate(
            Status = factor(
                Status,
                levels = c("Mean_Negative", "Mean_Positive"),
                labels = c(
                    paste0("All ", gene, "- fibroblasts"),
                    paste0("All ", gene, "+ fibroblasts")
                )
            )
        )

    # --------------------------------------------------------
    # **8. Set X-axis order (add here!)**
    # --------------------------------------------------------
    desired_order <- c("Naive", "FFX", "FFX + NIS793")

    plot_long[[treatment_col]] <- factor(
        plot_long[[treatment_col]],
        levels = desired_order
    )

    treatment_summary[[treatment_col]] <- factor(
        treatment_summary[[treatment_col]],
        levels = desired_order
    )
    # --------------------------------------------------------
    
    # Y positions for p-value lines
    y_low  <- 105
    y_high <- 115
    
    # -------------------------
    # 9. Plot
    # -------------------------
    colors <- setNames(
        c("red", "black"),
        c(
            paste0("All ", gene, "+ fibroblasts"),
            paste0("All ", gene, "- fibroblasts")
        )
    )
    
    p <- ggplot(plot_long, aes(x = .data[[treatment_col]], y = Percentage, fill = Status)) +
        geom_bar(stat = "identity", width = 0.5) +
        scale_fill_manual(values = colors) +
        
        geom_text(aes(label = paste0(round(Percentage),"%")),
                  position = position_stack(vjust = 0.5),
                  color = "white", size = 5, fontface = "bold") +
        
        geom_text(data = treatment_summary,
                  aes(x = .data[[treatment_col]], y = -5,
                      label = paste0("n=", n_patients)),
                  inherit.aes = FALSE, size = 4, fontface = "bold") +
        
        {
            L <- list()
            if (!is.null(pvals[[paste(A,"vs",B)]])){
                L <- c(L,
                       annotate("segment", x = 1, xend = 2, y = y_low, yend = y_low),
                       annotate("text", x = 1.5, y = y_low*1.02,
                                label = paste0("p=", pvals[[paste(A,"vs",B)]]),
                                size = 4, fontface = "bold"))
            }
            if (!is.null(pvals[[paste(B,"vs",C)]])){
                L <- c(L,
                       annotate("segment", x = 2, xend = 3, y = y_low, yend = y_low),
                       annotate("text", x = 2.5, y = y_low*1.02,
                                label = paste0("p=", pvals[[paste(B,"vs",C)]]),
                                size = 4, fontface = "bold"))
            }
            if (!is.null(pvals[[paste(A,"vs",C)]])){
                L <- c(L,
                       annotate("segment", x = 1, xend = 3, y = y_high, yend = y_high),
                       annotate("text", x = 2, y = y_high*1.02,
                                label = paste0("p=", pvals[[paste(A,"vs",C)]]),
                                size = 4, fontface = "bold"))
            }
            L
        } +
        
        scale_y_continuous(limits = c(-15,125), expand = expansion(c(0,0))) +
        labs(x = NULL, y = NULL, fill = paste0(gene," status")) +
        theme_classic() +
        theme(
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.line.y = element_blank(),
            axis.text.x = element_text(size = 14, face = "bold"),
            legend.position = "right"
        )
    
    print(p)
    
    return(list(
        patient_percentages = patient_pct,
        summary = treatment_summary,
        p_values = pvals,
        plot = p
    ))
}


plot_patient_gene_percentage <- function(
        seurat_object,
        gene,                         # now 1 or 2 genes
        assay = "RNA",
        threshold = 0.1,
        patient_col = "hash.ID",
        treatment_col = "Treatment"
){
    # -------------------------
    # 1. Extract expression (1 or 2 genes)
    # -------------------------
    expr <- GetAssayData(seurat_object, assay = assay, slot = "data")[gene, , drop = FALSE]

    expr_df <- as.data.frame(t(expr)) %>%
        rownames_to_column("Cell")

    # Rename / create positive-both indicator
    if (length(gene) == 1) {
        expr_df <- expr_df %>%
            dplyr::rename(GeneScore = all_of(gene))
    } else if (length(gene) == 2) {
        expr_df <- expr_df %>%
            mutate(
                Gene_Positive_Both =
                    (.data[[gene[1]]] > threshold) &
                    (.data[[gene[2]]] > threshold)
            )
    }

    # -------------------------
    # 2. Extract Metadata
    # -------------------------
    meta_df <- seurat_object@meta.data %>%
        rownames_to_column("Cell") %>%
        select(Cell, all_of(patient_col), all_of(treatment_col))

    # -------------------------
    # 3. Merge & define positive cells
    # -------------------------
    merged <- meta_df %>%
        left_join(expr_df, by = "Cell")

    if (length(gene) == 1) {
        merged <- merged %>%
            mutate(Gene_Positive = GeneScore > threshold)
    } else if (length(gene) == 2) {
        merged <- merged %>%
            mutate(Gene_Positive = Gene_Positive_Both)
    }

    # -------------------------
    # 4. Patient-level percentages
    # -------------------------
    patient_pct <- merged %>%
        group_by(across(all_of(c(patient_col, treatment_col)))) %>%
        summarise(
            Total_Cells = n(),
            Positive_Count = sum(Gene_Positive),
            Positive_Pct = 100 * Positive_Count / Total_Cells,
            .groups = "drop"
        )

    # -------------------------
    # 5. Average percentage by treatment
    # -------------------------
    treatment_summary <- patient_pct %>%
        group_by(across(all_of(treatment_col))) %>%
        summarise(
            Mean_Positive = mean(Positive_Pct),
            n_patients = n_distinct(.data[[patient_col]]),
            .groups = "drop"
        ) %>%
        mutate(Mean_Negative = 100 - Mean_Positive)

    # -------------------------
    # 6. Statistics (Wilcoxon)
    # -------------------------
    treatments <- unique(meta_df[[treatment_col]])
    if (length(treatments) != 3){
        stop("This function currently expects EXACTLY 3 treatment groups.")
    }

    A <- treatments[1]; B <- treatments[2]; C <- treatments[3]

    vecA <- patient_pct %>% filter(.data[[treatment_col]] == A) %>% pull(Positive_Pct)
    vecB <- patient_pct %>% filter(.data[[treatment_col]] == B) %>% pull(Positive_Pct)
    vecC <- patient_pct %>% filter(.data[[treatment_col]] == C) %>% pull(Positive_Pct)

  pvals <- list()
if (length(vecA)>1 && length(vecB)>1)
    pvals[[paste(A,"vs",B)]] <- signif(t.test(vecA, vecB)$p.value, 3)

if (length(vecB)>1 && length(vecC)>1)
    pvals[[paste(B,"vs",C)]] <- signif(t.test(vecB, vecC)$p.value, 3)

if (length(vecA)>1 && length(vecC)>1)
    pvals[[paste(A,"vs",C)]] <- signif(t.test(vecA, vecC)$p.value, 3)
    # -------------------------
    # 7. Prepare data for stacked plot
    # -------------------------
    # Label for legend
    if (length(gene) == 1) {
        pos_label <- paste0("All ", gene, "+ fibroblasts")
        neg_label <- paste0("All ", gene, "- fibroblasts")
    } else if (length(gene) == 2) {
        pos_label <- paste0("All ", gene[1], "+", gene[2], "+ fibroblasts")
        neg_label <- paste0("All others")
    }

    plot_long <- treatment_summary %>%
        pivot_longer(
            cols = c("Mean_Positive", "Mean_Negative"),
            names_to = "Status",
            values_to = "Percentage"
        ) %>%
        mutate(
            Status = factor(
                Status,
                levels = c("Mean_Negative", "Mean_Positive"),
                labels = c(neg_label, pos_label)
            )
        )

    # --------------------------------------------------------
    # 8. Set X-axis order
    # --------------------------------------------------------
    desired_order <- c("Naive", "FFX", "FFX + NIS793")

    plot_long[[treatment_col]] <- factor(
        plot_long[[treatment_col]],
        levels = desired_order
    )

    treatment_summary[[treatment_col]] <- factor(
        treatment_summary[[treatment_col]],
        levels = desired_order
    )

    # -------------------------
    # 9. Plot
    # -------------------------
    colors <- setNames(
        c("red", "black"),
        c(pos_label, neg_label)
    )

    y_low  <- 105
    y_high <- 115

    p <- ggplot(plot_long, aes(x = .data[[treatment_col]], y = Percentage, fill = Status)) +
        geom_bar(stat = "identity", width = 0.5) +
        scale_fill_manual(values = colors) +
        geom_text(aes(label = paste0(round(Percentage),"%")),
                  position = position_stack(vjust = 0.5),
                  color = "white", size = 5, fontface = "bold") +
        geom_text(data = treatment_summary,
                  aes(x = .data[[treatment_col]], y = -5,
                      label = paste0("n=", n_patients)),
                  inherit.aes = FALSE, size = 4, fontface = "bold") +
        {
            L <- list()
            if (!is.null(pvals[[paste(A,"vs",B)]])){
                L <- c(L,
                       annotate("segment", x = 1, xend = 2, y = y_low, yend = y_low),
                       annotate("text", x = 1.5, y = y_low*1.02,
                                label = paste0("p=", pvals[[paste(A,"vs",B)]]),
                                size = 4, fontface = "bold"))
            }
            if (!is.null(pvals[[paste(B,"vs",C)]])){
                L <- c(L,
                       annotate("segment", x = 2, xend = 3, y = y_low, yend = y_low),
                       annotate("text", x = 2.5, y = y_low*1.02,
                                label = paste0("p=", pvals[[paste(B,"vs",C)]]),
                                size = 4, fontface = "bold"))
            }
            if (!is.null(pvals[[paste(A,"vs",C)]])){
                L <- c(L,
                       annotate("segment", x = 1, xend = 3, y = y_high, yend = y_high),
                       annotate("text", x = 2, y = y_high*1.02,
                                label = paste0("p=", pvals[[paste(A,"vs",C)]]),
                                size = 4, fontface = "bold"))
            }
            L
        } +
        scale_y_continuous(limits = c(-15,125), expand = expansion(c(0,0))) +
        labs(x = NULL, y = NULL, fill = paste0(paste(gene, collapse = " & "), " status")) +
        theme_classic() +
        theme(
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            axis.line.y = element_blank(),
            axis.text.x = element_text(size = 14, face = "bold"),
            legend.position = "right"
        )

    print(p)

    return(list(
        patient_percentages = patient_pct,
        summary = treatment_summary,
        p_values = pvals,
        plot = p
    ))
}


run_pseudobulk_deseq2 <- function(seurat_obj, 
                          assay_name = "RNA", 
                          slot_name = "counts", 
                          design_formula = ~ treatment,
                          comparison_pair = c("treatment", "FFX", "Naive"), # NEW: defines the contrast to report
                          all_levels = c("Naive", "FFX", "FFX + NIS793"), # NEW: all possible treatment levels
                          min_gene_counts = 10) {
# 1. Prepare Data and Filter Cell Metadata
 
 # Extract raw counts matrix
 counts <- GetAssayData(seurat_obj, assay = assay_name, slot = slot_name)

 # Extract relevant metadata for pseudobulking
 # Ensure 'Treatment' column exists and contains the three levels
 meta <- seurat_obj@meta.data %>% 
 dplyr::select(hash.ID, Treatment)

 meta$cell_id <- rownames(meta)

# CRITICAL: Filter metadata to include only cell IDs present in the counts matrix
valid_cells <- intersect(meta$cell_id, colnames(counts))
 meta <- meta[meta$cell_id %in% valid_cells, ]

 cat("Number of cells kept for pseudobulking:", nrow(meta), "\n")
 
# 2. Create Pseudobulk Aggregation

# Define sample groups (e.g., Patient_Treatment)
 meta$sample_id <- paste(meta$hash.ID, meta$Treatment, sep="_")
 
 # Sum counts per grouping to create the pseudobulk matrix
pseudobulk <- sapply(unique(meta$sample_id), function(id){
cells <- meta$cell_id[meta$sample_id == id]
 Matrix::rowSums(counts[, cells, drop = FALSE])
})

pseudobulk <- as.matrix(pseudobulk)


sample_info <- data.frame(
sample_id = colnames(pseudobulk),
patient_id = sapply(strsplit(colnames(pseudobulk), "_"), `[`, 1),
treatment  = sapply(strsplit(colnames(pseudobulk), "_"), `[`, 2)
)
    
rownames(sample_info) <- sample_info$sample_id

condition_col <- comparison_pair[1] # e.g., "treatment"
group_A <- comparison_pair[2]       # e.g., "FFX" (Numerator)
group_B <- comparison_pair[3]       # e.g., "Naive" (Denominator/Reference)
    
    # Get samples belonging to the two groups being compared
samples_A <- rownames(sample_info[sample_info[[condition_col]] == group_A, , drop = FALSE])
samples_B <- rownames(sample_info[sample_info[[condition_col]] == group_B, , drop = FALSE])

 # Calculate total counts for the two comparison groups
gene_sum_A <- rowSums(pseudobulk[, samples_A, drop = FALSE])
gene_sum_B <- rowSums(pseudobulk[, samples_B, drop = FALSE])

 # Keep genes where AT LEAST ONE treatment group has total counts >= min_gene_counts
keep_genes <- gene_sum_A >= min_gene_counts | gene_sum_B >= min_gene_counts
pseudobulk <- pseudobulk[keep_genes, ]

cat("Genes kept after filtering (total counts >= ", min_gene_counts, "):", sum(keep_genes), "\n")
cat("Genes removed:", sum(!keep_genes), "\n")

# Re-filter sample_info
 sample_info <- sample_info[colnames(pseudobulk), , drop = FALSE]

 # 6. Run DESeq2 Analysis

# Ensure factor levels are set correctly for the condition column
    # CRITICAL: Set the factor levels using ALL_LEVELS to allow multi-group comparison
sample_info[[condition_col]] <- factor(sample_info[[condition_col]], levels = all_levels)
    
    # Remove any samples that do not belong to the desired 'all_levels'
    valid_samples <- sample_info[[condition_col]] %in% all_levels
    sample_info <- sample_info[valid_samples, ]
    pseudobulk <- pseudobulk[, rownames(sample_info), drop = FALSE]
    
 # Create DESeqDataSet object
 dds <- DESeqDataSetFromMatrix(
        countData = pseudobulk,
        colData   = sample_info,
        design    = design_formula
    )
    
# Run DESeq analysis (this must run on all samples)
 cat("Running DESeq2...\n")
dds <- DESeq(dds)

# Extract results using the specified comparison pair
    # The format is c("factor", "numerator_level", "denominator_level")
res <- results(dds, contrast = comparison_pair)
res1 <- as.data.frame(res)
 
# Clean results
res1 <- na.omit(res1)

 cat("DESeq2 analysis complete. Returning results dataframe for", 
        paste0(comparison_pair[2], " versus ", comparison_pair[3]), ".\n")
 return(res1)
}


create_plot_volcano_sc <- function(res1, g, l, label_points = TRUE, draw_vline = TRUE, 
                                   highlight_color_g = "red", highlight_color_l = "blue", 
                                   label_size = 3, max_overlaps = 10, # <-- MODIFIED DEFAULT
                                   label_distance = 0.5, show_gene_counts_on_plot = FALSE, 
                                   draw_cline = TRUE, p_value_column = "padj",
                                   segment_line_thickness = 0.2, # <-- NEW PARAMETER for line thickness
                                   min_segment_length_repel = 0.1) { # <-- NEW PARAMETER for min segment length
    
    g <- as.character(g)
    l <- as.character(l)
    
    # Check if 'g' and 'l' are in the row names of 'res1'
    for (i in g) {
        if (!(i %in% rownames(res1))) {
            print(paste("Row name", i, "not found in res1"))
        }
    }
    for (i in l) {
        if (!(i %in% rownames(res1))) {
            print(paste("Row name", i, "not found in res1"))
        }
    }
    
    # Check if the specified p-value column exists
    if (!(p_value_column %in% colnames(res1))) {
        stop(paste("The specified p-value column '", p_value_column, "' is not in res1", sep=""))
    }
    
    color_idx <- ifelse(rownames(res1) %in% g, "g",
                        ifelse(rownames(res1) %in% l, "l", "0"))
    label_idx <- ifelse((rownames(res1) %in% g | rownames(res1) %in% l) & !grepl("Rik", rownames(res1)), rownames(res1), "")
    
    # Subset data for 'g' and 'l'
    data_g <- res1[g, ]
    data_l <- res1[l, ]
    
    # Calculate x-axis limits based on the range of 2 * log2FoldChange after removing the outlier
    x_range <- range(res1$log2FoldChange, na.rm = TRUE)
    x_lim <- c(x_range[1] - 0.5, x_range[2] + 0.5)
    
    # Use the specified p-value column for log10 transformation and modification
    res1$log10_modified <- ifelse(log10(res1[[p_value_column]]) < -60, -60, log10(res1[[p_value_column]]))
    data_g$log10_modified <- ifelse(log10(data_g[[p_value_column]]) < -60, -60, log10(data_g[[p_value_column]]))
    data_l$log10_modified <- ifelse(log10(data_l[[p_value_column]]) < -60, -60, log10(data_l[[p_value_column]]))
    
    # Calculate y-axis limits based on the range of modified log10(pvalue)
    y_range <- range(res1$log10_modified, na.rm = TRUE)
    y_lim <- c(y_range[1], y_range[2] + 0.5)
    
    # Create the plot
    p <- ggplot(res1, aes(x = log2FoldChange, y = log10_modified)) +
        geom_point(size = 1, color = "lightgrey") +
        geom_point(data = data_g, aes(x = log2FoldChange, y = log10_modified), color = highlight_color_g) +
        geom_point(data = data_l, aes(x = log2FoldChange, y = log10_modified), color = highlight_color_l) +
        xlab("Log2FoldChange") +
        ylab(paste0("log10(", p_value_column, ")")) + 
        scale_color_manual(values = c("black", highlight_color_g, highlight_color_l)) +
        theme_bw() +
        theme(
            legend.position = "none",
            panel.grid.major = element_blank(),    # Remove major grid lines
            panel.grid.minor = element_blank(),    # Remove minor grid lines
            panel.border = element_blank(),        # Remove panel border
            axis.line = element_line(color = "black"),  # Make axis lines darker
            axis.ticks = element_line(color = "black"), # Make axis ticks darker
            axis.text = element_text(color = "black"),  # Make axis text darker
            axis.title = element_text(color = "black")  # Make axis title darker
        ) +
        xlim(x_lim) +
        ylim(y_lim)
    
    # Conditionally add vertical lines
    if (draw_vline) {
        p <- p + geom_vline(xintercept = -1, linetype = "dashed", color = "blue") +
            geom_vline(xintercept = 1, linetype = "dashed", color = "blue")
    }
    if (draw_cline) {
        p <- p + geom_vline(xintercept = 0, linetype = "dashed", color = "blue")
    }
    
    # Conditionally add labels using ggrepel to avoid overlap
    if (label_points) {
        p <- p + geom_text_repel(aes(label = label_idx), size = label_size, color = "black", 
                                 max.overlaps = max_overlaps, # Use the new max_overlaps default/parameter
                                 box.padding = label_distance, 
                                 point.padding = label_distance * 0.5,
                                 segment.size = segment_line_thickness, # <-- NEW: Control line thickness
                                 min.segment.length = unit(min_segment_length_repel, "lines")) # <-- NEW: Min segment length
    }
    
    # Conditionally show the number of upregulated and downregulated genes from list 'g' on the plot
if (show_gene_counts_on_plot) {
     
     # Check if a separate list of downregulated genes (l) was provided
     if (length(l) > 0) {
         # Scenario 1: Both 'g' (upregulated focus) and 'l' (downregulated focus) are provided
         up_in_g <- sum(res1$log2FoldChange > 0 & rownames(res1) %in% g, na.rm = TRUE)
         down_in_g <- sum(res1$log2FoldChange < 0 & rownames(res1) %in% l, na.rm = TRUE)
         
     } else {
         # Scenario 2: Only 'g' is provided (l is empty or NULL), so count both up/down 
         #             genes *within* the 'g' list.
         up_in_g <- sum(res1$log2FoldChange > 0 & rownames(res1) %in% g, na.rm = TRUE)
         down_in_g <- sum(res1$log2FoldChange < 0 & rownames(res1) %in% g, na.rm = TRUE) # <-- Key change: Use 'g' here
     }
     
     gene_counts_text <- paste(down_in_g, up_in_g)
     
     p <- p + annotate("text", x = x_lim[1], y = y_lim[2], label = down_in_g, hjust = 0, vjust = 1, size = 4, color = "blue") +
         annotate("text", x = x_lim[2], y = y_lim[2], label = up_in_g, hjust = 1, vjust = 1, size = 4, color = "red")
 }
    return(p)
}


plot_cluster_percentages_2 <- function(
    seurat_obj,
    patient_col  = "hash.ID",
    time_col     = "Treatment",
    cluster_col  = "rename_celltype",
    time_order   = NULL,
    cluster_order = NULL,
    time_colors  = NULL,
    selected_cluster = NULL
){

    meta <- seurat_obj@meta.data

    # --- 1) Check columns ----------------------------------------------------
    expected <- c(patient_col, time_col, cluster_col)
    missing_cols <- setdiff(expected, colnames(meta))
    if(length(missing_cols) > 0){
        stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
    } 
    
    # --- 2) Extract metadata (and FILTER) ------------------------------------
    meta2 <- meta %>%
        dplyr::mutate(
            Patient   = as.character(.data[[patient_col]]),
            Timepoint = as.character(.data[[time_col]]),
            Cluster   = as.character(.data[[cluster_col]])
        ) %>%
        dplyr::select(Patient, Timepoint, Cluster) %>%
        as_tibble()

    if(!is.null(selected_cluster)){
        if(!selected_cluster %in% unique(meta2$Cluster)){
            stop("selected_cluster not found in data: ", selected_cluster)
        }
        meta2 <- meta2 %>% dplyr::filter(Cluster == selected_cluster)
    }
    
    # --- 3) Cell counts and Percentage Calculation ---------------------------
    counts <- meta2 %>%
        dplyr::count(Patient, Timepoint, Cluster, name = "CellCount")

    all_combos <- tidyr::expand_grid(
        Patient   = unique(meta2$Patient),
        Timepoint = unique(meta2$Timepoint),
        Cluster   = unique(meta2$Cluster)
    )

    counts_all <- all_combos %>%
        left_join(counts, by = c("Patient", "Timepoint", "Cluster")) %>%
        mutate(CellCount = tidyr::replace_na(CellCount, 0L))

    totals <- meta %>%
        dplyr::mutate(
            Patient   = as.character(.data[[patient_col]]),
            Timepoint = as.character(.data[[time_col]])
        ) %>%
        group_by(Patient, Timepoint) %>%
        summarise(TotalCells = n(), .groups = "drop")

    perc_df <- counts_all %>%
        left_join(totals, by = c("Patient", "Timepoint")) %>%
        mutate(
            Percent = if_else(TotalCells == 0, NA_real_, (CellCount / TotalCells) * 100)
        ) %>%
        drop_na()
    
    # --- 4) Mean ± SE --------------------------------------------------------
    summary_df <- perc_df %>%
        group_by(Cluster, Timepoint) %>%
        summarise(
            n     = sum(!is.na(Percent)),
            Mean  = mean(Percent, na.rm = TRUE),
            SE    = sd(Percent, na.rm = TRUE) / sqrt(n),
            .groups = "drop"
        )
    
    # --- 5) Factor ordering ---------------------------------------------------
    if(is.null(time_order)){
        time_order <- sort(unique(perc_df$Timepoint))
    }
    if(is.null(cluster_order)){
        cluster_order <- sort(unique(perc_df$Cluster))
    } else if (!is.null(selected_cluster)){
        cluster_order <- selected_cluster
    }
    
    perc_df <- perc_df %>%
        mutate(
            Timepoint = factor(Timepoint, levels = time_order),
            Cluster   = factor(Cluster,   levels = cluster_order)
        )

    summary_df <- summary_df %>%
        mutate(
            Timepoint = factor(Timepoint, levels = time_order),
            Cluster   = factor(Cluster,   levels = cluster_order)
        )

    # --- 6) Main plot ---------------------------------------------------------
    dodge_width <- 0.9
    p <- ggplot() +
        geom_bar(
            data = summary_df,
            aes(x = Cluster, y = Mean, fill = Timepoint),
            stat = "identity",
            position = position_dodge(width = dodge_width),
            color = "black", alpha = 0.85
        ) +
        geom_errorbar(
            data = summary_df,
            aes(x = Cluster, ymin = Mean - SE, ymax = Mean + SE, group = Timepoint),
            position = position_dodge(width = dodge_width),
            width = 0.25
        ) +
        geom_point(
            data = perc_df,
            aes(x = Cluster, y = Percent, color = Timepoint),
            position = position_jitterdodge(jitter.width = 0.15, dodge.width = dodge_width),
            size = 2
        ) +
        theme_classic() + 
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5)
        ) +
        labs(
            x = "Cluster", y = "Percent of cells (%)",
            title = paste0("Per-patient percentage of ", unique(perc_df$Cluster), " (mean ± SE)")
        )

    if (!is.null(time_colors)) {
        p <- p + 
            scale_fill_manual(values = time_colors, name = "Condition") +
            scale_color_manual(values = time_colors, name = "Condition")
    } else {
        p <- p +
            scale_fill_brewer(palette = "Set2", name = "Condition") +
            scale_color_brewer(palette = "Set2", name = "Condition")
    }

    # --- 7) Pairwise stats ----------------------------------------------------
    if(length(time_order) < 2){
        message("Skipping statistical tests: Less than 2 time points available for comparison.")
        stat_tests <- data.frame()

    } else if(length(time_order) == 2){

        comparisons <- list(c(time_order[1], time_order[2]))
        
        stat_tests <- perc_df %>%
            group_by(Cluster) %>%
            pairwise_wilcox_test(
                Percent ~ Timepoint,
                comparisons = comparisons,
                p.adjust.method = "BH"
            ) %>%
            ungroup()

        max_y <- perc_df %>%
            group_by(Cluster) %>%
            summarise(max_percent = max(Percent, na.rm = TRUE))

        stat_tests <- stat_tests %>%
            left_join(max_y, by = "Cluster") %>%
            group_by(Cluster) %>%
            mutate(
                y.position = max_percent + 2.2,
                p.label = case_when(
                    p.adj <= 0.001 ~ "***",
                    p.adj <= 0.01  ~ "**",
                    p.adj <= 0.05  ~ "*",
                    TRUE ~ "ns"
                ),
                p.size = case_when(
                    p.adj <= 0.05 ~ 5,
                    TRUE ~ 3
                )
            ) %>%
            ungroup()

    } else {

        comparisons <- list(
            c(time_order[1], time_order[2]),
            c(time_order[1], time_order[3])
        )

        stat_tests <- perc_df %>%
            filter(Timepoint %in% time_order[1:3]) %>%
            group_by(Cluster) %>%
            pairwise_wilcox_test(
                Percent ~ Timepoint,
                comparisons = comparisons,
                p.adjust.method = "BH"
            ) %>%
            ungroup()

        max_y <- perc_df %>%
            group_by(Cluster) %>%
            summarise(max_percent = max(Percent, na.rm = TRUE))

        stat_tests <- stat_tests %>%
            left_join(max_y, by = "Cluster") %>%
            group_by(Cluster) %>%
            mutate(
                comp_rank = row_number(),
                y.position = case_when(
                    comp_rank == 1 ~ max_percent + 2.2,
                    comp_rank == 2 ~ max_percent + 4
                ),
                p.label = case_when(
                    p.adj <= 0.001 ~ "***",
                    p.adj <= 0.01  ~ "**",
                    p.adj <= 0.05  ~ "*",
                    TRUE ~ "ns"
                ),
                p.size = case_when(
                    p.adj <= 0.05 ~ 5,
                    TRUE ~ 3
                )
            ) %>%
            ungroup()
    }

    # --- 8) Add p-values -----------------------------------------------------
    if(nrow(stat_tests) > 0){
        n_tp <- length(time_order)

        offset_values <- (seq_len(n_tp) - (n_tp + 1) / 2) * (dodge_width / n_tp)

        time_offsets <- setNames(offset_values, time_order)

        cluster_levels <- levels(summary_df$Cluster)
        
        stat_tests <- stat_tests %>%
            mutate(
                cluster_index = match(Cluster, cluster_levels),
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
                size = 5,
                tip.length = 0.01
            )
    }

    return(list(
        plot       = p,
        perc_df    = perc_df,
        summary_df = summary_df,
        stats      = stat_tests
    ))
}




create_plot_volcano_sc <- function(res1, g, l, label_points = TRUE, draw_vline = TRUE, 
                                   highlight_color_g = "red", highlight_color_l = "blue", 
                                   label_size = 3, max_overlaps = Inf, 
                                   label_distance = 0.5, show_gene_counts_on_plot = FALSE, 
                                   draw_cline = TRUE, p_value_column = "padj",
                                   segment_line_thickness = 0.2, 
                                   min_segment_length_repel = 0.1,
                                   # --- NEW PARAMETERS ---
                                   label_x_nudge = 1.5,      # Distance beyond the x-axis limits
                                   right_margin_size = 120) { # Space in pixels/pts for labels
    
    g <- as.character(g)
    l <- as.character(l)
    
    # Check if 'g' and 'l' are in the row names
    for (i in c(g, l)) {
        if (!(i %in% rownames(res1))) print(paste("Row name", i, "not found"))
    }
    
    if (!(p_value_column %in% colnames(res1))) {
        stop(paste("Column '", p_value_column, "' not found", sep=""))
    }
    
    # Identify labels and create subset for labeling
    res1$label_text <- ifelse((rownames(res1) %in% g | rownames(res1) %in% l) & !grepl("Rik", rownames(res1)), rownames(res1), "")
    label_df <- res1[res1$label_text != "", ]
    
    # Axis limits
    x_range <- range(res1$log2FoldChange, na.rm = TRUE)
    x_lim <- c(x_range[1] - 0.5, x_range[2] + 0.5)
    
    res1$log10_modified <- ifelse(log10(res1[[p_value_column]]) < -60, -60, log10(res1[[p_value_column]]))
    y_range <- range(res1$log10_modified, na.rm = TRUE)
    y_lim <- c(y_range[1], y_range[2] + 0.5)
    
    # Data subsets for highlighting points
    data_g <- res1[rownames(res1) %in% g, ]
    data_l <- res1[rownames(res1) %in% l, ]
    
    # Create the plot
    p <- ggplot(res1, aes(x = log2FoldChange, y = log10_modified)) +
        geom_point(size = 1, color = "lightgrey") +
        geom_point(data = data_g, color = highlight_color_g) +
        geom_point(data = data_l, color = highlight_color_l) +
        xlab("Log2FoldChange") +
        ylab(paste0("log10(", p_value_column, ")")) + 
        theme_bw() +
        theme(
            legend.position = "none",
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_blank(),
            axis.line = element_line(color = "black"),
            axis.ticks = element_line(color = "black"),
            axis.text = element_text(color = "black"),
            # Dynamic margin based on parameter
            plot.margin = margin(t = 10, r = right_margin_size, b = 10, l = 10) 
        ) +
        coord_cartesian(xlim = x_lim, ylim = y_lim, clip = "off")
    
    if (draw_vline) p <- p + geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "blue")
    if (draw_cline) p <- p + geom_vline(xintercept = 0, linetype = "dashed", color = "blue")
    
    # Labels with adjustable X-positioning
    if (label_points && nrow(label_df) > 0) {
        
        # Logic: If log2FC is positive, nudge right. If negative, nudge left.
        # Use the label_x_nudge parameter to define the "shelf" distance.
        label_df$target_x <- ifelse(label_df$log2FoldChange > 0, 
                                    x_lim[2] + label_x_nudge, 
                                    x_lim[1] - label_x_nudge)
        
        p <- p + geom_text_repel(
            data = label_df,
            aes(label = label_text),
            size = label_size,
            color = "black",
            max.overlaps = max_overlaps,
            segment.size = segment_line_thickness,
            min.segment.length = unit(min_segment_length_repel, "lines"),
            
            # --- POSITIONAL CONTROL ---
            direction = "y",                      # Spread labels vertically
            nudge_x = label_df$target_x - label_df$log2FoldChange,
            hjust = ifelse(label_df$log2FoldChange > 0, 0, 1) # Align text away from center
        )
    }
    
    # Gene counts logic
    if (show_gene_counts_on_plot) {
        up_count <- sum(res1$log2FoldChange > 0 & rownames(res1) %in% g, na.rm = TRUE)
        down_count <- if(length(l) > 0) sum(res1$log2FoldChange < 0 & rownames(res1) %in% l, na.rm = TRUE) else sum(res1$log2FoldChange < 0 & rownames(res1) %in% g, na.rm = TRUE)
        
        p <- p + annotate("text", x = x_lim[1], y = y_lim[2], label = down_count, hjust = 0, vjust = 1, size = 4, color = "blue") +
            annotate("text", x = x_lim[2], y = y_lim[2], label = up_count, hjust = 1, vjust = 1, size = 4, color = "red")
    }
    
    return(p)
}

