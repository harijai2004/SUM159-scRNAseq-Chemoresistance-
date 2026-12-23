# GSE266351 | Targeted scRNA-seq of chemoresistant SUM159 cells
# Reconstructed from the authors' supplied R workflow; see README.md.
# Usage: Rscript GSE266351_final_analysis.R [data_dir] [output_dir]
# Optional: set GSE266351_FEATURE_MODE=shared for a shared-feature sensitivity run.
# Run in a clean R session; no package installation is performed here.

options(stringsAsFactors = FALSE, timeout = 600)
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else Sys.getenv("GSE266351_DATA", "data/GSE266351")
output_root <- if (length(args) >= 2) args[2] else Sys.getenv("GSE266351_OUTPUT", "results")
feature_mode <- Sys.getenv("GSE266351_FEATURE_MODE", "original")
stopifnot(feature_mode %in% c("original", "shared"))
out <- file.path(output_root, feature_mode)
cran <- c("Seurat", "SeuratObject", "Matrix", "dplyr", "ggplot2", "patchwork",
          "pheatmap", "ggrepel", "igraph", "ggraph", "tidygraph", "scales")
bioc <- c("clusterProfiler", "org.Hs.eg.db")
packages <- c(cran, bioc)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing or unloadable packages: ", paste(missing, collapse = ", "),
                          ". See install_dependencies.R.")
if (packageVersion("Seurat") < "5.0.0") stop("Seurat v5 is required.")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
options(Seurat.object.assay.version = "v5")
set.seed(42)
dirs <- setNames(file.path(out, c("01_QC", "02_UMAP_Clusters", "03_Resistance_Expression",
  "04_Differential_Expression", "05_GO_BP", "06_Correlation_Regression",
  "07_Network", "08_Objects")), c("qc", "umap", "expr", "de", "go", "cor", "net", "rds"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
write.csv(data.frame(package = packages,
  version = vapply(packages, function(x) as.character(packageVersion(x)), character(1))),
  file.path(out, "package_versions.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_start.txt"))

csv <- function(x, folder, name, row.names = FALSE) {
  write.csv(x, file.path(folder, paste0(name, ".csv")), row.names = row.names)
}
save_plot <- function(p, folder, name, width = 6, height = 6) {
  ggsave(file.path(folder, paste0(name, ".png")), p, width = width, height = height,
         units = "in", dpi = 600, bg = "white")
  ggsave(file.path(folder, paste0(name, ".pdf")), p, width = width, height = height,
         units = "in", bg = "white")
}
square_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1, plot.title = element_text(hjust = .5, face = "bold"),
        legend.title = element_blank())
group_order <- c("2D_Naive", "2D_Doxorubicin", "2D_Paclitaxel",
                 "3D_Naive", "3D_Doxorubicin", "3D_Paclitaxel")
drug_colors <- c(Naive = "#555555", Doxorubicin = "#C8343D", Paclitaxel = "#286CB0")
group_colors <- setNames(c("#999999", "#D64C4C", "#4079B7", "#555555", "#8C1825", "#12487E"),
                         group_order)

# 2.4. Data acquisition and preprocessing ---------------------------------
# Explicit manifest: prevents analysis output folders from being imported as samples.
# Alphabetical sample order matches the supplied script.
manifest <- data.frame(
  sample = c("doxorubicin_attached", "doxorubicin_spheroid",
             "paclitaxel_attached", "paclitaxel_spheroid",
             "parental_attached", "parental_spheroid"),
  drug = c("Doxorubicin", "Doxorubicin", "Paclitaxel", "Paclitaxel", "Naive", "Naive"),
  culture = rep(c("2D", "3D"), 3),
  GSM = rep(c("GSM8245469", "GSM8245470"), 3),
  SampleTag = c(3, 8, 2, 6, 1, 4),
  previous_cells = c(7032, 3776, 5896, 3751, 5305, 4362))
manifest$group <- paste(manifest$culture, manifest$drug, sep = "_")
csv(manifest, dirs["qc"], "Sample_manifest")
files_10x <- c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
has_files <- function(s) all(file.exists(file.path(data_dir, s, files_10x)))
if (!all(vapply(manifest$sample, has_files, logical(1)))) {
  archive <- file.path(data_dir, "GSE266351_RAW.tar")
  if (!file.exists(archive)) {
    url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266351/suppl/GSE266351_RAW.tar"
    message("Downloading GEO supplementary count matrices.")
    status <- download.file(url, archive, mode = "wb")
    if (status != 0) stop("GEO download failed; download GSE266351_RAW.tar manually.")
  }
  extracted <- file.path(data_dir, "GEO_extracted")
  dir.create(extracted, showWarnings = FALSE)
  untar(archive, exdir = extracted)
  sources <- list.files(extracted, full.names = TRUE, recursive = TRUE)
  for (i in seq_len(nrow(manifest))) {
    s <- manifest$sample[i]
    dir.create(file.path(data_dir, s), showWarnings = FALSE)
    for (f in files_10x) {
      dest <- file.path(data_dir, s, f)
      if (file.exists(dest)) next
      source_name <- paste(manifest$GSM[i], s, f, sep = "_")
      src <- sources[basename(sources) == source_name]
      if (length(src) != 1L) stop("Missing or ambiguous archive member: ", source_name)
      if (!file.copy(src, dest)) stop("Unable to copy ", source_name)
    }
  }
}
stopifnot(all(vapply(manifest$sample, has_files, logical(1))))
input_paths <- unlist(lapply(manifest$sample, function(s) file.path(data_dir, s, files_10x)))
csv(data.frame(file = file.path(rep(manifest$sample, each = 3), files_10x),
               md5 = unname(tools::md5sum(input_paths))), dirs["qc"], "Input_checksums")

seurat_list <- list()
raw_features <- list()
qc_rows <- list()
for (i in seq_len(nrow(manifest))) {
  si <- manifest[i, ]
  s <- si$sample
  message("Reading: ", s)
  counts <- Read10X(data.dir = file.path(data_dir, s), gene.column = 2, unique.features = TRUE)
  if (is.list(counts)) {
    if (!"Gene Expression" %in% names(counts)) stop("Gene Expression matrix missing: ", s)
    counts <- counts[["Gene Expression"]]
  }
  counts <- methods::as(counts, "dgCMatrix")
  stopifnot(!is.null(rownames(counts)), !is.null(colnames(counts)))
  rownames(counts) <- make.unique(gsub("_", "-", rownames(counts)))
  colnames(counts) <- make.unique(paste0(s, "_", colnames(counts)))
  raw_features[[s]] <- rownames(counts)
  obj <- CreateSeuratObject(counts, project = s, min.cells = 1, min.features = 0)
  obj$sample <- s
  obj$drug2 <- si$drug
  obj$culture2 <- si$culture
  obj$group2 <- si$group
  obj$GSM <- si$GSM
  obj$SampleTag <- si$SampleTag
  mt <- grep("^MT-|^mt-", rownames(obj), value = TRUE)
  obj[["percent.mt"]] <- if (length(mt)) PercentageFeatureSet(obj, features = mt) else rep(NA_real_, ncol(obj))
  qc_rows[[s]] <- data.frame(sample = s, input_features = nrow(counts), input_cells = ncol(counts),
    features_after_min_cells = nrow(obj), mitochondrial_features = length(mt))
  seurat_list[[s]] <- obj
}
all_raw_genes <- sort(unique(unlist(raw_features, use.names = FALSE)))
common_raw_genes <- Reduce(intersect, raw_features)
presence <- sapply(raw_features, function(x) all_raw_genes %in% x)
csv(data.frame(gene = all_raw_genes, presence, check.names = FALSE), dirs["qc"], "Raw_feature_presence")
csv(data.frame(gene = common_raw_genes), dirs["qc"], "Common_raw_features")
if (length(common_raw_genes) != length(all_raw_genes))
  warning("Raw feature lists vary. See Raw_feature_presence.csv. Missing rows are not necessarily biological zeros.")
combined <- merge(seurat_list[[1]], y = seurat_list[-1], project = "GSE266351_targeted_scRNAseq")
combined$group2 <- factor(combined$group2, levels = group_order)
combined$drug2 <- factor(combined$drug2, levels = names(drug_colors))
combined$culture2 <- factor(combined$culture2, levels = c("2D", "3D"))
stopifnot(!anyNA(combined$group2), !anyDuplicated(colnames(combined)))
qc_features <- c("nFeature_RNA", "nCount_RNA")
if (all(is.finite(combined$percent.mt))) qc_features <- c(qc_features, "percent.mt")
qc_plot <- function(obj) {
  VlnPlot(obj, features = qc_features, group.by = "group2", pt.size = 0,
          ncol = length(qc_features)) & theme_classic() &
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
# Count and gene QC exactly as in the original script; MT is recorded, not filtered.
save_plot(qc_plot(combined), dirs["qc"], "QC_before_filtering", 12, 5)
combined <- subset(combined, subset = nFeature_RNA > 5 & nCount_RNA > 10)
qc <- do.call(rbind, qc_rows)
qc$retained_cells <- as.integer(table(combined$sample)[qc$sample])
qc$removed_cells <- qc$input_cells - qc$retained_cells
qc$previous_cells <- manifest$previous_cells[match(qc$sample, manifest$sample)]
csv(qc, dirs["qc"], "QC_sample_counts")
if (anyNA(qc$retained_cells) || any(qc$retained_cells == 0)) stop("At least one group is empty after QC.")
save_plot(qc_plot(combined), dirs["qc"], "QC_after_filtering", 12, 5)
if (any(qc$retained_cells != qc$previous_cells) || nrow(combined) != 373)
  warning("Current cell/feature counts differ from previous run. Review input checksums and QC.")
combined <- NormalizeData(combined, normalization.method = "LogNormalize", scale.factor = 10000)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 331)
combined <- ScaleData(combined)
csv(data.frame(gene = VariableFeatures(combined)), dirs["qc"], "Variable_features")
rm(seurat_list, counts, obj)
invisible(gc())

# 2.5. Dimensionality reduction, clustering, and markers ---------------------
combined <- RunPCA(combined, npcs = 30, seed.use = 42)
save_plot(ElbowPlot(combined, ndims = 30) + theme_classic(), dirs["umap"], "PCA_elbow", 6, 4)
combined <- FindNeighbors(combined, dims = 1:15)
combined <- FindClusters(combined, resolution = .3, algorithm = 1, random.seed = 0)
combined <- RunUMAP(combined, dims = 1:15, seed.use = 42)
# Consolidate the RNA layers; this is not integration or batch correction.
combined <- JoinLayers(combined, assay = "RNA")
DefaultAssay(combined) <- "RNA"
Idents(combined) <- "seurat_clusters"
cluster_levels <- levels(Idents(combined))
cluster_colors <- setNames(scales::hue_pal()(length(cluster_levels)), cluster_levels)
umap <- Embeddings(combined, "umap")
xr <- range(umap[, 1]); yr <- range(umap[, 2])
plot_umap <- function(obj, by, title, colors = NULL, labels = FALSE) {
  DimPlot(obj, reduction = "umap", group.by = by, cols = colors, pt.size = .15,
          label = labels, repel = labels, raster = FALSE) +
    square_theme + labs(title = title, x = "UMAP 1", y = "UMAP 2") + xlim(xr) + ylim(yr)
}
save_plot(plot_umap(combined, "group2", "Six populations", group_colors),
          dirs["umap"], "UMAP_All_Samples", 7.5, 6)
save_plot(plot_umap(combined, "drug2", "Resistance phenotype", drug_colors),
          dirs["umap"], "UMAP_Drug_Groups")
save_plot(plot_umap(combined, "culture2", "2D versus 3D", c("2D" = "#2166AC", "3D" = "#B2182B")),
          dirs["umap"], "UMAP_2D_vs_3D")
save_plot(plot_umap(combined, "seurat_clusters", "Clusters", cluster_colors, TRUE),
          dirs["umap"], "UMAP_Clusters")
for (g in c("2D", "3D")) {
  obj <- subset(combined, cells = colnames(combined)[combined$culture2 == g])
  save_plot(plot_umap(obj, "drug2", paste(g, "populations"), drug_colors),
            dirs["umap"], paste0("UMAP_", g, "_Drug_Comparison"))
}
for (by in c("drug2", "culture2")) {
  colors <- if (by == "drug2") drug_colors else c("2D" = "#2166AC", "3D" = "#B2182B")
  ps <- lapply(levels(combined[[by, drop = TRUE]]), function(g) {
    obj <- subset(combined, cells = colnames(combined)[combined[[by, drop = TRUE]] == g])
    plot_umap(obj, by, g, colors) + NoLegend()
  })
  save_plot(wrap_plots(ps, ncol = length(ps)), dirs["umap"],
            paste0("UMAP_Split_", by), 4.5 * length(ps), 4.5)
}
ps <- lapply(group_order, function(g) {
  obj <- subset(combined, cells = colnames(combined)[combined$group2 == g])
  plot_umap(obj, "seurat_clusters", g, cluster_colors) + NoLegend()
})
save_plot(wrap_plots(ps, ncol = 3), dirs["umap"], "UMAP_Six_Populations_Clusters", 12, 8)
ct <- table(combined$seurat_clusters, combined$group2)
csv(as.matrix(ct), dirs["umap"], "Cluster_counts", TRUE)
csv(as.matrix(prop.table(ct, 2)), dirs["umap"], "Cluster_proportions", TRUE)
csv(data.frame(cell = rownames(umap), umap, group = combined$group2,
               cluster = combined$seurat_clusters), dirs["umap"], "UMAP_coordinates")
cluster_markers <- FindAllMarkers(combined, assay = "RNA", test.use = "wilcox",
  only.pos = TRUE, min.pct = .05, logfc.threshold = .05, return.thresh = .01)
csv(cluster_markers, dirs["umap"], "Cluster_Marker_Genes")
if (nrow(cluster_markers)) {
  top5 <- cluster_markers |> dplyr::group_by(cluster) |>
    dplyr::slice_max(order_by = avg_log2FC, n = 5) |> dplyr::ungroup()
  csv(top5, dirs["umap"], "Top5_Marker_Genes_Per_Cluster")
  # Original overview showed up to 9 unique genes; also save each cluster's full top-five panel.
  markers <- unique(top5$gene)
  overview <- head(markers, 9)
  p <- FeaturePlot(combined, features = overview, ncol = 3, pt.size = .15,
                   cols = c("lightgrey", "red"), raster = FALSE) & square_theme
  save_plot(p, dirs["umap"], "UMAP_Top_Marker_Overview", 12, 4*ceiling(length(overview)/3))
  for (cl in unique(top5$cluster)) {
    genes <- unique(top5$gene[top5$cluster == cl])
    p <- FeaturePlot(combined, features = genes, ncol = 3, pt.size = .15,
                     cols = c("lightgrey", "red"), raster = FALSE) & square_theme
    save_plot(p, dirs["umap"], paste0("UMAP_Markers_Cluster_", cl), 12, 4*ceiling(length(genes)/3))
  }
}
saveRDS(combined, file.path(dirs["rds"], "GSE266351_clustered.rds"))

# 2.6. Resistance-associated gene expression and differential expression ----
# Use the exact 17 genes in the final uploaded script and manuscript.
panel <- c("ABCB1", "ABCG2", "BAX", "BCL2", "BCL2L11", "CASP3", "ATM", "BRCA1",
           "EGFR", "AKT1", "VIM", "CD44", "EPCAM", "SOX2", "ACTA2", "MKI67", "MYC")
modules <- data.frame(Gene = panel, Category = c(rep("Drug efflux", 2), rep("Apoptosis", 4),
  rep("DNA repair", 2), rep("Survival signaling", 2), rep("EMT / stemness", 5),
  rep("Proliferation", 2)))
available_genes <- intersect(panel, rownames(combined))
if (length(available_genes) < 2) stop("Resistance gene panel could not be found.")
modules$Present <- modules$Gene %in% available_genes
modules$Present_in_all_raw_matrices <- modules$Gene %in% common_raw_genes
csv(modules, dirs["expr"], "Resistance_gene_panel")
if (length(available_genes) != length(panel)) warning("Not all 17 manuscript genes are present.")
csv(data.frame(Gene = available_genes), dirs["expr"], "Available_Resistance_Genes")
Idents(combined) <- "group2"
p <- DotPlot(combined, features = available_genes, group.by = "group2") +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                        name = "Scaled mean expression") +
  scale_y_discrete(limits = rev(group_order)) + RotatedAxis() + theme_classic() +
  labs(title = "Resistance-associated genes", x = NULL, y = NULL)
save_plot(p, dirs["expr"], "DotPlot_Resistance_Genes_Ordered", 14, 7)
# Explicitly scale all panel genes for the heatmap only; do not rerun PCA/clustering.
heat_obj <- ScaleData(combined, features = available_genes, verbose = FALSE)
p <- DoHeatmap(heat_obj, features = available_genes, group.by = "group2", raster = TRUE,
               group.colors = group_colors) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Resistance-associated expression across cells")
save_plot(p, dirs["expr"], "Heatmap_Resistance_Genes_Ordered", 12, 10)
rm(heat_obj)
p <- FeaturePlot(combined, features = available_genes, ncol = 4, pt.size = .12,
                 cols = c("lightgrey", "red"), raster = FALSE) & square_theme
save_plot(p, dirs["expr"], "FeaturePlot_All_Resistance_Genes", 16, 4*ceiling(length(available_genes)/4))
p <- VlnPlot(combined, features = available_genes, group.by = "group2", pt.size = 0,
             cols = group_colors, ncol = 4) & theme_classic() &
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_plot(p, dirs["expr"], "ViolinPlot_All_Resistance_Genes", 16, 3.4*ceiling(length(available_genes)/4))

# AverageExpression back-transforms log-normalized RNA values before averaging.
group_means <- function(genes) {
  m <- as.matrix(AverageExpression(combined, assays = "RNA", features = genes,
                    group.by = "group2", layer = "data", verbose = FALSE)$RNA)
  colnames(m) <- gsub("-", "_", sub("^[gX](?=[23]D)", "", colnames(m), perl = TRUE))
  stopifnot(all(group_order %in% colnames(m)))
  m[intersect(genes, rownames(m)), group_order, drop = FALSE]
}
avg_expr <- group_means(available_genes)
csv(avg_expr, dirs["expr"], "AverageExpression_Resistance_Genes_By_Group", TRUE)
avg_z <- t(scale(t(avg_expr)))
avg_z[!is.finite(avg_z)] <- 0
csv(avg_z, dirs["expr"], "Scaled_AverageExpression_Resistance_Genes_By_Group", TRUE)
heat <- pheatmap::pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  breaks = seq(-max(1, abs(avg_z)), max(1, abs(avg_z)), length.out = 101),
  main = "Relative mean expression (gene-wise z-score)", angle_col = 45, silent = TRUE)
save_plot(heat$gtable, dirs["expr"], "Heatmap_AverageExpression_Resistance_Genes", 8, 8)

comparison_list <- list(
  DE_2D_Doxorubicin_vs_Naive = c("2D_Doxorubicin", "2D_Naive"),
  DE_2D_Paclitaxel_vs_Naive = c("2D_Paclitaxel", "2D_Naive"),
  DE_2D_Doxorubicin_vs_Paclitaxel = c("2D_Doxorubicin", "2D_Paclitaxel"),
  DE_3D_Doxorubicin_vs_Naive = c("3D_Doxorubicin", "3D_Naive"),
  DE_3D_Paclitaxel_vs_Naive = c("3D_Paclitaxel", "3D_Naive"),
  DE_3D_Doxorubicin_vs_Paclitaxel = c("3D_Doxorubicin", "3D_Paclitaxel"),
  DE_2D_vs_3D_Naive = c("2D_Naive", "3D_Naive"),
  DE_2D_vs_3D_Doxorubicin = c("2D_Doxorubicin", "3D_Doxorubicin"),
  DE_2D_vs_3D_Paclitaxel = c("2D_Paclitaxel", "3D_Paclitaxel"))
csv(data.frame(comparison = names(comparison_list),
  ident1 = vapply(comparison_list, "[", character(1), 1),
  ident2 = vapply(comparison_list, "[", character(1), 2)), dirs["de"], "Comparisons")
sample_by_group <- setNames(manifest$sample, manifest$group)
shared_pair <- function(pair) {
  intersect(raw_features[[sample_by_group[[pair[1]]]]], raw_features[[sample_by_group[[pair[2]]]]])
}
empty_de <- function() data.frame(p_val = numeric(), avg_log2FC = numeric(),
                                 pct.1 = numeric(), pct.2 = numeric(), p_val_adj = numeric())
run_de <- function(nm, pair, genes, min_pct, label) {
  if (length(genes)) {
    de <- FindMarkers(combined, assay = "RNA", ident.1 = pair[1], ident.2 = pair[2],
      features = genes, test.use = "wilcox", min.pct = min_pct, logfc.threshold = 0)
    if (!nrow(de)) de <- empty_de()
  } else de <- empty_de()
  de$gene <- rownames(de)
  de$comparison <- rep(nm, nrow(de))
  de$ident1 <- rep(pair[1], nrow(de))
  de$ident2 <- rep(pair[2], nrow(de))
  # Preserve Seurat's Bonferroni p_val_adj; GO is BH adjusted separately.
  de$direction <- ifelse(is.na(de$p_val_adj), "Not tested",
    ifelse(de$p_val_adj < .05 & de$avg_log2FC > .1, "Up",
    ifelse(de$p_val_adj < .05 & de$avg_log2FC < -.1, "Down", "Other")))
  csv(de, dirs["de"], paste0(nm, "_", label))
  if (nrow(de)) {
    dd <- de[is.finite(de$p_val_adj) & is.finite(de$avg_log2FC), , drop = FALSE]
    dd$neglog10p <- -log10(pmax(dd$p_val_adj, .Machine$double.xmin))
    p <- ggplot(dd, aes(avg_log2FC, neglog10p, color = avg_log2FC)) +
      geom_point(size = 2.5, alpha = .8) +
      scale_color_gradient2(low = "blue", mid = "grey85", high = "red", midpoint = 0) +
      geom_hline(yintercept = -log10(.05), linetype = "dashed", color = "grey55") +
      theme_classic() + labs(title = gsub("_", " ", sub("^DE_", "", nm)),
      x = "Average log2 fold change", y = "-log10(Bonferroni-adjusted p)", color = "log2FC")
    if (label == "ResistanceGenes") p <- p + ggrepel::geom_text_repel(aes(label = gene),
      size = 3, max.overlaps = 30, seed = 42)
    save_plot(p, dirs["de"], paste0(nm, "_", label, "_Volcano"), 7, 6)
  }
  de
}
DE_resistance <- DE_all <- list()
for (nm in names(comparison_list)) {
  pair <- comparison_list[[nm]]
  message("DE: ", nm)
  eligible <- rownames(combined)
  if (feature_mode == "shared") eligible <- intersect(eligible, shared_pair(pair))
  csv(data.frame(gene = eligible), dirs["de"], paste0(nm, "_Eligible_features"))
  # These distinct thresholds match the uploaded script.
  DE_resistance[[nm]] <- run_de(nm, pair, intersect(eligible, available_genes), .01, "ResistanceGenes")
  DE_all[[nm]] <- run_de(nm, pair, eligible, .05, "AllGenes_DE")
}
all_resistance <- dplyr::bind_rows(DE_resistance)
all_de <- dplyr::bind_rows(DE_all)
csv(all_resistance, dirs["de"], "ALL_Comparisons_Resistance_Genes")
csv(all_de, dirs["de"], "ALL_Comparisons_AllGenes")
saveRDS(DE_resistance, file.path(dirs["rds"], "DE_resistance.rds"))
saveRDS(DE_all, file.path(dirs["rds"], "DE_all_genes.rds"))
if (nrow(all_resistance)) {
  all_resistance$comparison <- factor(all_resistance$comparison, levels = names(comparison_list))
  all_resistance$gene <- factor(all_resistance$gene, levels = available_genes)
  p <- ggplot(all_resistance, aes(gene, avg_log2FC, fill = avg_log2FC)) +
    geom_col() + facet_wrap(~ comparison, ncol = 3, scales = "free_y") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(size = 8)) + labs(title = "Resistance-gene fold changes")
  save_plot(p, dirs["de"], "Barplot_Log2FC_All_Resistance_Gene_Comparisons", 18, 12)
}

# 2.7. GO Biological Process enrichment --------------------------------------
# GO uses the full targeted-panel DE, not only the hand-selected 17 genes.
# Two separate backgrounds are produced:
#   historical_database: reproduces original enrichGO default background
#   tested_panel: recommended, comparison-specific mapped tested genes
# Both use BH and the original |log2FC| > 0.1 and DE p_val_adj < 0.05.
orgdb <- org.Hs.eg.db::org.Hs.eg.db
symbols <- unique(all_de$gene[!is.na(all_de$gene)])
mapping <- if (length(symbols)) suppressMessages(clusterProfiler::bitr(symbols,
  fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb)) else
  data.frame(SYMBOL = character(), ENTREZID = character())
csv(mapping, dirs["go"], "Symbol_to_Entrez")
csv(data.frame(gene = setdiff(symbols, mapping$SYMBOL)), dirs["go"], "Unmapped_symbols")
map_ids <- function(genes) unique(as.character(mapping$ENTREZID[mapping$SYMBOL %in% genes &
                                                               !is.na(mapping$ENTREZID)]))
go_results <- list()
go_status <- list()
for (nm in names(DE_all)) {
  de <- DE_all[[nm]]
  tested <- de[is.finite(de$p_val) & is.finite(de$avg_log2FC), , drop = FALSE]
  bg <- map_ids(tested$gene)
  sig <- tested[!is.na(tested$p_val_adj) & tested$p_val_adj < .05 &
                    abs(tested$avg_log2FC) > .1, , drop = FALSE]
  sets <- list(All = sig$gene, Upregulated = sig$gene[sig$avg_log2FC > .1],
               Downregulated = sig$gene[sig$avg_log2FC < -.1])
  csv(data.frame(ENTREZID = bg), dirs["go"], paste0(nm, "_Tested_panel_background"))
  for (direction in names(sets)) {
    genes <- unique(sets[[direction]])
    ids <- map_ids(genes)
    csv(data.frame(gene = genes), dirs["go"], paste0(nm, "_", direction, "_Genes"))
    for (bgmode in c("historical_database", "tested_panel")) {
      folder <- file.path(dirs["go"], bgmode)
      dir.create(folder, showWarnings = FALSE)
      key <- paste(nm, direction, sep = "_")
      ego <- NULL
      status <- "too_few_mapped_genes"
      if (length(ids) >= 3L && length(bg) >= 3L) {
        opts <- list(gene = ids, OrgDb = orgdb, keyType = "ENTREZID", ont = "BP",
          pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500, readable = TRUE,
          pvalueCutoff = if (bgmode == "historical_database") .05 else 1,
          qvalueCutoff = if (bgmode == "historical_database") .2 else 1)
        if (bgmode == "tested_panel") opts$universe <- bg
        status <- "no_annotated_terms"
        ego <- tryCatch(do.call(clusterProfiler::enrichGO, opts), error = function(e) {
          status <<- paste("ERROR:", conditionMessage(e))
          warning(key, " ", bgmode, ": ", conditionMessage(e))
          NULL
        })
        if (!is.null(ego)) status <- "completed"
      }
      tab <- if (is.null(ego)) data.frame(ID = character(), Description = character(),
               GeneRatio = character(), p.adjust = numeric(), Count = integer()) else as.data.frame(ego)
      if (!"p.adjust" %in% names(tab)) tab$p.adjust <- numeric(nrow(tab))
      significant <- tab[!is.na(tab$p.adjust) & tab$p.adjust < .05, , drop = FALSE]
      csv(tab, folder, paste0(key, "_GO_BP_terms"))
      csv(significant, folder, paste0(key, "_GO_BP_significant"))
      if (nrow(significant)) {
        top <- head(significant[order(significant$p.adjust, -significant$Count), , drop = FALSE], 15)
        top$ratio <- vapply(strsplit(as.character(top$GeneRatio), "/", fixed = TRUE),
                           function(x) as.numeric(x[1])/as.numeric(x[2]), numeric(1))
        top$term <- factor(top$Description, levels = rev(unique(top$Description)))
        p <- ggplot(top, aes(ratio, term, size = Count, color = p.adjust)) +
          geom_point() + scale_color_gradient(low = "red", high = "blue", name = "BH-adjusted p") +
          scale_y_discrete(labels = function(x) vapply(x, function(y)
            paste(strwrap(y, 45), collapse = "\n"), character(1))) +
          theme_classic() + labs(x = "Gene ratio", y = NULL, title = paste(key, "GO BP"),
                               subtitle = bgmode)
        save_plot(p, folder, paste0(key, "_GO_BP_Dotplot"), 10, max(5, .4*nrow(top)+2))
      }
      result_key <- paste(bgmode, key, sep = "__")
      go_results[result_key] <- list(ego)
      go_status[[result_key]] <- data.frame(comparison = nm, direction = direction,
        background = bgmode, input_genes = length(genes), mapped_genes = length(ids),
        mapped_tested_genes = length(bg), significant_terms = nrow(significant), status = status)
    }
  }
}
csv(dplyr::bind_rows(go_status), dirs["go"], "GO_status_summary")
saveRDS(go_results, file.path(dirs["rds"], "GO_BP_results.rds"))

# 2.8. Correlation, linear regression, and co-expression networks ------------
corr_heatmap <- function(mat, name, title) {
  csv(mat, dirs["cor"], name, TRUE)
  if (any(!is.finite(mat)) || ncol(mat) < 2L) {
    warning("Correlation heatmap unavailable (constant expression or insufficient genes): ", name)
    return(invisible(NULL))
  }
  p <- pheatmap::pheatmap(mat, color = colorRampPalette(c("blue", "white", "red"))(100),
    breaks = seq(-1, 1, length.out = 101), display_numbers = TRUE, number_format = "%.2f",
    clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
    clustering_method = "complete", main = title, angle_col = 45, silent = TRUE)
  save_plot(p$gtable, dirs["cor"], paste0(name, "_Heatmap"), 8, 8)
}
cor_genes <- available_genes
if (feature_mode == "shared") cor_genes <- intersect(cor_genes, common_raw_genes)
if (length(cor_genes) < 2L) stop("Fewer than two shared resistance genes.")
avg_cor <- avg_expr[cor_genes, , drop = FALSE]
cor_matrix <- cor(avg_cor, method = "pearson")
corr_heatmap(cor_matrix, "CorrelationMatrix_GroupComparisons",
             "Pearson correlation of resistance-gene mean expression")
for (direction in c("Up", "Down")) {
  genes <- unique(all_de$gene[!is.na(all_de$direction) & all_de$direction == direction])
  genes <- intersect(genes, rownames(combined))
  if (feature_mode == "shared") genes <- intersect(genes, common_raw_genes)
  csv(data.frame(gene = genes), dirs["cor"], paste0(direction, "_DE_gene_union"))
  # This is an expression-profile correlation over a union; a gene can change
  # direction between contrasts. It is not a test of concordant regulation.
  if (length(genes) >= 2L) {
    m <- group_means(genes)
    corr_heatmap(cor(m, method = "pearson"), paste0("Correlation_", direction, "_DE_Genes"),
                 paste(direction, "DE gene union: expression-profile correlation"))
  }
}
# Exactly the four naive-versus-resistant regressions in the supplied script.
regression_pairs <- list(
  "2D_Naive_vs_2D_Doxorubicin" = c("2D_Naive", "2D_Doxorubicin"),
  "2D_Naive_vs_2D_Paclitaxel" = c("2D_Naive", "2D_Paclitaxel"),
  "3D_Naive_vs_3D_Doxorubicin" = c("3D_Naive", "3D_Doxorubicin"),
  "3D_Naive_vs_3D_Paclitaxel" = c("3D_Naive", "3D_Paclitaxel"))
reg_stats <- list()
for (nm in names(regression_pairs)) {
  pair <- regression_pairs[[nm]]
  genes <- available_genes
  if (feature_mode == "shared") genes <- intersect(genes, shared_pair(pair))
  dd <- data.frame(Gene = genes, Group1 = avg_expr[genes, pair[1]], Group2 = avg_expr[genes, pair[2]])
  if (nrow(dd) < 3L || sd(dd$Group1) == 0 || sd(dd$Group2) == 0) next
  fit <- lm(Group2 ~ Group1, data = dd)
  r <- cor(dd$Group1, dd$Group2, method = "pearson")
  r2 <- summary(fit)$r.squared
  reg_stats[[nm]] <- data.frame(comparison = nm, genes = nrow(dd), Pearson_r = r,
     R_squared = r2, slope = unname(coef(fit)[2]), intercept = unname(coef(fit)[1]))
  csv(dd, dirs["cor"], paste0(nm, "_Regression_points"))
  p <- ggplot(dd, aes(Group1, Group2)) + geom_point(color = "red", size = 4, alpha = .85) +
    geom_smooth(method = "lm", formula = y ~ x, color = "black", se = TRUE) +
    ggrepel::geom_text_repel(aes(label = Gene), size = 4, max.overlaps = 50, seed = 42) +
    square_theme + labs(title = gsub("_", " ", nm),
      subtitle = sprintf("Pearson r = %.3f; R^2 = %.3f; n = %d genes", r, r2, nrow(dd)),
      x = paste(pair[1], "mean normalized expression"), y = paste(pair[2], "mean normalized expression"))
  save_plot(p, dirs["cor"], paste0(nm, "_Regression"), 7, 7)
}
csv(dplyr::bind_rows(reg_stats), dirs["cor"], "Regression_summary")
# Network: original pooled-cell Pearson correlation and inclusive |r| >= 0.25.
expr <- as.matrix(GetAssayData(combined, assay = "RNA", layer = "data")[cor_genes, , drop = FALSE])
sd_gene <- apply(expr, 1, sd)
variable <- is.finite(sd_gene) & sd_gene > 0
# Retain constant genes as isolated nodes, but do not create undefined edges.
gene_cor <- suppressWarnings(cor(t(expr), method = "pearson"))
csv(gene_cor, dirs["net"], "Gene_Gene_Correlation_ResistanceGenes", TRUE)
edge_idx <- which(upper.tri(gene_cor) & is.finite(gene_cor) & abs(gene_cor) >= .25, arr.ind = TRUE)
edge_df <- data.frame(Gene1 = rownames(gene_cor)[edge_idx[, 1]],
  Gene2 = colnames(gene_cor)[edge_idx[, 2]], Correlation = gene_cor[edge_idx])
edge_df$Interaction <- ifelse(edge_df$Correlation > 0, "Positive", "Negative")
node_df <- modules[match(cor_genes, modules$Gene), c("Gene", "Category")]
node_df$Variable_expression <- variable[match(node_df$Gene, names(variable))]
network_graph <- igraph::graph_from_data_frame(edge_df, vertices = node_df, directed = FALSE)
hub_table <- data.frame(Gene = igraph::V(network_graph)$name,
  Degree = as.numeric(igraph::degree(network_graph)))
hub_table <- hub_table[order(-hub_table$Degree, hub_table$Gene), , drop = FALSE]
csv(edge_df, dirs["net"], "Network_Edges_ResistanceGenes")
csv(node_df, dirs["net"], "Network_Nodes_ResistanceGenes")
csv(hub_table, dirs["net"], "Network_HubGenes_ResistanceGenes")
igraph::write_graph(network_graph, file.path(dirs["net"], "Resistance_network.graphml"), format = "graphml")
set.seed(42)
p <- ggraph::ggraph(tidygraph::as_tbl_graph(network_graph), layout = if (nrow(edge_df)) "fr" else "circle")
if (nrow(edge_df)) {
  p <- p + ggraph::geom_edge_link(aes(width = abs(Correlation), linetype = Interaction,
                                  color = Interaction), alpha = .7) +
    ggraph::scale_edge_width(range = c(.3, 2.5)) +
    ggraph::scale_edge_color_manual(values = c(Positive = "red", Negative = "blue"))
}
p <- p + ggraph::geom_node_point(aes(color = Category), size = 6) +
  ggraph::geom_node_text(aes(label = name), repel = TRUE, size = 4, fontface = "bold") +
  theme_void() + labs(title = "Resistance gene co-expression network",
    subtitle = "Pooled cell-wise Pearson correlations; |r| >= 0.25", color = "Module")
save_plot(p, dirs["net"], "Network_ResistanceGene_Correlation", 9, 7)
p <- ggplot(hub_table, aes(reorder(Gene, Degree), Degree)) + geom_col() +
  coord_flip() + theme_classic() + labs(title = "Hub genes by network degree", x = "Gene", y = "Degree")
save_plot(p, dirs["net"], "HubGenes_ResistanceNetwork", 7, 5)

# 2.9. Statistical reporting and reproducibility ----------------------------
Idents(combined) <- "seurat_clusters"
saveRDS(combined, file.path(dirs["rds"], "GSE266351_final_resistance_gene_analysis.rds"))
saveRDS(list(manifest = manifest, raw_features = raw_features, comparisons = comparison_list,
             available_genes = available_genes, avg_expr = avg_expr, cor_matrix = cor_matrix,
             feature_mode = feature_mode), file.path(dirs["rds"], "Analysis_metadata.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines(c("GSE266351: targeted BD Rhapsody Onco-BC panel; SUM159",
  paste("Feature mode:", feature_mode), paste("R:", R.version.string),
  paste("Seurat:", packageVersion("Seurat")),
  paste("Cells:", ncol(combined)), paste("Features:", nrow(combined)),
  paste("Variable features:", length(VariableFeatures(combined))),
  paste("Clusters:", length(unique(combined$seurat_clusters))),
  "No biological replicates are provided: cell-level tests are exploratory.",
  "DE and cluster markers: Seurat Bonferroni p_val_adj; GO: BH p.adjust.",
  "GO: historical database and comparison-specific tested-panel backgrounds reported separately.",
  "JoinLayers is layer consolidation, not biological batch correction.",
  "Co-expression correlations are associations, not causal regulatory relationships."),
  file.path(out, "Analysis_summary.txt"))
message("Finished. Output: ", normalizePath(out))
