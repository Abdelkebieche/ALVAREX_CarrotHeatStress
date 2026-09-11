############################################################
## 01_load_and_prepare_data_P1_merged.R
## Single DGEList with ROBILA + PRESTO
## Cell-means model: ~ 0 + GenoTemp (+ Block)
##
## One dispersion estimate on all samples → more robust
## One logCPM matrix → comparable heatmaps
## Contrasts extracted in script 03
############################################################

source("00_config.R")
source("01_helpers.R")

##############################
## 1) Packages
##############################
load_pkgs(c("edgeR", "limma"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("dplyr", "tibble", "ggplot2", "svglite", "matrixStats", "pheatmap"),
          install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)

##############################
## 2) Import
##############################
stopifnot(file.exists(counts_file), file.exists(meta_file))
count_mat <- read_featurecounts_matrix(counts_file)

meta <- utils::read.csv(meta_file, sep = ";", stringsAsFactors = FALSE) |>
  dplyr::mutate(
    Sample        = sprintf("%04d", as.integer(as.character(Sample))),
    Genotype      = trimws(Genotype),
    Sampling_time = trimws(Sampling_time),
    Block         = trimws(Block),
    Temperature   = normalize_temperature(Temperature),
    Treatment     = normalize_treatment(Treatment)
  ) |>
  dplyr::mutate(
    Genotype      = factor(Genotype, levels = c("ROBILA", "PRESTO")),
    Sampling_time = factor(Sampling_time),
    Block         = factor(Block),
    Temperature   = factor(Temperature, levels = c("T0", "T1", "T2")),
    Treatment     = factor(Treatment, levels = c("EAU", "SDP"))
  ) |>
  dplyr::filter(Sampling_time == SAMPLING_TIME_CHOSEN) |>
  droplevels()

if (nrow(meta) == 0) stop("No samples for Sampling_time = ", SAMPLING_TIME_CHOSEN)

##############################
## 3) Align counts ↔ metadata
##############################
common <- intersect(meta$Sample, colnames(count_mat))
if (length(common) == 0) stop("No sample overlap")
if (length(common) < nrow(meta))
  warning(nrow(meta) - length(common), " samples missing from counts")

meta <- meta |> dplyr::filter(Sample %in% common) |>
  dplyr::arrange(match(Sample, colnames(count_mat)))
count_px <- count_mat[, meta$Sample, drop = FALSE]
stopifnot(all(colnames(count_px) == meta$Sample))

cat("✓ Data loaded:", SAMPLING_TIME_CHOSEN,
    "—", nrow(meta), "samples,", nrow(count_px), "genes\n")
cat("  Samples per Genotype × Temperature:\n")
print(table(meta$Genotype, meta$Temperature))

##############################
## 4) Cell-means group factor
##############################
meta$GenoTemp <- factor(
  paste(meta$Genotype, meta$Temperature, sep = "_"),
  levels = HEATMAP_GROUPS_ORDER
)
cat("  GenoTemp levels:", paste(levels(meta$GenoTemp), collapse = ", "), "\n")

##############################
## 5) Output dirs
##############################
main_dir <- file.path(base_out, paste0(SAMPLING_TIME_CHOSEN,
                                       "_Merged_BothGenotypes_", timestamp))
dir_inputs <- file.path(main_dir, "00_inputs")
dir_fit    <- file.path(main_dir, "01_edgeR_fit")
dir_pca    <- file.path(main_dir, "02_PCA")
dir_dendro <- file.path(main_dir, "03_Dendrogram_QC")
dir_hm     <- file.path(main_dir, "04_Heatmap_Transcriptome")

for (d in c(dir_inputs, dir_fit, dir_pca, dir_dendro, dir_hm))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(main_dir, "pipeline_part1.log"))
log_msg("START PART 1 — MERGED, sampling=", SAMPLING_TIME_CHOSEN)
log_msg("Samples: ", nrow(meta))

##############################
## 6) Design matrix: ~ 0 + GenoTemp (+ Block)
##############################
use_block <- nlevels(meta$Block) > 1

if (use_block) {
  design <- model.matrix(~ 0 + GenoTemp + Block, data = meta)
} else {
  design <- model.matrix(~ 0 + GenoTemp, data = meta)
}
rownames(design) <- meta$Sample

# Clean column names (remove "GenoTemp" prefix from R's naming)
# model.matrix(~ 0 + GenoTemp) gives "GenoTempROBILA_T0" etc.
log_msg("Design columns: ", paste(colnames(design), collapse = ", "))
log_msg("Design rank: ", qr(design)$rank, " / ", ncol(design))

##############################
## 7) DGEList + filter + TMM + dispersion + QL fit
##############################
y <- edgeR::DGEList(counts = round(count_px), samples = meta)

keep <- edgeR::filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
log_msg("filterByExpr: ", nrow(y), " genes retained / ", nrow(count_px))

y <- edgeR::calcNormFactors(y, method = "TMM")
y <- edgeR::estimateDisp(y, design, robust = TRUE)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)

##############################
## 8) Save objects
##############################
saveRDS(y,   file.path(dir_fit, paste0("dge_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))
saveRDS(fit, file.path(dir_fit, paste0("fit_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))
writeLines(colnames(design), con = file.path(dir_fit, "design_colnames.txt"))
utils::write.csv(meta, file.path(dir_inputs, "metadata_MERGED_aligned.csv"),
                 row.names = FALSE)
utils::write.csv(as.data.frame(design),
                 file.path(dir_inputs, "design_matrix.csv"), row.names = TRUE)

##############################
## 9) logCPM
##############################
logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)

##############################
## 10) PCA
##############################
rv <- matrixStats::rowVars(logcpm)
ntop <- min(PCA_NTOP, length(rv))
top_idx <- order(rv, decreasing = TRUE)[seq_len(ntop)]
X <- t(logcpm[top_idx, , drop = FALSE])

pr <- prcomp(X, center = TRUE, scale. = FALSE)
pct <- (pr$sdev^2) / sum(pr$sdev^2) * 100

pca_df <- as.data.frame(pr$x)
pca_df$Sample <- rownames(pca_df)
pca_df <- dplyr::left_join(pca_df, as.data.frame(meta), by = "Sample")
pca_df$Temperature_lab <- temp_display[as.character(pca_df$Temperature)]

if (use_block) {
  pca_df$BlockLab <- as.character(pca_df$Block)
  pca_df$BlockLab <- ifelse(grepl("^R", pca_df$BlockLab),
                            pca_df$BlockLab, paste0("R", pca_df$BlockLab))
}

# Save scores
pc_keep <- paste0("PC", 1:min(10, ncol(pr$x)))
utils::write.csv(
  pca_df[, c("Sample", pc_keep, "Genotype", "Temperature", "GenoTemp",
             if (use_block) "Block")],
  file.path(dir_pca, "PCA_logCPM_scores.csv"), row.names = FALSE
)
saveRDS(pr, file.path(dir_pca, "PCA_prcomp.rds"))

# Scree
scree <- data.frame(
  PC = factor(paste0("PC", seq_along(pct)), levels = paste0("PC", seq_along(pct))),
  Percent = pct
)
p_scree <- ggplot2::ggplot(scree[1:min(10, nrow(scree)), ],
                           ggplot2::aes(x = PC, y = Percent)) +
  ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
  ggplot2::labs(title = paste0("PCA variance — both genotypes (",
                               time_display[SAMPLING_TIME_CHOSEN], ")"),
                x = NULL, y = "% variance explained") +
  theme_pub(10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_figure(p_scree, file.path(dir_pca, "PCA_scree"), w_mm = 160, h_mm = 110)

# PCA plots
for (pair in PC_PAIRS) {
  i <- pair[1]; j <- pair[2]
  if (max(i, j) > ncol(pr$x)) next

  # Color = Genotype, Shape = Temperature
  p1 <- ggplot2::ggplot(pca_df,
                        ggplot2::aes(x = .data[[paste0("PC", i)]],
                                     y = .data[[paste0("PC", j)]])) +
    ggplot2::geom_point(ggplot2::aes(color = Genotype, shape = Temperature_lab),
                        size = 6, alpha = 0.90, stroke = 0.7) +
    ggplot2::scale_color_manual(values = geno_colors) +
    ggplot2::labs(
      title = paste0("PCA — PC", i, " vs PC", j),
      subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN],
                        " | ROBILA + PRESTO"),
      x = paste0("PC", i, " (", round(pct[i], 1), "%)"),
      y = paste0("PC", j, " (", round(pct[j], 1), "%)")) +
    theme_pub(10)
  if (use_block && "BlockLab" %in% colnames(pca_df)) {
    p1 <- p1 + ggplot2::geom_text(ggplot2::aes(label = BlockLab),
                                  size = 2.3, vjust = -0.8,
                                  check_overlap = TRUE, show.legend = FALSE)
  }
  save_figure(p1, file.path(dir_pca, paste0("PCA_PC", i, "_PC", j,
                                            "_Geno_Temp")), 175, 125)

  # Color = Temperature, Shape = Genotype
  p2 <- ggplot2::ggplot(pca_df,
                        ggplot2::aes(x = .data[[paste0("PC", i)]],
                                     y = .data[[paste0("PC", j)]])) +
    ggplot2::geom_point(ggplot2::aes(color = Temperature, shape = Genotype),
                        size = 6, alpha = 0.90, stroke = 0.7) +
    ggplot2::scale_color_manual(values = temp_colors, labels = temp_display) +
    ggplot2::labs(
      title = paste0("PCA — PC", i, " vs PC", j),
      subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN],
                        " | ROBILA + PRESTO"),
      x = paste0("PC", i, " (", round(pct[i], 1), "%)"),
      y = paste0("PC", j, " (", round(pct[j], 1), "%)")) +
    theme_pub(10)
  save_figure(p2, file.path(dir_pca, paste0("PCA_PC", i, "_PC", j,
                                            "_Temp_Geno")), 175, 125)
}

# Faceted by genotype
p_facet <- ggplot2::ggplot(pca_df,
                           ggplot2::aes(x = PC1, y = PC2)) +
  ggplot2::geom_point(ggplot2::aes(color = Temperature_lab),
                      size = 6, alpha = 0.85) +
  ggplot2::scale_color_manual(
    values = setNames(temp_colors, temp_display)) +
  ggplot2::facet_wrap(~ Genotype) +
  ggplot2::labs(
    title = paste0("PCA — faceted by genotype (",
                   time_display[SAMPLING_TIME_CHOSEN], ")"),
    x = paste0("PC1 (", round(pct[1], 1), "%)"),
    y = paste0("PC2 (", round(pct[2], 1), "%)"),
    color = "Temperature") +
  theme_pub(10)
save_figure(p_facet, file.path(dir_pca, "PCA_PC1_PC2_facet_Genotype"),
            200, 125)

##############################
## 11) BCV plot
##############################
grDevices::pdf(file.path(dir_fit, "BCV_plot.pdf"),
               width = 6, height = 5, useDingbats = FALSE)
edgeR::plotBCV(y, main = paste0("BCV — both genotypes (",
                                time_display[SAMPLING_TIME_CHOSEN], ")"))
grDevices::dev.off()

tryCatch({
  grDevices::png(file.path(dir_fit, "BCV_plot.png"),
                 width = 2000, height = 1600, res = 300, type = "cairo-png")
  edgeR::plotBCV(y, main = paste0("BCV — both genotypes (",
                                  time_display[SAMPLING_TIME_CHOSEN], ")"))
  grDevices::dev.off()
}, error = function(e) {
  message("PNG BCV failed: ", conditionMessage(e))
  try(grDevices::dev.off(), silent = TRUE)
})

##############################
## 12) Dendrogram
##############################
rv2 <- matrixStats::rowVars(logcpm)
ntop2 <- min(DENDRO_TOP_N, length(rv2))
top2 <- order(rv2, decreasing = TRUE)[seq_len(ntop2)]
d <- dist(t(logcpm[top2, , drop = FALSE]))
hc <- hclust(d, method = "complete")

labs <- make_sample_label(meta)
p_dendro <- plot_dendro_labeled(hc, labs,
                                title = paste0("Sample clustering — both genotypes (top ", ntop2, " genes)"))
save_figure(p_dendro, file.path(dir_dendro, "Dendrogram_QC"),
            w_mm = 260, h_mm = 140)

##############################
## 13) Heatmap transcriptome
##############################
rvh <- matrixStats::rowVars(logcpm)
ntoph <- min(HEATMAP_TOP_N, length(rvh))
toph <- order(rvh, decreasing = TRUE)[seq_len(ntoph)]
mat_h <- logcpm[toph, , drop = FALSE]
if (HEATMAP_ZSCORE) mat_h <- zscore_rows(mat_h)

ann_col <- meta |>
  dplyr::select(Sample, Genotype, Temperature, dplyr::any_of("Block")) |>
  tibble::column_to_rownames("Sample")
ann_col <- ann_col[colnames(mat_h), , drop = FALSE]

ann_colors <- list(Temperature = temp_colors, Genotype = geno_colors)
if (use_block) {
  blv <- levels(ann_col$Block)
  ann_colors$Block <- setNames(rep("#999999", length(blv)), blv)
}

save_pheatmap_safe(
  mat = mat_h, annotation_col = ann_col, annotation_colors = ann_colors,
  file_base = file.path(dir_hm, paste0("Heatmap_Top", ntoph, "_logCPM",
                                       ifelse(HEATMAP_ZSCORE, "_Zscore", ""))),
  write_png = FALSE, write_pdf = TRUE
)

##############################
## 14) MDS
##############################
grDevices::pdf(file.path(dir_pca, "MDS_plot.pdf"),
               width = 7, height = 5.5, useDingbats = FALSE)
col_vec <- geno_colors[as.character(meta$Genotype)]
pch_vec <- c("T0" = 16, "T1" = 17, "T2" = 15)[as.character(meta$Temperature)]
limma::plotMDS(y, col = col_vec, pch = pch_vec, cex = 1.2,
               main = paste0("MDS — both genotypes (",
                             time_display[SAMPLING_TIME_CHOSEN], ")"))
legend("topright",
       legend = c(names(geno_colors), temp_display),
       col = c(geno_colors, rep("black", 3)),
       pch = c(rep(16, 2), 16, 17, 15),
       bty = "n", cex = 0.8)
grDevices::dev.off()

log_msg("DONE PART 1")
cat("✓ Part 1 complete\n")
