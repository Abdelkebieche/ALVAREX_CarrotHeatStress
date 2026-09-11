############################################################
## 05_visualization_P1_merged.R
## Visualisation exploratoire et comparative
##
## Remplace les UpSet/Venn par :
##   - Scatter logFC ROBILA vs PRESTO (même température)
##   - Density 2D des DE genes
##   - Top gènes divergents entre génotypes (labeled)
##   - MA plots par contraste
##   - Barplot Up/Down facetté par génotype
##   - Violin logFC ROBILA vs PRESTO
##   - Heatmap union DE (6 colonnes GenoTemp)
##   - Overlap proportionnel (shared vs genotype-specific)
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("edgeR", "limma"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("dplyr", "tibble", "tidyr", "ggplot2", "pheatmap", "svglite"),
          install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)
if (!requireNamespace("matrixStats", quietly = TRUE)) install.packages("matrixStats")
if (!requireNamespace("ggrepel", quietly = TRUE))
  try(install.packages("ggrepel"), silent = TRUE)
HAS_GGREPEL <- requireNamespace("ggrepel", quietly = TRUE)

contrast_display <- function(lab) {
  lab <- gsub("_T1_vs_T0", " HS-7 vs NH", lab)
  lab <- gsub("_T2_vs_T0", " HS-2 vs NH", lab)
  lab
}

##############################
## Load data
##############################
pattern_run <- paste0("^", SAMPLING_TIME_CHOSEN, "_Merged_BothGenotypes_")
main_dir <- find_latest_complete_run(base_out, pattern_run,
                                     required_relpaths = c("01_edgeR_fit", "05_DEG_Contrasts/DEG_Tables"))

y <- readRDS(file.path(main_dir, "01_edgeR_fit",
                       paste0("dge_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))
logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
meta2 <- y$samples; meta2$Sample <- rownames(meta2)
if (!"GenoTemp" %in% colnames(meta2))
  meta2$GenoTemp <- paste(meta2$Genotype, meta2$Temperature, sep = "_")
groups_order <- HEATMAP_GROUPS_ORDER[HEATMAP_GROUPS_ORDER %in% unique(meta2$GenoTemp)]

## Output dirs
dir_a5      <- file.path(main_dir, "07_QC_Visualization")
dir_heat    <- file.path(dir_a5, "01_Heatmap_MEANS")
dir_bar     <- file.path(dir_a5, "02_Barplot_DEG")
dir_vio     <- file.path(dir_a5, "03_Violin_logFC")
dir_scatter <- file.path(dir_a5, "04_Scatter_Genotype_Comparison")
dir_ma      <- file.path(dir_a5, "05_MA_plots")
for (d in c(dir_heat, dir_bar, dir_vio, dir_scatter, dir_ma))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(dir_a5, "pipeline_part5.log"))
log_msg("START PART 5")

## DEG tables
dir_deg <- file.path(main_dir, "05_DEG_Contrasts", "DEG_Tables")
core_contrasts <- {
  fs <- list.files(dir_deg, pattern = "^DEG_[^S].*\\.csv$", full.names = FALSE)
  fs <- fs[!grepl("summary|SIGNIFICANT|LRT", fs)]
  sub("^DEG_(.*)\\.csv$", "\\1", fs)
}

all_deg <- lapply(core_contrasts, function(ct) {
  df <- read.csv(file.path(dir_deg, paste0("DEG_", ct, ".csv")), check.names = FALSE)
  df$FDR[is.na(df$FDR)] <- 1
  if (!"Gene" %in% colnames(df)) df$Gene <- rownames(df)
  df$Contrast <- ct
  make_status(df, alpha, lfc_threshold)
}) |> dplyr::bind_rows()

all_sig <- all_deg |> dplyr::filter(Status %in% c("Up", "Down"))
genes_union <- unique(all_sig$Gene)

############################################################
## 1) BARPLOT Up/Down — facetté par génotype
############################################################
counts_ud <- all_sig |> dplyr::count(Contrast, Status)
counts_ud$Status <- factor(counts_ud$Status, levels = c("Down", "Up"))
counts_ud$Genotype <- sub("_T[12]_vs_T0$", "", counts_ud$Contrast)
counts_ud$Temperature <- ifelse(grepl("T1_vs_T0", counts_ud$Contrast), "HS-7 vs NH", "HS-2 vs NH")
write.csv(counts_ud, file.path(dir_bar, "DEG_counts_UpDown.csv"), row.names = FALSE)

p_bar <- ggplot2::ggplot(counts_ud,
                         ggplot2::aes(x = Temperature, y = n, fill = Status)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(0.75),
                    width = 0.65, alpha = 0.9, colour = "white", linewidth = 0.3) +
  ggplot2::geom_text(ggplot2::aes(label = n),
                     position = ggplot2::position_dodge(0.75),
                     vjust = -0.3, size = 3.2, fontface = "bold") +
  ggplot2::facet_wrap(~ Genotype) +
  ggplot2::scale_fill_manual(values = ud_colors) +
  ggplot2::labs(title = "Differentially expressed genes",
                subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN], " | FDR < ", alpha, " & |logFC| >= ", lfc_threshold),
                x = NULL, y = "Number of DE genes", fill = NULL) +
  theme_pub(10)
save_figure(p_bar, file.path(dir_bar, "Barplot_UpDown"), 220, 130)

############################################################
## 2) VIOLIN logFC — ROBILA vs PRESTO side by side
############################################################
sig_fc <- all_sig |> dplyr::select(Gene, Contrast, logFC) |> dplyr::filter(!is.na(logFC))
sig_fc$Genotype <- sub("_T[12]_vs_T0$", "", sig_fc$Contrast)
sig_fc$Temperature <- ifelse(grepl("T1_vs_T0", sig_fc$Contrast), "HS-7 vs NH", "HS-2 vs NH")

if (nrow(sig_fc) > 0) {
  p_vio <- ggplot2::ggplot(sig_fc, ggplot2::aes(x = Temperature, y = logFC, fill = Genotype)) +
    ggplot2::geom_violin(trim = TRUE, alpha = 0.55, width = 0.85,
                         position = ggplot2::position_dodge(0.9), colour = NA) +
    ggplot2::geom_boxplot(width = 0.12, outlier.size = 0.4, alpha = 0.7, colour = "grey30",
                          position = ggplot2::position_dodge(0.9)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = geno_colors) +
    ggplot2::labs(title = "logFC distribution — ROBILA vs PRESTO",
                  subtitle = time_display[SAMPLING_TIME_CHOSEN],
                  x = NULL, y = expression(log[2]~fold~change), fill = NULL) +
    theme_pub(10)
  save_figure(p_vio, file.path(dir_vio, "Violin_logFC_byGenotype"), 200, 130)
}

############################################################
## 3) SCATTER logFC ROBILA vs PRESTO — par température
############################################################
cat("\n── Scatter logFC ROBILA vs PRESTO ──\n")

temp_pairs <- list(
  list(rob = "ROBILA_T1_vs_T0", pre = "PRESTO_T1_vs_T0", temp = "HS-7 vs NH"),
  list(rob = "ROBILA_T2_vs_T0", pre = "PRESTO_T2_vs_T0", temp = "HS-2 vs NH")
)

for (tp in temp_pairs) {
  rob_file <- file.path(dir_deg, paste0("DEG_", tp$rob, ".csv"))
  pre_file <- file.path(dir_deg, paste0("DEG_", tp$pre, ".csv"))
  if (!file.exists(rob_file) || !file.exists(pre_file)) next

  rob <- read.csv(rob_file, check.names = FALSE) |>
    dplyr::select(Gene, logFC, FDR) |> dplyr::rename(logFC_ROBILA = logFC, FDR_ROBILA = FDR)
  pre <- read.csv(pre_file, check.names = FALSE) |>
    dplyr::select(Gene, logFC, FDR) |> dplyr::rename(logFC_PRESTO = logFC, FDR_PRESTO = FDR)

  merged <- dplyr::inner_join(rob, pre, by = "Gene")
  merged$FDR_ROBILA[is.na(merged$FDR_ROBILA)] <- 1
  merged$FDR_PRESTO[is.na(merged$FDR_PRESTO)] <- 1

  merged$Category <- dplyr::case_when(
    merged$FDR_ROBILA < alpha & abs(merged$logFC_ROBILA) >= lfc_threshold &
      merged$FDR_PRESTO < alpha & abs(merged$logFC_PRESTO) >= lfc_threshold &
      sign(merged$logFC_ROBILA) == sign(merged$logFC_PRESTO) ~ "Both (concordant)",
    merged$FDR_ROBILA < alpha & abs(merged$logFC_ROBILA) >= lfc_threshold &
      merged$FDR_PRESTO < alpha & abs(merged$logFC_PRESTO) >= lfc_threshold &
      sign(merged$logFC_ROBILA) != sign(merged$logFC_PRESTO) ~ "Both (discordant)",
    merged$FDR_ROBILA < alpha & abs(merged$logFC_ROBILA) >= lfc_threshold ~ "ROBILA only",
    merged$FDR_PRESTO < alpha & abs(merged$logFC_PRESTO) >= lfc_threshold ~ "PRESTO only",
    TRUE ~ "NS"
  )

  cat_colors <- c("Both (concordant)" = "#2166AC", "Both (discordant)" = "#B2182B",
                  "ROBILA only" = geno_colors["ROBILA"], "PRESTO only" = geno_colors["PRESTO"], "NS" = "grey85")

  cat_counts <- merged |> dplyr::count(Category)
  cat("  ", tp$temp, ":\n"); print(as.data.frame(cat_counts))

  cor_all <- cor(merged$logFC_ROBILA, merged$logFC_PRESTO, use = "complete.obs")
  de_both <- merged |> dplyr::filter(Category %in% c("Both (concordant)", "Both (discordant)"))
  cor_de <- if (nrow(de_both) >= 5) cor(de_both$logFC_ROBILA, de_both$logFC_PRESTO, use = "complete.obs") else NA

  merged$Category <- factor(merged$Category,
                            levels = c("NS", "ROBILA only", "PRESTO only", "Both (concordant)", "Both (discordant)"))

  p_scatter <- ggplot2::ggplot(merged |> dplyr::arrange(Category),
                               ggplot2::aes(x = logFC_ROBILA, y = logFC_PRESTO, color = Category)) +
    ggplot2::geom_point(size = 0.6, alpha = 0.5) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = 0, color = "grey60", linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = 0, color = "grey60", linewidth = 0.2) +
    ggplot2::scale_color_manual(values = cat_colors) +
    ggplot2::annotate("text", x = Inf, y = -Inf,
                      label = paste0("r(all) = ", round(cor_all, 3),
                                     if (!is.na(cor_de)) paste0("\nr(DE) = ", round(cor_de, 3)) else ""),
                      hjust = 1.1, vjust = -0.5, size = 3.5, colour = "grey30", fontface = "italic") +
    ggplot2::labs(title = paste0("logFC comparison — ", tp$temp),
                  subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN], " | each point = 1 gene"),
                  x = expression(log[2]~FC~ROBILA), y = expression(log[2]~FC~PRESTO), color = NULL) +
    ggplot2::coord_fixed(ratio = 1) + theme_pub(10) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1)))

  temp_safe <- gsub("[^A-Za-z0-9]", "_", tp$temp)
  save_figure(p_scatter, file.path(dir_scatter, paste0("Scatter_logFC_ROBvsPRE_", temp_safe)), 200, 200)
  write.csv(merged |> dplyr::arrange(Category, Gene),
            file.path(dir_scatter, paste0("logFC_comparison_", temp_safe, ".csv")), row.names = FALSE)
  write.csv(cat_counts, file.path(dir_scatter, paste0("Quadrant_counts_", temp_safe, ".csv")), row.names = FALSE)

  ## Density 2D
  de_only <- merged |> dplyr::filter(Category != "NS")
  if (nrow(de_only) >= 20) {
    p_dens <- ggplot2::ggplot(de_only, ggplot2::aes(x = logFC_ROBILA, y = logFC_PRESTO)) +
      ggplot2::geom_density2d_filled(alpha = 0.7, bins = 12) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "white", linewidth = 0.5) +
      ggplot2::labs(title = paste0("Density — DE genes logFC (", tp$temp, ")"),
                    subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN], " | n=", nrow(de_only)),
                    x = expression(log[2]~FC~ROBILA), y = expression(log[2]~FC~PRESTO)) +
      ggplot2::coord_fixed(ratio = 1) + theme_pub(10) + ggplot2::theme(legend.position = "none")
    save_figure(p_dens, file.path(dir_scatter, paste0("Density2D_logFC_", temp_safe)), 180, 180)
  }

  ## Top divergent genes labeled
  interesting <- merged |> dplyr::filter(Category != "NS") |>
    dplyr::mutate(diff = abs(logFC_ROBILA - logFC_PRESTO)) |> dplyr::arrange(desc(diff))
  write.csv(interesting |> dplyr::slice_head(n = 30),
            file.path(dir_scatter, paste0("Top30_divergent_", temp_safe, ".csv")), row.names = FALSE)

  if (HAS_GGREPEL && nrow(interesting) >= 5) {
    top10 <- interesting |> dplyr::slice_head(n = 10)
    p_lab <- p_scatter +
      ggrepel::geom_text_repel(data = top10,
                               ggplot2::aes(x = logFC_ROBILA, y = logFC_PRESTO, label = Gene),
                               size = 2.2, max.overlaps = 15, segment.size = 0.3, colour = "black",
                               fontface = "italic", inherit.aes = FALSE) +
      ggplot2::labs(title = paste0("logFC — ", tp$temp, " (top divergent)"))
    save_figure(p_lab, file.path(dir_scatter, paste0("Scatter_labeled_", temp_safe)), 220, 220)
  }
}

############################################################
## 4) MA PLOTS
############################################################
for (ct in core_contrasts) {
  df <- all_deg |> dplyr::filter(Contrast == ct)
  if (nrow(df) == 0) next
  p_ma <- ggplot2::ggplot(df |> dplyr::arrange(Status),
                          ggplot2::aes(x = logCPM, y = logFC, color = Status)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.4) +
    ggplot2::geom_hline(yintercept = c(-lfc_threshold, 0, lfc_threshold),
                        linetype = c("dashed","solid","dashed"), color = c("#4575B4","grey40","#D73027"), linewidth = 0.3) +
    ggplot2::scale_color_manual(values = deg_colors) +
    ggplot2::labs(title = paste0("MA — ", contrast_display(ct)),
                  x = expression(log[2]~CPM), y = expression(log[2]~FC), color = NULL) + theme_pub(10)
  save_figure(p_ma, file.path(dir_ma, paste0("MA_", ct)), 175, 125)
}

############################################################
## 5) HEATMAP union DE — 6 colonnes
############################################################
if (length(genes_union) >= 2) {
  gu <- genes_union[genes_union %in% rownames(logcpm)]
  if (length(gu) >= 2) {
    group_means <- sapply(groups_order, function(g) {
      samps <- meta2$Sample[meta2$GenoTemp == g]
      if (length(samps) == 0) return(rep(NA, length(gu)))
      rowMeans(logcpm[gu, samps, drop = FALSE])
    })
    if (!is.matrix(group_means)) group_means <- matrix(group_means, nrow = 1, dimnames = list(gu[1], groups_order))
    disp_names <- sapply(colnames(group_means), function(g) {
      parts <- strsplit(g, "_")[[1]]; paste0(parts[1], "_", temp_display[parts[2]])
    })
    colnames(group_means) <- disp_names
    mat_plot <- zscore_rows(group_means)
    mat_plot[mat_plot > 1.5] <- 1.5; mat_plot[mat_plot < -1.5] <- -1.5
    ann_col <- data.frame(Genotype = sub("_.*$", "", colnames(mat_plot)),
                          Temperature = sub("^[^_]+_", "", colnames(mat_plot)), row.names = colnames(mat_plot))
    ann_colors <- list(Genotype = geno_colors, Temperature = setNames(temp_colors, temp_display))
    save_pheatmap_safe(mat = mat_plot, annotation_col = ann_col, annotation_colors = ann_colors,
                       file_base = file.path(dir_heat, "Heatmap_unionDE_meanLogCPM"),
                       colors = hm_cols, breaks = seq(-1.5, 1.5, length.out = length(hm_cols) + 1),
                       main = paste0("Union DE — mean logCPM (", time_display[SAMPLING_TIME_CHOSEN], ")"),
                       cluster_cols = FALSE, write_pdf = TRUE, write_png = FALSE)
    write.csv(data.frame(Gene = rownames(group_means), group_means, check.names = FALSE),
              file.path(dir_heat, "MeanExpression_logCPM_unionDE.csv"), row.names = FALSE)
  }
}

############################################################
## 6) Overlap proportionnel — shared vs genotype-specific
############################################################
for (temp_tag in c("T1_vs_T0", "T2_vs_T0")) {
  rob_sig <- all_sig |> dplyr::filter(Contrast == paste0("ROBILA_", temp_tag)) |> dplyr::pull(Gene) |> unique()
  pre_sig <- all_sig |> dplyr::filter(Contrast == paste0("PRESTO_", temp_tag)) |> dplyr::pull(Gene) |> unique()
  shared <- intersect(rob_sig, pre_sig); rob_only <- setdiff(rob_sig, pre_sig); pre_only <- setdiff(pre_sig, rob_sig)

  overlap_df <- data.frame(
    Category = factor(c("PRESTO only", "Shared", "ROBILA only"), levels = c("PRESTO only", "Shared", "ROBILA only")),
    Count = c(length(pre_only), length(shared), length(rob_only)))
  overlap_df$Pct <- round(100 * overlap_df$Count / sum(overlap_df$Count), 1)

  temp_lab <- ifelse(temp_tag == "T1_vs_T0", "HS-7 vs NH", "HS-2 vs NH")
  temp_safe <- gsub("[^A-Za-z0-9]", "_", temp_lab)
  write.csv(overlap_df, file.path(dir_scatter, paste0("Overlap_", temp_safe, ".csv")), row.names = FALSE)

  ovl_colors <- c("Shared" = "#2166AC", "ROBILA only" = geno_colors["ROBILA"], "PRESTO only" = geno_colors["PRESTO"])
  p_ovl <- ggplot2::ggplot(overlap_df, ggplot2::aes(x = "DEGs", y = Count, fill = Category)) +
    ggplot2::geom_col(width = 0.5, alpha = 0.9, colour = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(Count, "\n(", Pct, "%)")),
                       position = ggplot2::position_stack(vjust = 0.5), size = 3.5, fontface = "bold", colour = "white") +
    ggplot2::scale_fill_manual(values = ovl_colors) +
    ggplot2::labs(title = paste0("DEG overlap — ", temp_lab),
                  subtitle = paste0("total = ", sum(overlap_df$Count), " unique DEGs"), x = NULL, y = "Genes", fill = NULL) +
    theme_pub(10) + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  save_figure(p_ovl, file.path(dir_scatter, paste0("Overlap_bar_", temp_safe)), 130, 160)

  writeLines(sort(shared), file.path(dir_scatter, paste0("Genes_shared_", temp_safe, ".txt")))
  writeLines(sort(rob_only), file.path(dir_scatter, paste0("Genes_ROBILA_only_", temp_safe, ".txt")))
  writeLines(sort(pre_only), file.path(dir_scatter, paste0("Genes_PRESTO_only_", temp_safe, ".txt")))
  cat("  ", temp_lab, ": shared=", length(shared), " ROB=", length(rob_only), " PRE=", length(pre_only), "\n")
}

############################################################
## 7) VENN DIAGRAMS — ROBILA vs PRESTO par température
############################################################
cat("\n── Venn diagrams ──\n")

## Try ggVennDiagram first, fall back to VennDiagram
HAS_GGVENN <- requireNamespace("ggVennDiagram", quietly = TRUE)
if (!HAS_GGVENN) {
  try(install.packages("ggVennDiagram"), silent = TRUE)
  HAS_GGVENN <- requireNamespace("ggVennDiagram", quietly = TRUE)
}
HAS_VENNDIAGRAM <- requireNamespace("VennDiagram", quietly = TRUE)
if (!HAS_GGVENN && !HAS_VENNDIAGRAM) {
  try(install.packages("VennDiagram"), silent = TRUE)
  HAS_VENNDIAGRAM <- requireNamespace("VennDiagram", quietly = TRUE)
}

dir_venn <- file.path(dir_a5, "06_Venn")
dir.create(dir_venn, recursive = TRUE, showWarnings = FALSE)

for (temp_tag in c("T1_vs_T0", "T2_vs_T0")) {

  temp_lab <- ifelse(temp_tag == "T1_vs_T0", "HS-7 vs NH", "HS-2 vs NH")
  temp_safe <- gsub("[^A-Za-z0-9]", "_", temp_lab)

  rob_ct <- paste0("ROBILA_", temp_tag)
  pre_ct <- paste0("PRESTO_", temp_tag)

  rob_all <- all_sig |> dplyr::filter(Contrast == rob_ct) |> dplyr::pull(Gene) |> unique()
  pre_all <- all_sig |> dplyr::filter(Contrast == pre_ct) |> dplyr::pull(Gene) |> unique()

  rob_up <- all_sig |> dplyr::filter(Contrast == rob_ct, Status == "Up") |> dplyr::pull(Gene) |> unique()
  pre_up <- all_sig |> dplyr::filter(Contrast == pre_ct, Status == "Up") |> dplyr::pull(Gene) |> unique()

  rob_dn <- all_sig |> dplyr::filter(Contrast == rob_ct, Status == "Down") |> dplyr::pull(Gene) |> unique()
  pre_dn <- all_sig |> dplyr::filter(Contrast == pre_ct, Status == "Down") |> dplyr::pull(Gene) |> unique()

  ## ── ggVennDiagram version ──
  if (HAS_GGVENN) {
    library(ggVennDiagram)

    ## A) All DEGs
    venn_list_all <- list(ROBILA = rob_all, PRESTO = pre_all)
    p_venn_all <- ggVennDiagram::ggVennDiagram(venn_list_all,
                                               label = "both", label_alpha = 0, edge_size = 0.5,
                                               category.names = c("ROBILA", "PRESTO")) +
      ggplot2::scale_fill_gradient(low = "white", high = "#2166AC", name = "Count") +
      ggplot2::labs(title = paste0("DEGs — ", temp_lab),
                    subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
      theme_pub(10) +
      ggplot2::theme(legend.position = "right")
    save_figure(p_venn_all,
                file.path(dir_venn, paste0("Venn_AllDEG_", temp_safe)),
                170, 140)

    ## B) Up-regulated
    if (length(rob_up) > 0 || length(pre_up) > 0) {
      venn_list_up <- list(ROBILA = rob_up, PRESTO = pre_up)
      p_venn_up <- ggVennDiagram::ggVennDiagram(venn_list_up,
                                                label = "both", label_alpha = 0, edge_size = 0.5,
                                                category.names = c("ROBILA", "PRESTO")) +
        ggplot2::scale_fill_gradient(low = "white", high = "#D73027", name = "Count") +
        ggplot2::labs(title = paste0("Up-regulated DEGs — ", temp_lab),
                      subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
        theme_pub(10) +
        ggplot2::theme(legend.position = "right")
      save_figure(p_venn_up,
                  file.path(dir_venn, paste0("Venn_Up_", temp_safe)),
                  170, 140)
    }

    ## C) Down-regulated
    if (length(rob_dn) > 0 || length(pre_dn) > 0) {
      venn_list_dn <- list(ROBILA = rob_dn, PRESTO = pre_dn)
      p_venn_dn <- ggVennDiagram::ggVennDiagram(venn_list_dn,
                                                label = "both", label_alpha = 0, edge_size = 0.5,
                                                category.names = c("ROBILA", "PRESTO")) +
        ggplot2::scale_fill_gradient(low = "white", high = "#4575B4", name = "Count") +
        ggplot2::labs(title = paste0("Down-regulated DEGs — ", temp_lab),
                      subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
        theme_pub(10) +
        ggplot2::theme(legend.position = "right")
      save_figure(p_venn_dn,
                  file.path(dir_venn, paste0("Venn_Down_", temp_safe)),
                  170, 140)
    }

    ## ── VennDiagram fallback ──
  } else if (HAS_VENNDIAGRAM) {
    library(VennDiagram)

    ## All DEGs
    tryCatch({
      grDevices::pdf(file.path(dir_venn, paste0("Venn_AllDEG_", temp_safe, ".pdf")),
                     width = 6, height = 5)
      venn.plot <- VennDiagram::draw.pairwise.venn(
        area1 = length(rob_all), area2 = length(pre_all),
        cross.area = length(intersect(rob_all, pre_all)),
        category = c("ROBILA", "PRESTO"),
        fill = c(geno_colors["ROBILA"], geno_colors["PRESTO"]),
        alpha = 0.5, lty = "blank",
        cat.cex = 1.2, cex = 1.4, fontfamily = "sans",
        main = paste0("DEGs — ", temp_lab))
      grid::grid.draw(venn.plot)
      grDevices::dev.off()
    }, error = function(e) {
      message("Venn AllDEG failed: ", conditionMessage(e))
      try(grDevices::dev.off(), silent = TRUE)
    })

    ## Up
    if (length(rob_up) > 0 || length(pre_up) > 0) {
      tryCatch({
        grDevices::pdf(file.path(dir_venn, paste0("Venn_Up_", temp_safe, ".pdf")),
                       width = 6, height = 5)
        venn.plot <- VennDiagram::draw.pairwise.venn(
          area1 = length(rob_up), area2 = length(pre_up),
          cross.area = length(intersect(rob_up, pre_up)),
          category = c("ROBILA", "PRESTO"),
          fill = c(geno_colors["ROBILA"], geno_colors["PRESTO"]),
          alpha = 0.5, lty = "blank",
          cat.cex = 1.2, cex = 1.4, fontfamily = "sans",
          main = paste0("Up DEGs — ", temp_lab))
        grid::grid.draw(venn.plot)
        grDevices::dev.off()
      }, error = function(e) {
        message("Venn Up failed: ", conditionMessage(e))
        try(grDevices::dev.off(), silent = TRUE)
      })
    }

    ## Down
    if (length(rob_dn) > 0 || length(pre_dn) > 0) {
      tryCatch({
        grDevices::pdf(file.path(dir_venn, paste0("Venn_Down_", temp_safe, ".pdf")),
                       width = 6, height = 5)
        venn.plot <- VennDiagram::draw.pairwise.venn(
          area1 = length(rob_dn), area2 = length(pre_dn),
          cross.area = length(intersect(rob_dn, pre_dn)),
          category = c("ROBILA", "PRESTO"),
          fill = c(geno_colors["ROBILA"], geno_colors["PRESTO"]),
          alpha = 0.5, lty = "blank",
          cat.cex = 1.2, cex = 1.4, fontfamily = "sans",
          main = paste0("Down DEGs — ", temp_lab))
        grid::grid.draw(venn.plot)
        grDevices::dev.off()
      }, error = function(e) {
        message("Venn Down failed: ", conditionMessage(e))
        try(grDevices::dev.off(), silent = TRUE)
      })
    }

  } else {
    message("Neither ggVennDiagram nor VennDiagram available — skipping Venn plots")
  }

  cat("  Venn ", temp_lab, ": ROBILA=", length(rob_all), " PRESTO=", length(pre_all),
      " shared=", length(intersect(rob_all, pre_all)), "\n")
}

############################################################
## 8) VENN 4-WAY — les 4 contrastes ensemble
############################################################
cat("\n── Venn 4-way (all contrasts) ──\n")

## Collect DEG sets for the 4 contrasts
rob_t1 <- all_sig |> dplyr::filter(Contrast == "ROBILA_T1_vs_T0") |> dplyr::pull(Gene) |> unique()
rob_t2 <- all_sig |> dplyr::filter(Contrast == "ROBILA_T2_vs_T0") |> dplyr::pull(Gene) |> unique()
pre_t1 <- all_sig |> dplyr::filter(Contrast == "PRESTO_T1_vs_T0") |> dplyr::pull(Gene) |> unique()
pre_t2 <- all_sig |> dplyr::filter(Contrast == "PRESTO_T2_vs_T0") |> dplyr::pull(Gene) |> unique()

## Display names for each set
venn4_all <- list(
  "ROBILA HS-7" = rob_t1,
  "ROBILA HS-2" = rob_t2,
  "PRESTO HS-7" = pre_t1,
  "PRESTO HS-2" = pre_t2
)

## Up only
rob_t1_up <- all_sig |> dplyr::filter(Contrast == "ROBILA_T1_vs_T0", Status == "Up") |> dplyr::pull(Gene) |> unique()
rob_t2_up <- all_sig |> dplyr::filter(Contrast == "ROBILA_T2_vs_T0", Status == "Up") |> dplyr::pull(Gene) |> unique()
pre_t1_up <- all_sig |> dplyr::filter(Contrast == "PRESTO_T1_vs_T0", Status == "Up") |> dplyr::pull(Gene) |> unique()
pre_t2_up <- all_sig |> dplyr::filter(Contrast == "PRESTO_T2_vs_T0", Status == "Up") |> dplyr::pull(Gene) |> unique()

venn4_up <- list(
  "ROBILA HS-7" = rob_t1_up,
  "ROBILA HS-2" = rob_t2_up,
  "PRESTO HS-7" = pre_t1_up,
  "PRESTO HS-2" = pre_t2_up
)

## Down only
rob_t1_dn <- all_sig |> dplyr::filter(Contrast == "ROBILA_T1_vs_T0", Status == "Down") |> dplyr::pull(Gene) |> unique()
rob_t2_dn <- all_sig |> dplyr::filter(Contrast == "ROBILA_T2_vs_T0", Status == "Down") |> dplyr::pull(Gene) |> unique()
pre_t1_dn <- all_sig |> dplyr::filter(Contrast == "PRESTO_T1_vs_T0", Status == "Down") |> dplyr::pull(Gene) |> unique()
pre_t2_dn <- all_sig |> dplyr::filter(Contrast == "PRESTO_T2_vs_T0", Status == "Down") |> dplyr::pull(Gene) |> unique()

venn4_dn <- list(
  "ROBILA HS-7" = rob_t1_dn,
  "ROBILA HS-2" = rob_t2_dn,
  "PRESTO HS-7" = pre_t1_dn,
  "PRESTO HS-2" = pre_t2_dn
)

## Colors for the 4 sets (green shades for ROBILA, purple shades for PRESTO)
venn4_colors <- c("#1B7837", "#7FBF7B", "#762A83", "#AF8DC3")

## ── Plot with ggVennDiagram ──
if (HAS_GGVENN) {
  library(ggVennDiagram)

  ## All DEGs — 4-way
  p_v4_all <- ggVennDiagram::ggVennDiagram(venn4_all,
                                           label = "both", label_alpha = 0, edge_size = 0.5) +
    ggplot2::scale_fill_gradient(low = "white", high = "#2166AC", name = "Count") +
    ggplot2::scale_color_manual(values = venn4_colors) +
    ggplot2::labs(title = "All DEGs — 4 contrasts",
                  subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
    theme_pub(10) + ggplot2::theme(legend.position = "right")
  save_figure(p_v4_all, file.path(dir_venn, "Venn_4way_AllDEG"), 220, 200)

  ## Up — 4-way
  p_v4_up <- ggVennDiagram::ggVennDiagram(venn4_up,
                                          label = "both", label_alpha = 0, edge_size = 0.5) +
    ggplot2::scale_fill_gradient(low = "white", high = "#D73027", name = "Count") +
    ggplot2::scale_color_manual(values = venn4_colors) +
    ggplot2::labs(title = "Up-regulated DEGs — 4 contrasts",
                  subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
    theme_pub(10) + ggplot2::theme(legend.position = "right")
  save_figure(p_v4_up, file.path(dir_venn, "Venn_4way_Up"), 220, 200)

  ## Down — 4-way
  p_v4_dn <- ggVennDiagram::ggVennDiagram(venn4_dn,
                                          label = "both", label_alpha = 0, edge_size = 0.5) +
    ggplot2::scale_fill_gradient(low = "white", high = "#4575B4", name = "Count") +
    ggplot2::scale_color_manual(values = venn4_colors) +
    ggplot2::labs(title = "Down-regulated DEGs — 4 contrasts",
                  subtitle = time_display[SAMPLING_TIME_CHOSEN]) +
    theme_pub(10) + ggplot2::theme(legend.position = "right")
  save_figure(p_v4_dn, file.path(dir_venn, "Venn_4way_Down"), 220, 200)

  ## ── Fallback VennDiagram (4-way) ──
} else if (HAS_VENNDIAGRAM) {
  library(VennDiagram)

  tryCatch({
    grDevices::pdf(file.path(dir_venn, "Venn_4way_AllDEG.pdf"), width = 8, height = 7)
    venn.plot <- VennDiagram::venn.diagram(
      x = venn4_all,
      filename = NULL,
      fill = venn4_colors,
      alpha = 0.45,
      lty = "blank",
      cat.cex = 1, cex = 1.1,
      fontfamily = "sans",
      main = "All DEGs — 4 contrasts",
      main.cex = 1.3
    )
    grid::grid.draw(venn.plot)
    grDevices::dev.off()
  }, error = function(e) {
    message("Venn 4-way AllDEG failed: ", conditionMessage(e))
    try(grDevices::dev.off(), silent = TRUE)
  })

  tryCatch({
    grDevices::pdf(file.path(dir_venn, "Venn_4way_Up.pdf"), width = 8, height = 7)
    venn.plot <- VennDiagram::venn.diagram(
      x = venn4_up, filename = NULL,
      fill = venn4_colors, alpha = 0.45, lty = "blank",
      cat.cex = 1, cex = 1.1, fontfamily = "sans",
      main = "Up-regulated DEGs — 4 contrasts", main.cex = 1.3)
    grid::grid.draw(venn.plot)
    grDevices::dev.off()
  }, error = function(e) {
    message("Venn 4-way Up failed: ", conditionMessage(e))
    try(grDevices::dev.off(), silent = TRUE)
  })

  tryCatch({
    grDevices::pdf(file.path(dir_venn, "Venn_4way_Down.pdf"), width = 8, height = 7)
    venn.plot <- VennDiagram::venn.diagram(
      x = venn4_dn, filename = NULL,
      fill = venn4_colors, alpha = 0.45, lty = "blank",
      cat.cex = 1, cex = 1.1, fontfamily = "sans",
      main = "Down-regulated DEGs — 4 contrasts", main.cex = 1.3)
    grid::grid.draw(venn.plot)
    grDevices::dev.off()
  }, error = function(e) {
    message("Venn 4-way Down failed: ", conditionMessage(e))
    try(grDevices::dev.off(), silent = TRUE)
  })
}

## Export intersection lists for 4-way
core_4way <- Reduce(intersect, venn4_all)
writeLines(sort(core_4way), file.path(dir_venn, "Intersection_ALL_4contrasts.txt"))
cat("  4-way core (all 4 contrasts):", length(core_4way), "genes\n")


## Intersection per genotype (both temperatures)
rob_both_temps <- intersect(rob_t1, rob_t2)
pre_both_temps <- intersect(pre_t1, pre_t2)
writeLines(sort(rob_both_temps), file.path(dir_venn, "ROBILA_shared_HS7_HS2.txt"))
writeLines(sort(pre_both_temps), file.path(dir_venn, "PRESTO_shared_HS7_HS2.txt"))
cat("  ROBILA shared HS-7∩HS-2:", length(rob_both_temps), "\n")
cat("  PRESTO shared HS-7∩HS-2:", length(pre_both_temps), "\n")












############################################################
## 8d) SUPPLEMENTARY PAIRWISE OVERLAP MATRIX
##     Full genotype × heat-regime interaction
##     Compares the 4 contrasts pairwise in the same plot:
##       ROBILA HS-7 vs NH
##       ROBILA HS-2 vs NH
##       PRESTO HS-7 vs NH
##       PRESTO HS-2 vs NH
############################################################

cat("\n── Supplementary pairwise overlap matrix — genotype × heat-regime interaction ──\n")

dir_overlap_matrix <- file.path(dir_a5, "06d_Overlap_matrix_genotype_heatRegime")
dir.create(dir_overlap_matrix, recursive = TRUE, showWarnings = FALSE)

## Four contrasts to compare
contrast_info <- data.frame(
  Contrast = c(
    "ROBILA_T1_vs_T0",
    "ROBILA_T2_vs_T0",
    "PRESTO_T1_vs_T0",
    "PRESTO_T2_vs_T0"
  ),
  Label = c(
    "ROBILA\nHS-7 vs NH",
    "ROBILA\nHS-2 vs NH",
    "PRESTO\nHS-7 vs NH",
    "PRESTO\nHS-2 vs NH"
  ),
  Genotype = c("ROBILA", "ROBILA", "PRESTO", "PRESTO"),
  Regime = c("HS-7 vs NH", "HS-2 vs NH", "HS-7 vs NH", "HS-2 vs NH"),
  stringsAsFactors = FALSE
)

## Function to extract gene set
get_deg_set <- function(contrast_name, regulation_lab) {

  if (regulation_lab == "All DEGs") {
    genes <- all_sig |>
      dplyr::filter(Contrast == contrast_name) |>
      dplyr::pull(Gene) |>
      unique()
  } else {
    genes <- all_sig |>
      dplyr::filter(
        Contrast == contrast_name,
        Status == regulation_lab
      ) |>
      dplyr::pull(Gene) |>
      unique()
  }

  genes
}

## Build pairwise overlap matrix
pairwise_overlap_list <- list()

for (regulation_lab in c("All DEGs", "Up", "Down")) {

  for (i in seq_len(nrow(contrast_info))) {

    for (j in seq_len(nrow(contrast_info))) {

      contrast_i <- contrast_info$Contrast[i]
      contrast_j <- contrast_info$Contrast[j]

      label_i <- contrast_info$Label[i]
      label_j <- contrast_info$Label[j]

      genes_i <- get_deg_set(contrast_i, regulation_lab)
      genes_j <- get_deg_set(contrast_j, regulation_lab)

      n_i <- length(genes_i)
      n_j <- length(genes_j)

      n_intersection <- length(intersect(genes_i, genes_j))
      n_union <- length(union(genes_i, genes_j))

      percent_of_union <- ifelse(
        n_union > 0,
        round(100 * n_intersection / n_union, 1),
        0
      )

      percent_of_smaller_set <- ifelse(
        min(n_i, n_j) > 0,
        round(100 * n_intersection / min(n_i, n_j), 1),
        0
      )

      pairwise_overlap_list[[length(pairwise_overlap_list) + 1]] <- data.frame(
        Regulation = regulation_lab,
        Contrast_1 = contrast_i,
        Contrast_2 = contrast_j,
        Label_1 = label_i,
        Label_2 = label_j,
        N_Contrast_1 = n_i,
        N_Contrast_2 = n_j,
        N_Shared = n_intersection,
        N_Union = n_union,
        Percent_of_union = percent_of_union,
        Percent_of_smaller_set = percent_of_smaller_set,
        stringsAsFactors = FALSE
      )
    }
  }
}

pairwise_overlap_df <- dplyr::bind_rows(pairwise_overlap_list)

## Factor order
pairwise_overlap_df$Regulation <- factor(
  pairwise_overlap_df$Regulation,
  levels = c("All DEGs", "Up", "Down")
)

pairwise_overlap_df$Label_1 <- factor(
  pairwise_overlap_df$Label_1,
  levels = contrast_info$Label
)

pairwise_overlap_df$Label_2 <- factor(
  pairwise_overlap_df$Label_2,
  levels = rev(contrast_info$Label)
)

## Label shown inside tiles
pairwise_overlap_df$Tile_label <- paste0(
  pairwise_overlap_df$N_Shared,
  "\n",
  pairwise_overlap_df$Percent_of_union,
  "%"
)

## Export complete pairwise table
write.csv(
  pairwise_overlap_df,
  file.path(
    dir_overlap_matrix,
    "Supplementary_pairwise_overlap_matrix_genotype_heatRegime.csv"
  ),
  row.names = FALSE
)

## Plot: pairwise overlap matrix
p_pairwise_overlap_matrix <- ggplot2::ggplot(
  pairwise_overlap_df,
  ggplot2::aes(
    x = Label_1,
    y = Label_2,
    fill = Percent_of_union
  )
) +
  ggplot2::geom_tile(
    color = "white",
    linewidth = 0.8
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = Tile_label),
    size = 3.4,
    fontface = "bold",
    color = "black",
    lineheight = 0.9
  ) +
  ggplot2::facet_wrap(~ Regulation, nrow = 1) +
  ggplot2::scale_fill_gradient(
    low = "#F7F7F7",
    high = "#2166AC",
    name = "% shared\nof union"
  ) +
  ggplot2::coord_fixed() +
  ggplot2::labs(
    title = "Pairwise overlap of DEGs across genotype × heat-regime contrasts",
    subtitle = paste0(
      time_display[SAMPLING_TIME_CHOSEN],
      " — numbers indicate shared DEGs and % of union"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_pub(10) +
  ggplot2::theme(
    legend.position = "right",
    strip.text = ggplot2::element_text(face = "bold", size = 12),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      face = "bold",
      size = 9
    ),
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 9
    ),
    plot.title = ggplot2::element_text(face = "bold", size = 15),
    plot.subtitle = ggplot2::element_text(size = 10)
  )

## Save PDF
ggplot2::ggsave(
  filename = file.path(
    dir_overlap_matrix,
    "Supplementary_pairwise_overlap_matrix_genotype_heatRegime.pdf"
  ),
  plot = p_pairwise_overlap_matrix,
  width = 260,
  height = 120,
  units = "mm",
  device = cairo_pdf
)

## Save SVG
ggplot2::ggsave(
  filename = file.path(
    dir_overlap_matrix,
    "Supplementary_pairwise_overlap_matrix_genotype_heatRegime.svg"
  ),
  plot = p_pairwise_overlap_matrix,
  width = 260,
  height = 120,
  units = "mm",
  device = svglite::svglite
)

cat("  Supplementary pairwise overlap matrix saved in:\n")
cat("  ", dir_overlap_matrix, "\n")
log_msg("DONE PART 5")
cat("✓ Part 5 complete\n")
