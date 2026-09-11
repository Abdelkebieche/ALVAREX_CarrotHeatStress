############################################################
## 04b_TF_and_heat_stress_analysis_P1_merged.R
## TF expression — single DGEList, both genotypes
##
## Heatmap columns: ROBILA_T0 | ROBILA_T1 | ROBILA_T2 |
##                  PRESTO_T0 | PRESTO_T1 | PRESTO_T2
## DE from 4 intra-genotype contrasts
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("edgeR"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("dplyr", "tibble", "tidyr", "ggplot2", "pheatmap", "svglite"),
          install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)
if (!requireNamespace("RColorBrewer", quietly = TRUE)) install.packages("RColorBrewer")
library(RColorBrewer)
if (!requireNamespace("matrixStats", quietly = TRUE)) install.packages("matrixStats")

##############################
## Config
##############################
ANNOT_FILE <- annotation_file

FOCUS_FAMILIES <- c("HSF", "AP2/ERF", "ERF", "DREB",
                    "WRKY", "MYB", "MYB-related",
                    "NAC", "bHLH", "bZIP",
                    "C2H2", "HD-ZIP", "GRAS",
                    "Trihelix", "TCP", "GATA")

HSP_KEYWORDS <- c("heat shock protein", "HSP", "Hsp", "hsp",
                  "small heat", "sHSP", "ClpB", "DnaJ", "DnaK",
                  "chaperonin", "GroEL", "GroES", "heat shock cognate")

HEATMAP_MAX_GENES    <- 100
HEATMAP_ZSCORE_CLAMP <- 2

##############################
## Annotation + mapping
##############################
annot <- read.delim(ANNOT_FILE, header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE, quote = "", check.names = FALSE)
colnames(annot) <- trimws(colnames(annot))
annot$is_TF <- !is.na(annot$tf_type) & trimws(annot$tf_type) != ""
annot$TF_family <- trimws(annot$tf_family)
annot$TF_family[is.na(annot$TF_family) | annot$TF_family == ""] <- NA_character_
annot$func_clean <- ifelse(is.na(annot[["function"]]), "", annot[["function"]])
annot$is_HSP <- grepl(paste(HSP_KEYWORDS, collapse = "|"), annot$func_clean, ignore.case = TRUE)
annot$is_HSF <- grepl("heat shock factor|heat stress transcription|HSF",
                      annot$func_clean, ignore.case = TRUE) |
  (!is.na(annot$TF_family) & annot$TF_family == "HSF")

stopifnot(file.exists(map_file))
map_df <- read.csv(map_file, stringsAsFactors = FALSE) |>
  dplyr::select(my_gene_id, plant2t_id) |>
  dplyr::mutate(my_gene_id = trimws(as.character(my_gene_id)),
                plant2t_id = trimws(as.character(plant2t_id))) |>
  dplyr::filter(!is.na(my_gene_id), my_gene_id != "") |>
  dplyr::distinct()

annot_map <- annot |>
  dplyr::select(gene_ID, is_TF, TF_family, is_HSP, is_HSF, func_clean) |>
  dplyr::inner_join(map_df, by = c("gene_ID" = "plant2t_id")) |>
  dplyr::distinct(my_gene_id, .keep_all = TRUE)

cat("  TFs mapped:", sum(annot_map$is_TF), " | HSPs:", sum(annot_map$is_HSP), "\n")

##############################
## Heatmap function — 6 GenoTemp columns
##############################
make_heatmap_merged <- function(gene_ids, logcpm, meta2, groups_order,
                                title_str, file_base,
                                row_annot_df = NULL, row_annot_colors = NULL,
                                show_rownames = FALSE,
                                max_genes = HEATMAP_MAX_GENES,
                                clamp = HEATMAP_ZSCORE_CLAMP) {
  genes_in <- intersect(gene_ids, rownames(logcpm))
  if (length(genes_in) < 2) { cat("    Skip (<2 genes)\n"); return(invisible(NULL)) }

  if (length(genes_in) > max_genes) {
    rv <- matrixStats::rowVars(logcpm[genes_in, , drop = FALSE])
    genes_in <- genes_in[order(rv, decreasing = TRUE)[seq_len(max_genes)]]
  }

  group_means <- sapply(groups_order, function(g) {
    samps <- meta2$Sample[meta2$GenoTemp == g]
    if (length(samps) == 0) return(rep(NA, length(genes_in)))
    rowMeans(logcpm[genes_in, samps, drop = FALSE])
  })
  if (!is.matrix(group_means))
    group_means <- matrix(group_means, nrow = 1, dimnames = list(genes_in[1], groups_order))

  # Display labels for columns
  disp_names <- sapply(colnames(group_means), function(g) {
    parts <- strsplit(g, "_")[[1]]
    paste0(parts[1], "_", temp_display[parts[2]])
  })
  colnames(group_means) <- disp_names

  mat_z <- zscore_rows(group_means)
  mat_z[mat_z >  clamp] <-  clamp
  mat_z[mat_z < -clamp] <- -clamp

  ann_col <- data.frame(
    Genotype    = sub("_.*$", "", colnames(mat_z)),
    Temperature = sub("^[^_]+_", "", colnames(mat_z)),
    row.names = colnames(mat_z)
  )
  ann_colors <- list(
    Genotype    = geno_colors,
    Temperature = setNames(temp_colors, temp_display)
  )
  if (!is.null(row_annot_df)) {
    row_annot_df <- row_annot_df[rownames(mat_z), , drop = FALSE]
    ann_colors <- c(ann_colors, row_annot_colors)
  }

  save_pheatmap_safe(
    mat = mat_z, annotation_col = ann_col, annotation_colors = ann_colors,
    file_base = file_base, colors = hm_cols,
    breaks = seq(-clamp, clamp, length.out = length(hm_cols) + 1),
    main = title_str,
    show_rownames = show_rownames & (nrow(mat_z) <= 60),
    cluster_cols = FALSE, write_pdf = TRUE, write_png = FALSE
  )
  write.csv(data.frame(Gene = rownames(mat_z), mat_z, check.names = FALSE),
            paste0(file_base, "_zscore.csv"), row.names = FALSE)
  write.csv(data.frame(Gene = rownames(group_means), group_means, check.names = FALSE),
            paste0(file_base, "_meanLogCPM.csv"), row.names = FALSE)
  cat("    Heatmap:", nrow(mat_z), "genes\n")
  invisible(mat_z)
}

make_tf_row_annot <- function(gene_ids, annot_map) {
  info <- annot_map |> dplyr::filter(my_gene_id %in% gene_ids) |>
    dplyr::select(my_gene_id, TF_family) |>
    dplyr::distinct(my_gene_id, .keep_all = TRUE)
  df <- data.frame(Family = info$TF_family[match(gene_ids, info$my_gene_id)],
                   row.names = gene_ids)
  df$Family[is.na(df$Family)] <- "—"
  fams <- sort(unique(df$Family)); n <- length(fams)
  pal <- if (n <= 12) brewer.pal(max(3, n), "Set3")[seq_len(n)]
  else grDevices::colorRampPalette(brewer.pal(12, "Set3"))(n)
  list(df = df, colors = list(Family = setNames(pal, fams)))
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
meta2  <- y$samples; meta2$Sample <- rownames(meta2)

# Rebuild GenoTemp if not in samples
if (!"GenoTemp" %in% colnames(meta2))
  meta2$GenoTemp <- paste(meta2$Genotype, meta2$Temperature, sep = "_")

groups_order <- HEATMAP_GROUPS_ORDER[HEATMAP_GROUPS_ORDER %in% unique(meta2$GenoTemp)]

## Output dirs
dir_out   <- file.path(main_dir, "09_TF_HeatStress")
dir_pan   <- file.path(dir_out, "01_TF_Panorama")
dir_foc   <- file.path(dir_out, "02_Focus_Families")
dir_hsp   <- file.path(dir_out, "03_HSP_Chaperones")
dir_quant <- file.path(dir_out, "04_Quantitative_Summary")
for (d in c(dir_pan, dir_foc, dir_hsp, dir_quant))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(dir_out, "pipeline_04b.log"))
log_msg("START 04b")

## DEG tables (4 contrasts)
dir_deg <- file.path(main_dir, "05_DEG_Contrasts", "DEG_Tables")
deg_files <- list.files(dir_deg, pattern = "^DEG_[^S].*\\.csv$", full.names = TRUE)
deg_files <- deg_files[!grepl("summary|SIGNIFICANT|LRT", basename(deg_files))]
contrast_labels <- sub("^DEG_(.*)\\.csv$", "\\1", basename(deg_files))

all_deg <- lapply(seq_along(contrast_labels), function(i) {
  df <- read.csv(deg_files[i], check.names = FALSE)
  df$FDR[is.na(df$FDR)] <- 1
  if (!"Gene" %in% colnames(df)) df$Gene <- rownames(df)
  df$Contrast <- contrast_labels[i]
  df <- make_status(df, alpha, lfc_threshold)
  df |> dplyr::left_join(
    annot_map |> dplyr::select(my_gene_id, is_TF, TF_family, is_HSP, is_HSF, func_clean),
    by = c("Gene" = "my_gene_id")) |>
    dplyr::mutate(is_TF = ifelse(is.na(is_TF), FALSE, is_TF),
                  is_HSP = ifelse(is.na(is_HSP), FALSE, is_HSP),
                  is_HSF = ifelse(is.na(is_HSF), FALSE, is_HSF))
}) |> dplyr::bind_rows()

all_sig <- all_deg |> dplyr::filter(Status %in% c("Up", "Down"))
cat("  DE genes:", length(unique(all_sig$Gene)),
    " | DE TFs:", length(unique(all_sig$Gene[all_sig$is_TF])), "\n")

############################################################
## PHASE 1: PANORAMA
############################################################
all_tf_ids <- unique(annot_map$my_gene_id[annot_map$is_TF])
expressed_tf_ids <- intersect(all_tf_ids, rownames(logcpm))
de_tf_ids <- unique(all_sig$Gene[all_sig$is_TF])

# Census
census <- annot_map |> dplyr::filter(is_TF) |>
  dplyr::distinct(my_gene_id, TF_family) |> dplyr::count(TF_family, name = "n_genome") |>
  dplyr::left_join(annot_map |> dplyr::filter(is_TF, my_gene_id %in% rownames(logcpm)) |>
                     dplyr::distinct(my_gene_id, TF_family) |> dplyr::count(TF_family, name = "n_expressed"), by = "TF_family") |>
  dplyr::left_join(all_sig |> dplyr::filter(is_TF) |> dplyr::distinct(Gene, TF_family) |>
                     dplyr::count(TF_family, name = "n_DE"), by = "TF_family") |>
  dplyr::left_join(all_sig |> dplyr::filter(is_TF, Status == "Up") |> dplyr::distinct(Gene, TF_family) |>
                     dplyr::count(TF_family, name = "n_Up"), by = "TF_family") |>
  dplyr::left_join(all_sig |> dplyr::filter(is_TF, Status == "Down") |> dplyr::distinct(Gene, TF_family) |>
                     dplyr::count(TF_family, name = "n_Down"), by = "TF_family") |>
  dplyr::mutate(dplyr::across(dplyr::starts_with("n_"), ~ tidyr::replace_na(., 0L)),
                pct_DE = round(100 * n_DE / n_expressed, 1)) |>
  dplyr::arrange(desc(n_DE))

write.csv(census, file.path(dir_pan, "TF_census_full.csv"), row.names = FALSE)

# Barplot
top_fam <- census |> dplyr::filter(n_DE > 0) |> dplyr::slice_head(n = 25) |> dplyr::pull(TF_family)
if (length(top_fam) > 0) {
  bar_data <- census |> dplyr::filter(TF_family %in% top_fam) |>
    dplyr::select(TF_family, n_Up, n_Down) |>
    tidyr::pivot_longer(c(n_Up, n_Down), names_to = "Direction", values_to = "n") |>
    dplyr::mutate(Direction = factor(ifelse(Direction == "n_Up", "Up", "Down"), levels = c("Down", "Up")),
                  TF_family = factor(TF_family, levels = rev(top_fam)))
  p_census <- ggplot2::ggplot(bar_data, ggplot2::aes(x = TF_family, y = n, fill = Direction)) +
    ggplot2::geom_col(position = "stack", width = 0.7, alpha = 0.9, colour = "white", linewidth = 0.2) +
    ggplot2::geom_text(data = census |> dplyr::filter(TF_family %in% top_fam) |>
                         dplyr::mutate(TF_family = factor(TF_family, levels = rev(top_fam))),
                       ggplot2::aes(x = TF_family, y = n_DE + 0.5, label = paste0(n_DE, "/", n_expressed)),
                       inherit.aes = FALSE, hjust = -0.1, size = 2.5, colour = "grey30") +
    ggplot2::scale_fill_manual(values = ud_colors) + ggplot2::coord_flip() +
    ggplot2::labs(title = "DE transcription factors by family",
                  subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN], " | both genotypes"),
                  x = NULL, y = "Number of DE TFs", fill = NULL) + theme_pub(10)
  save_figure(p_census, file.path(dir_pan, "TF_census_barplot"), w_mm = 220, h_mm = 200)
}

# Heatmaps — ALL TFs, DE TFs
ra <- make_tf_row_annot(expressed_tf_ids, annot_map)
make_heatmap_merged(expressed_tf_ids, logcpm, meta2, groups_order,
                    title_str = paste0("All expressed TFs (top ", HEATMAP_MAX_GENES, ", ", time_display[SAMPLING_TIME_CHOSEN], ")"),
                    file_base = file.path(dir_pan, "Heatmap_ALL_TFs_expressed"),
                    row_annot_df = ra$df, row_annot_colors = ra$colors)

if (length(de_tf_ids) >= 2) {
  ra_de <- make_tf_row_annot(de_tf_ids, annot_map)
  make_heatmap_merged(de_tf_ids, logcpm, meta2, groups_order,
                      title_str = paste0("DE Transcription Factors (", length(de_tf_ids), ", ", time_display[SAMPLING_TIME_CHOSEN], ")"),
                      file_base = file.path(dir_pan, "Heatmap_DE_TFs"),
                      row_annot_df = ra_de$df, row_annot_colors = ra_de$colors,
                      show_rownames = (length(de_tf_ids) <= 60))
}

# Per-contrast TF counts
tf_per_ct <- all_sig |> dplyr::filter(is_TF) |>
  dplyr::count(Contrast, TF_family, Status, name = "n")
write.csv(tf_per_ct, file.path(dir_pan, "TF_per_contrast.csv"), row.names = FALSE)

if (nrow(tf_per_ct) > 0) {
  top15 <- tf_per_ct |> dplyr::group_by(TF_family) |>
    dplyr::summarise(tot = sum(n), .groups = "drop") |>
    dplyr::arrange(desc(tot)) |> dplyr::slice_head(n = 15) |> dplyr::pull(TF_family)
  p_tf_ct <- ggplot2::ggplot(
    tf_per_ct |> dplyr::filter(TF_family %in% top15) |>
      dplyr::mutate(Status = factor(Status, levels = c("Down", "Up"))),
    ggplot2::aes(x = TF_family, y = n, fill = Status)) +
    ggplot2::geom_col(position = "stack", width = 0.7, alpha = 0.9) +
    ggplot2::facet_wrap(~ Contrast, scales = "free_y") +
    ggplot2::scale_fill_manual(values = ud_colors) + ggplot2::coord_flip() +
    ggplot2::labs(title = "DE TFs per contrast & family",
                  subtitle = time_display[SAMPLING_TIME_CHOSEN],
                  x = NULL, y = "Count", fill = NULL) + theme_pub(9)
  save_figure(p_tf_ct, file.path(dir_pan, "TF_per_contrast_barplot"), w_mm = 300, h_mm = 220)
}

############################################################
## PHASE 2: FOCUS FAMILIES
############################################################
available_families <- unique(annot_map$TF_family[annot_map$is_TF])
focus_present <- FOCUS_FAMILIES[FOCUS_FAMILIES %in% available_families]

for (fam in focus_present) {
  cat("  Family:", fam, "\n")
  dir_fam <- file.path(dir_foc, gsub("/", "-", fam))
  dir.create(dir_fam, recursive = TRUE, showWarnings = FALSE)

  fam_all  <- annot_map$my_gene_id[annot_map$is_TF & annot_map$TF_family == fam]
  fam_expr <- intersect(fam_all, rownames(logcpm))
  fam_de   <- intersect(fam_all, unique(all_sig$Gene))

  # Expression table
  fam_info <- annot_map |> dplyr::filter(my_gene_id %in% fam_all) |>
    dplyr::select(my_gene_id, gene_ID, TF_family, func_clean)
  if (length(fam_expr) > 0) {
    expr_mat <- sapply(groups_order, function(g) {
      samps <- meta2$Sample[meta2$GenoTemp == g]
      if (length(samps) == 0) return(rep(NA, length(fam_expr)))
      rowMeans(logcpm[fam_expr, samps, drop = FALSE])
    })
    if (!is.matrix(expr_mat)) expr_mat <- matrix(expr_mat, nrow = 1, dimnames = list(fam_expr[1], groups_order))
    fam_info <- fam_info |> dplyr::left_join(
      as.data.frame(expr_mat) |> tibble::rownames_to_column("my_gene_id"), by = "my_gene_id")
  }
  fam_de_st <- all_deg |> dplyr::filter(Gene %in% fam_all) |>
    dplyr::select(Gene, Contrast, logFC, FDR, Status)
  write.csv(fam_info, file.path(dir_fam, paste0(fam, "_expression.csv")), row.names = FALSE)
  write.csv(fam_de_st, file.path(dir_fam, paste0(fam, "_DE_per_contrast.csv")), row.names = FALSE)

  make_heatmap_merged(fam_expr, logcpm, meta2, groups_order,
                      title_str = paste0(fam, " — all expressed (", length(fam_expr), "/", length(fam_all), ")"),
                      file_base = file.path(dir_fam, paste0("Heatmap_ALL_", gsub("/", "-", fam))),
                      show_rownames = (length(fam_expr) <= 50), max_genes = 80)

  if (length(fam_de) >= 2)
    make_heatmap_merged(fam_de, logcpm, meta2, groups_order,
                        title_str = paste0(fam, " — DE only (", length(fam_de), ")"),
                        file_base = file.path(dir_fam, paste0("Heatmap_DE_", gsub("/", "-", fam))),
                        show_rownames = TRUE, max_genes = 60)

  fam_sig <- fam_de_st |> dplyr::filter(Status %in% c("Up", "Down"))
  if (nrow(fam_sig) > 0 && length(unique(fam_sig$Gene)) <= 40) {
    p_fc <- ggplot2::ggplot(fam_sig, ggplot2::aes(x = Gene, y = logFC, fill = Status)) +
      ggplot2::geom_col(width = 0.7, alpha = 0.9) +
      ggplot2::facet_wrap(~ Contrast, scales = "free_x") +
      ggplot2::scale_fill_manual(values = ud_colors) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
      ggplot2::coord_flip() +
      ggplot2::labs(title = paste0(fam, " — logFC"), x = NULL,
                    y = expression(log[2]~fold~change), fill = NULL) + theme_pub(9)
    save_figure(p_fc, file.path(dir_fam, paste0("LogFC_", gsub("/", "-", fam))), 260, 180)
  }
}

############################################################
## PHASE 3: HSP / Chaperones
############################################################
all_hsp <- unique(annot_map$my_gene_id[annot_map$is_HSP])
hsp_expr <- intersect(all_hsp, rownames(logcpm))
hsp_de <- intersect(all_hsp, unique(all_sig$Gene))

write.csv(annot_map |> dplyr::filter(is_HSP) |> dplyr::select(my_gene_id, gene_ID, func_clean),
          file.path(dir_hsp, "HSP_all_genes.csv"), row.names = FALSE)
write.csv(all_deg |> dplyr::filter(Gene %in% all_hsp) |> dplyr::select(Gene, Contrast, logFC, FDR, Status),
          file.path(dir_hsp, "HSP_DE_per_contrast.csv"), row.names = FALSE)

make_heatmap_merged(hsp_expr, logcpm, meta2, groups_order,
                    title_str = paste0("HSP/chaperones — all expressed (", length(hsp_expr), ")"),
                    file_base = file.path(dir_hsp, "Heatmap_ALL_HSPs"),
                    show_rownames = (length(hsp_expr) <= 50), max_genes = 100)
if (length(hsp_de) >= 2)
  make_heatmap_merged(hsp_de, logcpm, meta2, groups_order,
                      title_str = paste0("HSP/chaperones — DE (", length(hsp_de), ")"),
                      file_base = file.path(dir_hsp, "Heatmap_DE_HSPs"),
                      show_rownames = TRUE, max_genes = 80)

############################################################
## PHASE 4: Summary
############################################################
grand <- data.frame(
  Sampling = SAMPLING_TIME_CHOSEN, n_contrasts = length(contrast_labels),
  DE_total = length(unique(all_sig$Gene)),
  TFs_genome = length(all_tf_ids), TFs_expressed = length(expressed_tf_ids),
  TFs_DE = length(de_tf_ids),
  TF_families_DE = length(unique(na.omit(all_sig$TF_family[all_sig$is_TF]))),
  HSPs_DE = length(hsp_de)
)
write.csv(grand, file.path(dir_quant, "GRAND_SUMMARY.csv"), row.names = FALSE)

# Cross-contrast heatmap
cross_mat <- all_sig |> dplyr::filter(is_TF) |>
  dplyr::count(TF_family, Contrast) |>
  tidyr::pivot_wider(names_from = Contrast, values_from = n, values_fill = 0) |>
  tibble::column_to_rownames("TF_family") |> as.matrix()
if (nrow(cross_mat) >= 2 && ncol(cross_mat) >= 2) {
  grDevices::pdf(file.path(dir_quant, "Heatmap_TF_counts_per_contrast.pdf"), width = 10, height = 8)
  pheatmap::pheatmap(cross_mat, display_numbers = TRUE, number_format = "%d",
                     color = grDevices::colorRampPalette(c("white", "#FEE0D2", "#DE2D26"))(50),
                     cluster_cols = FALSE, main = "DE TF count per family × contrast", fontsize = 9, border_color = "grey90")
  grDevices::dev.off()
}

sink(file.path(dir_out, "sessionInfo_04b.txt")); print(sessionInfo()); sink()
log_msg("DONE 04b")
cat("✓ Part 04b complete\n")
