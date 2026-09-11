############################################################
## 03_edgeR_differential_analysis_P1_merged.R
## Cell-means model → 4 intra-genotype contrasts:
##   ROBILA: T1 vs T0, T2 vs T0
##   PRESTO: T1 vs T0, T2 vs T0
## No genotype differential.
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("edgeR", "limma"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("dplyr", "ggplot2", "svglite"), install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)

##############################
## Contrast runner
##############################
run_one_contrast <- function(fit, contrast_vec, label, dir_deg, dir_vol,
                             alpha, lfc_threshold, deg_colors) {
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast_vec)
  tt  <- edgeR::topTags(qlf, n = Inf, sort.by = "PValue")$table
  tt$Gene <- rownames(tt)
  tt <- make_status(tt, alpha, lfc_threshold)
  tt$Contrast <- label
  tt <- tt |> dplyr::arrange(FDR)

  utils::write.csv(tt, file.path(dir_deg, paste0("DEG_", label, ".csv")),
                   row.names = FALSE)
  sig <- tt |> dplyr::filter(FDR < alpha, abs(logFC) >= lfc_threshold)
  utils::write.csv(sig, file.path(dir_deg, paste0("DEG_SIGNIFICANT_", label, ".csv")),
                   row.names = FALSE)

  p <- plot_volcano(tt, label, alpha, lfc_threshold, deg_colors)
  save_figure(p, file.path(dir_vol, paste0("Volcano_", label)),
              w_mm = FIG_W, h_mm = FIG_H)

  tt |> dplyr::count(Status) |> dplyr::mutate(Contrast = label)
}

##############################
## Load fit
##############################
pattern_run <- paste0("^", SAMPLING_TIME_CHOSEN, "_Merged_BothGenotypes_")
main_dir <- find_latest_run_dir(base_out, pattern = pattern_run)

dir_fit <- file.path(main_dir, "01_edgeR_fit")
fit <- readRDS(file.path(dir_fit, paste0("fit_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))
y   <- readRDS(file.path(dir_fit, paste0("dge_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))

out_dir <- file.path(main_dir, "05_DEG_Contrasts")
dir_deg <- file.path(out_dir, "DEG_Tables")
dir_vol <- file.path(out_dir, "Volcano")
dir.create(dir_deg, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_vol, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(out_dir, "pipeline_part3.log"))
log_msg("START PART 3 — cell-means contrasts")

dc <- colnames(fit$design)
writeLines(dc, con = file.path(dir_deg, "design_colnames_used.txt"))
log_msg("Design columns: ", paste(dc, collapse = ", "))

##############################
## Build contrasts
##############################
## Cell-means: columns are GenoTempROBILA_T0, GenoTempROBILA_T1, ...
## Contrast = group1 - group2
make_contrast <- function(design, pos_col, neg_col) {
  cv <- numeric(ncol(design))
  names(cv) <- colnames(design)
  cv[pos_col] <-  1
  cv[neg_col] <- -1
  cv
}

## Find column by pattern
find_col <- function(dc, ...) {
  for (pat in c(...)) {
    hit <- dc[grepl(pat, dc)]
    if (length(hit) == 1) return(hit)
  }
  NA_character_
}

## Identify columns
col_ROB_T0 <- find_col(dc, "ROBILA_T0")
col_ROB_T1 <- find_col(dc, "ROBILA_T1")
col_ROB_T2 <- find_col(dc, "ROBILA_T2")
col_PRE_T0 <- find_col(dc, "PRESTO_T0")
col_PRE_T1 <- find_col(dc, "PRESTO_T1")
col_PRE_T2 <- find_col(dc, "PRESTO_T2")

log_msg("Columns found:")
log_msg("  ROBILA: T0=", col_ROB_T0, " T1=", col_ROB_T1, " T2=", col_ROB_T2)
log_msg("  PRESTO: T0=", col_PRE_T0, " T1=", col_PRE_T1, " T2=", col_PRE_T2)

all_sum <- list()

# ROBILA T1 vs T0
if (!is.na(col_ROB_T1) && !is.na(col_ROB_T0)) {
  cv <- make_contrast(fit$design, col_ROB_T1, col_ROB_T0)
  all_sum[["ROBILA_T1_vs_T0"]] <- run_one_contrast(
    fit, cv, "ROBILA_T1_vs_T0", dir_deg, dir_vol, alpha, lfc_threshold, deg_colors)
  log_msg("✓ ROBILA T1 vs T0 (HS-7 vs NH)")
}

# ROBILA T2 vs T0
if (!is.na(col_ROB_T2) && !is.na(col_ROB_T0)) {
  cv <- make_contrast(fit$design, col_ROB_T2, col_ROB_T0)
  all_sum[["ROBILA_T2_vs_T0"]] <- run_one_contrast(
    fit, cv, "ROBILA_T2_vs_T0", dir_deg, dir_vol, alpha, lfc_threshold, deg_colors)
  log_msg("✓ ROBILA T2 vs T0 (HS-2 vs NH)")
}

# PRESTO T1 vs T0
if (!is.na(col_PRE_T1) && !is.na(col_PRE_T0)) {
  cv <- make_contrast(fit$design, col_PRE_T1, col_PRE_T0)
  all_sum[["PRESTO_T1_vs_T0"]] <- run_one_contrast(
    fit, cv, "PRESTO_T1_vs_T0", dir_deg, dir_vol, alpha, lfc_threshold, deg_colors)
  log_msg("✓ PRESTO T1 vs T0 (HS-7 vs NH)")
}

# PRESTO T2 vs T0
if (!is.na(col_PRE_T2) && !is.na(col_PRE_T0)) {
  cv <- make_contrast(fit$design, col_PRE_T2, col_PRE_T0)
  all_sum[["PRESTO_T2_vs_T0"]] <- run_one_contrast(
    fit, cv, "PRESTO_T2_vs_T0", dir_deg, dir_vol, alpha, lfc_threshold, deg_colors)
  log_msg("✓ PRESTO T2 vs T0 (HS-2 vs NH)")
}

summary_df <- dplyr::bind_rows(all_sum)
utils::write.csv(summary_df, file.path(dir_deg, "DEG_summary_counts_ALL.csv"),
                 row.names = FALSE)

log_msg("DONE PART 3 — ", length(all_sum), " contrasts")
cat("✓ Part 3 complete\n")
print(summary_df)
