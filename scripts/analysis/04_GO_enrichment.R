############################################################
## 04_result_export_and_tables_P1_merged.R
## GO ORA, GO GSEA (+ running ES plots + ridgeplots),
## Pathway ORA — single DGEList, 4 intra-genotype contrasts
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("edgeR", "limma"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("dplyr", "tibble", "tidyr", "ggplot2", "svglite"),
          install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)

if (DO_GO_ORA || DO_GO_GSEA || DO_PATHWAY_ORA)
  load_pkgs(c("AnnotationDbi", "clusterProfiler", "enrichplot"),
            install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)

N_GSEA_RUNNING_PLOTS <- 10

##############################
## OrgDb
##############################
ensure_orgdb <- function(pkg_name, pkg_url, install_missing = FALSE) {
  if (!requireNamespace(pkg_name, quietly = TRUE)) {
    if (!install_missing) stop("Missing OrgDb: ", pkg_name)
    install.packages(pkg_url, repos = NULL, type = "source")
  }
  suppressPackageStartupMessages(library(pkg_name, character.only = TRUE))
}

get_orgdb_object <- function(pkg_name) {
  ns <- asNamespace(pkg_name)
  if (exists(pkg_name, envir = ns, inherits = FALSE)) return(get(pkg_name, envir = ns))
  for (o in ls(ns, all.names = TRUE)) {
    x <- try(get(o, envir = ns), silent = TRUE)
    if (!inherits(x, "try-error") && inherits(x, "OrgDb")) return(x)
  }
  stop("No OrgDb object found in: ", pkg_name)
}

OrgDb_obj <- NULL
if (DO_GO_ORA || DO_GO_GSEA || DO_PATHWAY_ORA) {
  ensure_orgdb(ORGDB_PKG, ORGDB_URL, install_missing = INSTALL_MISSING_PKGS)
  OrgDb_obj <- get_orgdb_object(ORGDB_PKG)
}

##############################
## Gene ID mapping
##############################
stopifnot(file.exists(map_file))
map_df <- read.csv(map_file, stringsAsFactors = FALSE) |>
  dplyr::select(my_gene_id, plant2t_id) |>
  dplyr::mutate(my_gene_id = trimws(as.character(my_gene_id)),
                plant2t_id = trimws(as.character(plant2t_id))) |>
  dplyr::filter(!is.na(my_gene_id), my_gene_id != "") |> dplyr::distinct()

##############################
## Helpers
##############################
make_geneList_logFC <- function(tt_df, map_df) {
  tt_df$Gene <- if ("Gene" %in% colnames(tt_df)) tt_df$Gene else rownames(tt_df)
  res_map <- tt_df |>
    dplyr::left_join(map_df, by = c("Gene" = "my_gene_id")) |>
    dplyr::filter(!is.na(plant2t_id), plant2t_id != "", !is.na(logFC)) |>
    dplyr::group_by(plant2t_id) |>
    dplyr::slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  geneList <- res_map$logFC
  names(geneList) <- res_map$plant2t_id
  sort(geneList, decreasing = TRUE)
}

get_up_down_ids <- function(deg_file, map_df, alpha, lfc_threshold) {
  df <- read.csv(deg_file, check.names = FALSE)
  df$FDR[is.na(df$FDR)] <- 1
  up_genes <- df |> dplyr::filter(FDR < alpha, logFC >= lfc_threshold) |> dplyr::pull(Gene) |> unique()
  dn_genes <- df |> dplyr::filter(FDR < alpha, logFC <= -lfc_threshold) |> dplyr::pull(Gene) |> unique()
  up_ids <- data.frame(my_gene_id = up_genes) |>
    dplyr::left_join(map_df, by = "my_gene_id") |> dplyr::pull(plant2t_id) |> trimws() |> unique() |> na.omit()
  dn_ids <- data.frame(my_gene_id = dn_genes) |>
    dplyr::left_join(map_df, by = "my_gene_id") |> dplyr::pull(plant2t_id) |> trimws() |> unique() |> na.omit()
  list(up_ids = up_ids, down_ids = dn_ids, up_genes = up_genes, down_genes = dn_genes)
}

contrast_display <- function(lab) {
  lab <- gsub("_T1_vs_T0", " HS-7 vs NH", lab)
  lab <- gsub("_T2_vs_T0", " HS-2 vs NH", lab)
  lab
}

##############################
## Pathway maps
##############################
prepare_pathway_maps <- function(universe_ids) {
  kt <- AnnotationDbi::keytypes(OrgDb_obj)
  if (!("GID" %in% kt)) stop("OrgDb missing keytype 'GID'")
  p2g <- AnnotationDbi::select(OrgDb_obj, keys = universe_ids,
                               columns = c("Pathway", "GID"), keytype = "GID") |>
    dplyr::filter(!is.na(Pathway), Pathway != "", !is.na(GID), GID != "") |>
    dplyr::distinct(Pathway, GID)
  ko_file <- system.file("extdata", "ko00001.PlanT2T.txt", package = ORGDB_PKG)
  if (!file.exists(ko_file)) stop("Cannot find ko00001.PlanT2T.txt")
  ko_raw <- utils::read.delim(ko_file, header = TRUE, sep = "\t", quote = "",
                              stringsAsFactors = FALSE, check.names = FALSE)
  id_col   <- intersect(c("pathway_id", "Pathway", "pathway", "ID"), colnames(ko_raw))[1]
  name_col <- intersect(c("level3", "Name", "name", "description"), colnames(ko_raw))[1]
  p2n <- ko_raw |>
    dplyr::transmute(Pathway = trimws(as.character(.data[[id_col]])),
                     Name = trimws(as.character(.data[[name_col]]))) |>
    dplyr::filter(!is.na(Pathway), Pathway != "", !is.na(Name), Name != "") |> dplyr::distinct()
  p2n_full <- data.frame(Pathway = unique(p2g$Pathway)) |>
    dplyr::left_join(p2n, by = "Pathway") |>
    dplyr::mutate(Name = dplyr::if_else(is.na(Name) | Name == "", Pathway, Name)) |>
    dplyr::distinct(Pathway, Name)
  list(pathway2gene = p2g, pathway2name_full = p2n_full)
}

##############################
## Main
##############################
pattern_run <- paste0("^", SAMPLING_TIME_CHOSEN, "_Merged_BothGenotypes_")
main_dir <- find_latest_complete_run(base_out, pattern_run,
                                     required_relpaths = c("01_edgeR_fit", "05_DEG_Contrasts/DEG_Tables"))

y <- readRDS(file.path(main_dir, "01_edgeR_fit",
                       paste0("dge_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")))

dir_a4     <- file.path(main_dir, "06_Enrichment_PlantT2T")
dir_lists  <- file.path(dir_a4, "01_GeneLists")
dir_enrich <- file.path(dir_a4, "02_Enrichment")
dir.create(dir_lists, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_enrich, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(dir_a4, "pipeline_part4.log"))
log_msg("START PART 4")

universe_map <- data.frame(my_gene_id = rownames(y), stringsAsFactors = FALSE) |>
  dplyr::left_join(map_df, by = "my_gene_id")
universe_ids <- universe_map$plant2t_id |> unique() |> na.omit()
log_msg("Universe: ", nrow(y), " expressed, ", length(universe_ids), " mapped")
writeLines(universe_ids, con = file.path(dir_a4, "Universe_PlantT2T.txt"))

pathway2gene <- NULL; pathway2name_full <- NULL
if (DO_PATHWAY_ORA) {
  tmp <- prepare_pathway_maps(universe_ids)
  pathway2gene <- tmp$pathway2gene; pathway2name_full <- tmp$pathway2name_full
}

dir_deg <- file.path(main_dir, "05_DEG_Contrasts", "DEG_Tables")
deg_files <- list.files(dir_deg, pattern = "^DEG_[^S].*\\.csv$", full.names = TRUE)
keep <- !grepl("summary|SIGNIFICANT|LRT", basename(deg_files))
deg_files <- deg_files[keep]
contrast_labels <- sub("^DEG_(.*)\\.csv$", "\\1", basename(deg_files))
log_msg("Contrasts: ", paste(contrast_labels, collapse = ", "))

for (i in seq_along(contrast_labels)) {
  lab <- contrast_labels[i]
  deg_f <- deg_files[i]
  lab_disp <- contrast_display(lab)
  log_msg("---- ", lab)

  ud <- get_up_down_ids(deg_f, map_df, alpha, lfc_threshold)

  writeLines(sort(ud$up_genes), file.path(dir_lists, paste0("UpGenes_", lab, "_myIDs.txt")))
  writeLines(sort(ud$down_genes), file.path(dir_lists, paste0("DownGenes_", lab, "_myIDs.txt")))
  writeLines(sort(as.character(ud$up_ids)), file.path(dir_lists, paste0("UpGenes_", lab, "_PlantT2T.txt")))
  writeLines(sort(as.character(ud$down_ids)), file.path(dir_lists, paste0("DownGenes_", lab, "_PlantT2T.txt")))

  if (length(ud$up_genes) > 0)
    write.csv(data.frame(my_gene_id = ud$up_genes) |> dplyr::left_join(map_df, by = "my_gene_id") |> dplyr::distinct(),
              file.path(dir_lists, paste0("UpGenes_", lab, "_mapping.csv")), row.names = FALSE)
  if (length(ud$down_genes) > 0)
    write.csv(data.frame(my_gene_id = ud$down_genes) |> dplyr::left_join(map_df, by = "my_gene_id") |> dplyr::distinct(),
              file.path(dir_lists, paste0("DownGenes_", lab, "_mapping.csv")), row.names = FALSE)

  ## GO ORA
  if (DO_GO_ORA) {
    run_go_ora <- function(gene_ids, direction, ont) {
      if (length(gene_ids) < 10) return(invisible(NULL))
      ego <- suppressMessages(clusterProfiler::enrichGO(gene = gene_ids, universe = universe_ids,
                                                        OrgDb = OrgDb_obj, keyType = "GID", ont = ont, pAdjustMethod = "BH",
                                                        pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = FALSE))
      out_dir <- file.path(dir_enrich, "GO_ORA", lab, ont, direction)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      ego_df <- as.data.frame(ego)
      write.csv(ego_df, file.path(out_dir, paste0("enrichGO_", ont, "_", direction, ".csv")), row.names = FALSE)
      if (nrow(ego_df) == 0) return(invisible(NULL))
      p <- enrichplot::dotplot(ego, showCategory = GO_SHOWCATEGORY) +
        ggplot2::labs(title = paste0("GO ORA (", ont, ") — ", lab_disp, " — ", direction)) + theme_pub(10)
      save_figure(p, file.path(out_dir, paste0("Dotplot_GO_ORA_", ont, "_", direction)), 183, 120)
    }
    for (ont in GO_ONT_LIST) { run_go_ora(ud$up_ids, "Up", ont); run_go_ora(ud$down_ids, "Down", ont) }
  }

  ## GO GSEA + Running ES + Ridge
  if (DO_GO_GSEA) {
    tt_df <- read.csv(deg_f, check.names = FALSE)
    geneList <- make_geneList_logFC(tt_df, map_df)
    if (length(geneList) >= 200) {
      for (ont in GO_ONT_LIST) {
        out_dir <- file.path(dir_enrich, "GO_GSEA", lab, ont)
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        gse <- suppressMessages(clusterProfiler::gseGO(geneList = geneList, OrgDb = OrgDb_obj,
                                                       keyType = "GID", ont = ont, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500,
                                                       eps = 0, pvalueCutoff = 0.05, verbose = FALSE))
        gse_df <- as.data.frame(gse)
        write.csv(gse_df, file.path(out_dir, paste0("gseGO_", ont, ".csv")), row.names = FALSE)
        if (nrow(gse_df) == 0) next

        ## Dotplot
        p1 <- enrichplot::dotplot(gse, showCategory = GO_SHOWCATEGORY) +
          ggplot2::labs(title = paste0("GO GSEA (", ont, ") — ", lab_disp)) + theme_pub(10)
        save_figure(p1, file.path(out_dir, paste0("Dotplot_gseGO_", ont)), 183, 120)

        ## Running ES — individual
        n_to_plot <- min(N_GSEA_RUNNING_PLOTS, nrow(gse_df))
        dir_running <- file.path(out_dir, "Running_Score")
        dir.create(dir_running, recursive = TRUE, showWarnings = FALSE)
        for (k in seq_len(n_to_plot)) {
          term_name <- gse_df$Description[k]
          if (is.na(term_name) || term_name == "") term_name <- gse_df$ID[k]
          safe_name <- gsub("[^A-Za-z0-9_]", "_", substr(term_name, 1, 40))
          tryCatch({
            p_run <- enrichplot::gseaplot2(gse, geneSetID = k, title = paste0(lab_disp, " — ", term_name),
                                           pvalue_table = TRUE, ES_geom = "line")
            ggplot2::ggsave(file.path(dir_running, paste0("RunningES_", ont, "_", k, "_", safe_name, ".pdf")),
                            p_run, width = 8, height = 5.5, units = "in", bg = "white")
            ggplot2::ggsave(file.path(dir_running, paste0("RunningES_", ont, "_", k, "_", safe_name, ".png")),
                            p_run, width = 8, height = 5.5, units = "in", dpi = 400, bg = "white")
          }, error = function(e) message("  RunningES failed k=", k, ": ", conditionMessage(e)))
        }

        ## Running ES — combined top 3
        if (nrow(gse_df) >= 2) {
          n_combo <- min(3, nrow(gse_df))
          tryCatch({
            p_multi <- enrichplot::gseaplot2(gse, geneSetID = seq_len(n_combo), pvalue_table = TRUE,
                                             ES_geom = "line", title = paste0("Top ", n_combo, " — ", lab_disp, " (", ont, ")"))
            ggplot2::ggsave(file.path(out_dir, paste0("RunningES_Top", n_combo, "_", ont, ".pdf")),
                            p_multi, width = 10, height = 6, units = "in", bg = "white")
            ggplot2::ggsave(file.path(out_dir, paste0("RunningES_Top", n_combo, "_", ont, ".png")),
                            p_multi, width = 10, height = 6, units = "in", dpi = 400, bg = "white")
          }, error = function(e) message("  Multi RunningES failed: ", conditionMessage(e)))
        }

        ## Ridgeplot
        if (nrow(gse_df) >= 2) {
          tryCatch({
            p_ridge <- enrichplot::ridgeplot(gse, showCategory = min(20, nrow(gse_df))) +
              ggplot2::labs(title = paste0("GSEA ridgeplot — ", lab_disp, " (", ont, ")"),
                            x = expression(log[2]~fold~change)) + theme_pub(9)
            save_figure(p_ridge, file.path(out_dir, paste0("Ridgeplot_gseGO_", ont)), 220, 180)
          }, error = function(e) message("  Ridgeplot failed: ", conditionMessage(e)))
        }
        log_msg("  GSEA ", ont, ": ", nrow(gse_df), " sig, ", n_to_plot, " ES plots")
      }
    } else { log_msg("  GSEA skipped (geneList < 200)") }
  }

  ## Pathway ORA
  if (DO_PATHWAY_ORA && !is.null(pathway2gene)) {
    run_pathway_ora <- function(gene_ids, direction) {
      if (length(gene_ids) < 10) return(invisible(NULL))
      enr <- suppressMessages(clusterProfiler::enricher(gene = gene_ids, universe = universe_ids,
                                                        TERM2GENE = pathway2gene, TERM2NAME = pathway2name_full,
                                                        pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, minGSSize = 5))
      out_dir <- file.path(dir_enrich, "Pathway_ORA", lab, direction)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      enr_df <- as.data.frame(enr)
      write.csv(enr_df, file.path(out_dir, paste0("Pathway_ORA_", direction, ".csv")), row.names = FALSE)
      if (nrow(enr_df) == 0) return(invisible(NULL))
      p <- enrichplot::dotplot(enr, showCategory = GO_SHOWCATEGORY) +
        ggplot2::labs(title = paste0("Pathway ORA — ", lab_disp, " — ", direction)) + theme_pub(10)
      save_figure(p, file.path(out_dir, paste0("Dotplot_Pathway_", direction)), 183, 120)
    }
    run_pathway_ora(ud$up_ids, "Up"); run_pathway_ora(ud$down_ids, "Down")
  }
  log_msg("---- DONE: ", lab)
}

sink(file.path(dir_a4, "sessionInfo.txt")); print(sessionInfo()); sink()
log_msg("DONE PART 4")
cat("✓ Part 4 complete\n")
