############################################################
## 06_final_summary_and_combined_plots_P1_merged.R
## DEG + enrichment summary, combined dotplots
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("dplyr", "tidyr", "ggplot2", "stringr", "svglite"),
          install_missing = INSTALL_MISSING_PKGS, bioc = FALSE)

HAS_GGNEWSCALE <- requireNamespace("ggnewscale", quietly = TRUE)
if (!HAS_GGNEWSCALE) message("NOTE: ggnewscale not installed — combined plots skipped")

read_if_exists <- function(path) {
  if (!file.exists(path)) return(NULL)
  read.csv(path, check.names = FALSE)
}

count_sig_terms <- function(df, pcol = "p.adjust", cutoff = 0.05) {
  if (is.null(df) || nrow(df) == 0) return(list(total = 0L, sig = 0L))
  if (!(pcol %in% names(df))) return(list(total = nrow(df), sig = NA_integer_))
  p <- df[[pcol]]
  p[is.na(p)] <- 1
  list(total = nrow(df), sig = sum(p < cutoff))
}

safe_term_col <- function(df) {
  if (is.null(df) || nrow(df) == 0) return("ID")
  for (c in c("Description", "Name", "Term")) {
    if (c %in% names(df)) return(c)
  }
  "ID"
}

contrast_display <- function(lab) {
  lab <- gsub("_T1_vs_T0", " HS-7 vs NH", lab)
  lab <- gsub("_T2_vs_T0", " HS-2 vs NH", lab)
  lab
}

pattern_run <- paste0("^", SAMPLING_TIME_CHOSEN, "_Merged_BothGenotypes_")
main_dir <- find_latest_run_dir(base_out, pattern = pattern_run)

dir_out <- file.path(main_dir, "08_FINAL_Summary")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(dir_out, "pipeline_part6.log"))

dir_deg <- file.path(main_dir, "05_DEG_Contrasts", "DEG_Tables")
if (!dir.exists(dir_deg)) stop("DEG_Tables not found")

all_contrasts <- {
  fs <- list.files(dir_deg, pattern = "^DEG_.*\\.csv$", full.names = FALSE)
  fs <- fs[!grepl("^DEG_SIGNIFICANT_|^DEG_summary_|^DEG_LRT_", fs)]
  unique(sub("^DEG_(.*)\\.csv$", "\\1", fs))
}

dir_enrich_root <- file.path(main_dir, "06_Enrichment_PlantT2T", "02_Enrichment")
HAS_ENRICH <- dir.exists(dir_enrich_root)

############################################################
## DEG summary
############################################################

deg_summary <- lapply(all_contrasts, function(ct) {
  f <- file.path(dir_deg, paste0("DEG_", ct, ".csv"))
  df <- read_if_exists(f)

  if (is.null(df)) return(NULL)

  df$FDR[is.na(df$FDR)] <- 1

  up <- sum(df$FDR < alpha & df$logFC >= lfc_threshold, na.rm = TRUE)
  dn <- sum(df$FDR < alpha & df$logFC <= -lfc_threshold, na.rm = TRUE)

  data.frame(
    Contrast = ct,
    DEG_Up = up,
    DEG_Down = dn,
    DEG_Total = up + dn
  )
}) |>
  dplyr::bind_rows()

if (nrow(deg_summary) == 0) stop("No DEG data")

############################################################
## Enrichment summary
############################################################

enrich_summary <- NULL

if (HAS_ENRICH) {
  enrich_summary <- lapply(deg_summary$Contrast, function(ct) {

    row <- data.frame(Contrast = ct)

    ## GO ORA
    root_ora <- file.path(dir_enrich_root, "GO_ORA", ct)

    if (dir.exists(root_ora)) {
      go_ora <- expand.grid(
        Ontology = GO_ONT_LIST,
        Direction = c("Up", "Down"),
        stringsAsFactors = FALSE
      ) |>
        dplyr::rowwise() |>
        dplyr::mutate(
          file = file.path(
            root_ora,
            Ontology,
            Direction,
            paste0("enrichGO_", Ontology, "_", Direction, ".csv")
          ),
          df = list(read_if_exists(file)),
          n_sig = count_sig_terms(df, "p.adjust", PADJ_CUTOFF)$sig
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
          col = paste("GO_ORA", Ontology, Direction, "sig", sep = "_")
        ) |>
        dplyr::select(col, n_sig) |>
        tidyr::pivot_wider(
          names_from = col,
          values_from = n_sig,
          values_fill = 0
        )

      row <- cbind(row, go_ora)
    }

    ## GO GSEA
    root_gse <- file.path(dir_enrich_root, "GO_GSEA", ct)

    if (dir.exists(root_gse)) {
      go_gse <- lapply(GO_ONT_LIST, function(ont) {
        f <- file.path(root_gse, ont, paste0("gseGO_", ont, ".csv"))

        data.frame(
          Ontology = ont,
          sig = count_sig_terms(read_if_exists(f), "p.adjust", PADJ_CUTOFF)$sig
        )
      }) |>
        dplyr::bind_rows() |>
        dplyr::mutate(
          col = paste("GO_GSEA", Ontology, "sig", sep = "_")
        ) |>
        dplyr::select(col, sig) |>
        tidyr::pivot_wider(
          names_from = col,
          values_from = sig,
          values_fill = 0
        )

      row <- cbind(row, go_gse)
    }

    ## Pathway ORA
    root_path <- file.path(dir_enrich_root, "Pathway_ORA", ct)

    if (dir.exists(root_path)) {
      path_c <- lapply(c("Up", "Down"), function(d) {
        f <- file.path(root_path, d, paste0("Pathway_ORA_", d, ".csv"))

        data.frame(
          Direction = d,
          sig = count_sig_terms(read_if_exists(f), "p.adjust", PADJ_CUTOFF)$sig
        )
      }) |>
        dplyr::bind_rows() |>
        dplyr::mutate(
          col = paste("Pathway_ORA", Direction, "sig", sep = "_")
        ) |>
        dplyr::select(col, sig) |>
        tidyr::pivot_wider(
          names_from = col,
          values_from = sig,
          values_fill = 0
        )

      row <- cbind(row, path_c)
    }

    row
  }) |>
    dplyr::bind_rows()
}

############################################################
## Final table
############################################################

final_tab <- deg_summary

if (!is.null(enrich_summary) && nrow(enrich_summary) > 0) {
  final_tab <- final_tab |>
    dplyr::left_join(enrich_summary, by = "Contrast")
}

final_tab$Contrast_Label <- contrast_display(final_tab$Contrast)

write.csv(
  final_tab,
  file.path(dir_out, "FINAL_summary.csv"),
  row.names = FALSE
)

############################################################
## DEG barplot
############################################################

bar_df <- final_tab |>
  dplyr::select(Contrast_Label, DEG_Up, DEG_Down) |>
  tidyr::pivot_longer(
    c(DEG_Up, DEG_Down),
    names_to = "Direction",
    values_to = "Count"
  ) |>
  dplyr::mutate(
    Direction = factor(
      ifelse(Direction == "DEG_Up", "Up", "Down"),
      levels = c("Down", "Up")
    ),
    Contrast_Label = factor(
      Contrast_Label,
      levels = unique(final_tab$Contrast_Label)
    )
  )

p_bar <- ggplot2::ggplot(
  bar_df,
  ggplot2::aes(x = Contrast_Label, y = Count, fill = Direction)
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(0.75),
    width = 0.65,
    alpha = 0.9,
    colour = "white",
    linewidth = 0.3
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = Count),
    position = ggplot2::position_dodge(0.75),
    vjust = -0.3,
    size = 2.8,
    fontface = "bold"
  ) +
  ggplot2::scale_fill_manual(values = ud_colors) +
  ggplot2::labs(
    title = "DEG summary — all contrasts",
    subtitle = paste0(
      time_display[SAMPLING_TIME_CHOSEN],
      " | FDR < ",
      alpha,
      " & |logFC| >= ",
      lfc_threshold
    ),
    x = NULL,
    y = "Number of DE genes",
    fill = NULL
  ) +
  theme_pub(10) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
  )

save_figure(
  p_bar,
  file.path(dir_out, "DEG_summary_barplot"),
  260,
  140
)

############################################################
## Combined enrichment plots
############################################################

if (HAS_ENRICH && HAS_GGNEWSCALE) {

  suppressPackageStartupMessages(library(ggnewscale))

  ##########################################################
  ## Pathway ORA combined
  ##########################################################

  path_root <- file.path(dir_enrich_root, "Pathway_ORA")

  if (dir.exists(path_root)) {

    read_pathway_one <- function(contrast, direction) {

      f <- file.path(
        path_root,
        contrast,
        direction,
        paste0("Pathway_ORA_", direction, ".csv")
      )

      if (!file.exists(f)) return(NULL)

      df <- read.csv(f, check.names = FALSE)

      if (nrow(df) == 0) return(NULL)

      term_col <- safe_term_col(df)

      if (!("Count" %in% names(df))) df$Count <- NA_integer_
      if (!("p.adjust" %in% names(df))) df$p.adjust <- NA_real_

      df |>
        dplyr::mutate(
          Contrast = contrast_display(contrast),
          Direction = direction,
          Term = .data[[term_col]],
          p.adjust = ifelse(is.na(p.adjust), 1, p.adjust),
          negLog10Padj = -log10(p.adjust)
        ) |>
        dplyr::select(
          Contrast,
          Direction,
          Term,
          Count,
          p.adjust,
          negLog10Padj
        )
    }

    dat <- dplyr::bind_rows(
      lapply(all_contrasts, function(ct) {
        dplyr::bind_rows(
          read_pathway_one(ct, "Up"),
          read_pathway_one(ct, "Down")
        )
      })
    )

    if (!is.null(dat) && nrow(dat) > 0) {

      dat_sig <- dat |>
        dplyr::filter(p.adjust < PADJ_CUTOFF)

      if (nrow(dat_sig) > 0) {

        selected <- dat_sig |>
          dplyr::group_by(Contrast, Direction) |>
          dplyr::arrange(p.adjust) |>
          dplyr::slice_head(n = TOP_PER_CONTRAST_DIRECTION) |>
          dplyr::ungroup() |>
          dplyr::group_by(Term) |>
          dplyr::summarise(best = min(p.adjust), .groups = "drop") |>
          dplyr::arrange(best) |>
          dplyr::slice_head(n = MAX_TERMS_TOTAL_PATHWAY)

        dat_plot <- dat_sig |>
          dplyr::semi_join(selected, by = "Term")

        term_order <- dat_plot |>
          dplyr::group_by(Term) |>
          dplyr::summarise(
            s = max(negLog10Padj),
            .groups = "drop"
          ) |>
          dplyr::arrange(s)

        dat_plot$Term <- factor(dat_plot$Term, levels = term_order$Term)

        dat_up <- dat_plot |>
          dplyr::filter(Direction == "Up")

        dat_down <- dat_plot |>
          dplyr::filter(Direction == "Down")

        p_path <- ggplot2::ggplot() +
          ggplot2::geom_point(
            data = dat_up,
            ggplot2::aes(
              x = Contrast,
              y = Term,
              size = Count,
              color = negLog10Padj
            ),
            alpha = 0.95
          ) +
          ggplot2::scale_color_gradient(
            low = "#FDE0DD",
            high = "#A50F15",
            name = expression(-log[10](FDR) ~ Up)
          ) +
          ggnewscale::new_scale_color() +
          ggplot2::geom_point(
            data = dat_down,
            ggplot2::aes(
              x = Contrast,
              y = Term,
              size = Count,
              color = negLog10Padj
            ),
            alpha = 0.95
          ) +
          ggplot2::scale_color_gradient(
            low = "#DEEBF7",
            high = "#08519C",
            name = expression(-log[10](FDR) ~ Down)
          ) +
          ggplot2::scale_size_continuous(
            name = "Count",
            range = c(1.5, 10)
          ) +
          ggplot2::labs(
            title = paste0(
              "Pathway ORA — combined (",
              time_display[SAMPLING_TIME_CHOSEN],
              ")"
            ),
            x = NULL,
            y = NULL
          ) +
          theme_pub(10) +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
          )

        ggplot2::ggsave(
          file.path(dir_out, "Pathway_ORA_Combined.pdf"),
          p_path,
          width = 12,
          height = 9,
          bg = "white"
        )

        ggplot2::ggsave(
          file.path(dir_out, "Pathway_ORA_Combined.png"),
          p_path,
          width = 12,
          height = 9,
          dpi = 400,
          bg = "white"
        )

        ggplot2::ggsave(
          file.path(dir_out, "Pathway_ORA_Combined.svg"),
          p_path,
          width = 12,
          height = 9,
          device = "svg",
          bg = "white"
        )
      }
    }
  }

  ##########################################################
  ## GO GSEA BP combined
  ##########################################################

  go_root <- file.path(dir_enrich_root, "GO_GSEA")

  if (dir.exists(go_root)) {

    find_bp_file <- function(contrast) {

      all <- list.files(
        go_root,
        recursive = TRUE,
        full.names = TRUE,
        pattern = "gseGO.*BP.*\\.csv$"
      )

      hit <- all[grepl(paste0("/", contrast, "/"), all)]

      if (length(hit) == 0) {
        hit <- all[grepl(contrast, all, fixed = TRUE)]
      }

      if (length(hit) == 0) return(NA_character_)

      hit[which.min(nchar(hit))]
    }

    read_gsea_bp <- function(file, contrast) {

      df <- read.csv(file, check.names = FALSE)

      if (nrow(df) == 0) return(NULL)

      term_col <- safe_term_col(df)

      if (!("NES" %in% names(df))) return(NULL)
      if (!("p.adjust" %in% names(df))) df$p.adjust <- NA_real_
      if (!("setSize" %in% names(df))) df$setSize <- NA_integer_

      core_count <- if ("core_enrichment" %in% names(df)) {
        sapply(as.character(df$core_enrichment), function(x) {
          if (is.na(x) || x == "") return(NA_integer_)
          length(strsplit(x, "/", fixed = TRUE)[[1]])
        })
      } else {
        rep(NA_integer_, nrow(df))
      }

      df |>
        dplyr::mutate(
          Contrast = contrast_display(contrast),
          Term = .data[[term_col]],
          p.adjust = ifelse(is.na(p.adjust), 1, p.adjust),
          negLog10Padj = -log10(p.adjust),
          Sign = ifelse(NES >= 0, "NES_pos", "NES_neg"),
          SizeVal = ifelse(
            !is.na(core_count),
            core_count,
            as.numeric(setSize)
          )
        ) |>
        dplyr::select(
          Contrast,
          Term,
          NES,
          Sign,
          p.adjust,
          negLog10Padj,
          SizeVal
        )
    }

    dat <- dplyr::bind_rows(
      lapply(all_contrasts, function(ct) {
        f <- find_bp_file(ct)
        if (is.na(f)) return(NULL)
        read_gsea_bp(f, ct)
      })
    )

    if (!is.null(dat) && nrow(dat) > 0) {

      dat_sig <- dat |>
        dplyr::filter(p.adjust < PADJ_CUTOFF)

      if (nrow(dat_sig) > 0) {

        selected <- dat_sig |>
          dplyr::group_by(Contrast, Sign) |>
          dplyr::arrange(p.adjust) |>
          dplyr::slice_head(n = TOP_PER_CONTRAST_SIGN) |>
          dplyr::ungroup() |>
          dplyr::group_by(Term) |>
          dplyr::summarise(best = min(p.adjust), .groups = "drop") |>
          dplyr::arrange(best) |>
          dplyr::slice_head(n = MAX_TERMS_TOTAL_GSEA)

        dat_plot <- dat_sig |>
          dplyr::semi_join(selected, by = "Term")

        term_order <- dat_plot |>
          dplyr::group_by(Term) |>
          dplyr::summarise(
            s = max(negLog10Padj),
            .groups = "drop"
          ) |>
          dplyr::arrange(s)

        dat_plot$Term <- factor(dat_plot$Term, levels = term_order$Term)

        dat_pos <- dat_plot |>
          dplyr::filter(Sign == "NES_pos")

        dat_neg <- dat_plot |>
          dplyr::filter(Sign == "NES_neg")

        p_gsea <- ggplot2::ggplot() +
          ggplot2::geom_point(
            data = dat_pos,
            ggplot2::aes(
              x = Contrast,
              y = Term,
              size = SizeVal,
              color = negLog10Padj
            ),
            alpha = 0.95
          ) +
          ggplot2::scale_color_gradient(
            low = "#FDE0DD",
            high = "#A50F15",
            name = expression(-log[10](FDR) ~ NES > 0)
          ) +
          ggnewscale::new_scale_color() +
          ggplot2::geom_point(
            data = dat_neg,
            ggplot2::aes(
              x = Contrast,
              y = Term,
              size = SizeVal,
              color = negLog10Padj
            ),
            alpha = 0.95
          ) +
          ggplot2::scale_color_gradient(
            low = "#DEEBF7",
            high = "#08519C",
            name = expression(-log[10](FDR) ~ NES < 0)
          ) +
          ggplot2::scale_size_continuous(
            name = "Leading-edge",
            range = c(1.5, 10)
          ) +
          ggplot2::labs(
            title = paste0(
              "GO GSEA BP — combined (",
              time_display[SAMPLING_TIME_CHOSEN],
              ")"
            ),
            x = NULL,
            y = NULL
          ) +
          theme_pub(10) +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
          )

        ggplot2::ggsave(
          file.path(dir_out, "GO_GSEA_BP_Combined.pdf"),
          p_gsea,
          width = 13,
          height = 10,
          bg = "white"
        )

        ggplot2::ggsave(
          file.path(dir_out, "GO_GSEA_BP_Combined.png"),
          p_gsea,
          width = 13,
          height = 10,
          dpi = 400,
          bg = "white"
        )

        ggplot2::ggsave(
          file.path(dir_out, "GO_GSEA_BP_Combined.svg"),
          p_gsea,
          width = 13,
          height = 10,
          device = "svg",
          bg = "white"
        )
      }
    }
  }
}

log_msg("DONE PART 6")
cat("✓ Part 6 complete — pipeline finished\n")
