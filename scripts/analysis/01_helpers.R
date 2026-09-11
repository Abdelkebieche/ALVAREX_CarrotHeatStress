############################################################
## 01_helpers.R — Shared functions
## Sourced by all downstream scripts
############################################################

##############################
## Package loader
##############################
load_pkgs <- function(pkgs, install_missing = FALSE, bioc = FALSE) {
  if (bioc && !requireNamespace("BiocManager", quietly = TRUE)) {
    if (install_missing) install.packages("BiocManager") else stop("Missing BiocManager")
  }
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      if (!install_missing) stop("Missing package: ", p, " — set INSTALL_MISSING_PKGS <- TRUE")
      if (bioc) BiocManager::install(p, ask = FALSE, update = FALSE) else install.packages(p)
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
  invisible(TRUE)
}

##############################
## Logger
##############################
init_logger <- function(log_file) {
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  function(...) {
    msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste(..., collapse = ""))
    cat(msg, "\n")
    cat(msg, "\n", file = log_file, append = TRUE)
  }
}

##############################
## Metadata normalisation
##############################
clean_sample_names <- function(x) {
  x <- gsub("^X", "", x)
  m <- regmatches(x, regexpr("\\d{4}", x))
  ifelse(m == "" | is.na(m), x, m)
}

normalize_temperature <- function(x) {
  x_chr <- trimws(as.character(x))
  if (all(grepl("^T[0-9]+$", x_chr))) return(x_chr)
  if (all(x_chr %in% c("0", "1", "2"))) return(paste0("T", x_chr))
  suppressWarnings({ x_num <- as.numeric(x_chr) })
  if (!all(is.na(x_num)) && all(x_num %in% c(0, 1, 2))) return(paste0("T", x_num))
  x_chr
}

normalize_treatment <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\s+", "", x)
  ifelse(x %in% c("EAU", "WATER", "H2O", "CTRL", "CONTROL"), "EAU",
         ifelse(x %in% c("SDP"), "SDP", x))
}

##############################
## featureCounts reader
##############################
read_featurecounts_matrix <- function(path) {
  fc <- utils::read.table(
    path, header = TRUE, sep = "\t",
    comment.char = "#", quote = "", check.names = FALSE,
    stringsAsFactors = FALSE
  )
  stopifnot("Geneid" %in% colnames(fc))
  drop_cols <- intersect(colnames(fc), c("Chr", "Start", "End", "Strand", "Length"))
  mat <- fc |>
    dplyr::select(-dplyr::all_of(drop_cols)) |>
    tibble::column_to_rownames("Geneid") |>
    as.matrix()
  mode(mat) <- "numeric"
  colnames(mat) <- clean_sample_names(colnames(mat))
  colnames(mat) <- make.unique(colnames(mat))
  mat
}

##############################
## Publication theme (matches phenotype analysis style)
##############################
theme_pub <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey94", colour = NA),
      strip.text       = ggplot2::element_text(face = "bold"),
      axis.title       = ggplot2::element_text(face = "bold"),
      axis.text        = ggplot2::element_text(colour = "black"),
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.subtitle    = ggplot2::element_text(colour = "grey35", size = base_size),
      legend.title     = ggplot2::element_text(face = "bold"),
      legend.key       = ggplot2::element_blank(),
      legend.position  = "top",
      legend.box       = "horizontal",
      panel.spacing    = ggplot2::unit(0.5, "lines")
    )
}

##############################
## Save figure (PDF + PNG + SVG)
##############################
save_figure <- function(plot, file_base, w_mm = 183, h_mm = 110) {
  dir.create(dirname(file_base), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(file_base, ".pdf"), plot,
                  width = w_mm, height = h_mm, units = "mm", bg = "white")
  ggplot2::ggsave(paste0(file_base, ".png"), plot,
                  width = w_mm, height = h_mm, units = "mm", dpi = 600, bg = "white")
  ggplot2::ggsave(paste0(file_base, ".svg"), plot,
                  width = w_mm, height = h_mm, units = "mm", bg = "white",
                  device = svglite::svglite)
}

##############################
## Top variable genes index
##############################
top_var_idx <- function(mat, n = 5000) {
  rv <- matrixStats::rowVars(mat)
  n <- min(n, length(rv))
  order(rv, decreasing = TRUE)[seq_len(n)]
}

##############################
## Z-score rows
##############################
zscore_rows <- function(m) {
  z <- t(scale(t(m)))
  z[is.na(z)] <- 0
  z
}

##############################
## Sample label for dendrograms
##############################
make_sample_label <- function(meta_df,
                              fields = c("Sample", "Genotype", "Temperature", "Treatment", "Block"),
                              sep = "_") {
  fields <- intersect(fields, colnames(meta_df))
  labs <- apply(meta_df[, fields, drop = FALSE], 1, function(z) paste(z, collapse = sep))
  setNames(labs, meta_df$Sample)
}

##############################
## Dendrogram plot (ggdendro)
##############################
plot_dendro_labeled <- function(hc, labels, title,
                                base_size = 9, label_angle = 90, label_size = 2.0) {
  if (!requireNamespace("ggdendro", quietly = TRUE)) stop("Missing package: ggdendro")
  dd <- ggdendro::dendro_data(hc, type = "rectangle")
  dd$labels$label <- labels[match(dd$labels$label, names(labels))]

  ggplot2::ggplot() +
    ggplot2::geom_segment(data = dd$segments,
                          ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          linewidth = 0.55) +
    ggplot2::geom_text(data = dd$labels,
                       ggplot2::aes(x = x, y = 0, label = label),
                       angle = label_angle, hjust = 1, vjust = 0.5, size = label_size) +
    ggplot2::labs(title = title, x = NULL, y = "Height") +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

##############################
## Centroid trajectories (PC1-2)
##############################
plot_centroid_trajectories <- function(pca_df, xpc = "PC1", ypc = "PC2",
                                       group_cols = c("Treatment", "Temperature"),
                                       color_by = "Treatment", shape_by = "Temperature",
                                       title = "Centroid trajectories") {
  grp <- pca_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      cx = mean(.data[[xpc]], na.rm = TRUE),
      cy = mean(.data[[ypc]], na.rm = TRUE),
      .groups = "drop"
    )
  if ("Temperature" %in% group_cols) {
    grp$Temperature <- factor(grp$Temperature, levels = c("T0", "T1", "T2"))
    grp <- grp |> dplyr::arrange(.data[[group_cols[1]]], Temperature)
  }

  ggplot2::ggplot() +
    ggplot2::geom_point(data = pca_df,
                        ggplot2::aes(x = .data[[xpc]], y = .data[[ypc]],
                                     color = .data[[color_by]], shape = .data[[shape_by]]),
                        size = 2.0, alpha = 0.75) +
    ggplot2::geom_path(data = grp,
                       ggplot2::aes(x = cx, y = cy, group = .data[[group_cols[1]]],
                                    color = .data[[color_by]]),
                       linewidth = 0.9, alpha = 0.9) +
    ggplot2::geom_point(data = grp,
                        ggplot2::aes(x = cx, y = cy,
                                     color = .data[[color_by]],
                                     shape = .data[[shape_by]]),
                        size = 3.2, alpha = 1) +
    ggplot2::labs(title = title, x = xpc, y = ypc) +
    theme_pub(10)
}

##############################
## Safe pheatmap save (PDF + optional PNG)
##############################
save_pheatmap_safe <- function(mat, annotation_col, annotation_colors,
                               file_base,
                               show_rownames = FALSE, show_colnames = TRUE,
                               clustering_method = "complete",
                               colors = NULL, breaks = NULL,
                               main = NULL,
                               cluster_rows = TRUE, cluster_cols = TRUE,
                               write_png = FALSE, write_pdf = TRUE) {
  if (!requireNamespace("pheatmap", quietly = TRUE)) stop("Missing package: pheatmap")
  dir.create(dirname(file_base), recursive = TRUE, showWarnings = FALSE)

  args <- list(
    mat = mat,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    show_rownames = show_rownames,
    show_colnames = show_colnames,
    clustering_method = clustering_method,
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    border_color = NA
  )
  if (!is.null(colors)) args$color <- colors
  if (!is.null(breaks)) args$breaks <- breaks
  if (!is.null(main)) args$main <- main

  if (write_pdf) {
    grDevices::pdf(paste0(file_base, ".pdf"), width = 12, height = 9, useDingbats = FALSE)
    do.call(pheatmap::pheatmap, args)
    grDevices::dev.off()
  }
  if (write_png) {
    tryCatch({
      grDevices::png(paste0(file_base, ".png"), width = 3000, height = 2400,
                     res = 300, type = "cairo-png")
      do.call(pheatmap::pheatmap, args)
      grDevices::dev.off()
    }, error = function(e) {
      message("WARNING: PNG heatmap failed: ", conditionMessage(e))
      try(grDevices::dev.off(), silent = TRUE)
    })
  }
  invisible(TRUE)
}

##############################
## Find latest run directory
##############################
find_latest_run_dir <- function(base_out, pattern) {
  candidates <- list.files(base_out, full.names = TRUE, recursive = FALSE, pattern = pattern)
  candidates <- candidates[file.info(candidates)$isdir]
  if (length(candidates) == 0) stop("No run dir found: ", base_out, " pattern=", pattern)
  info <- file.info(candidates)
  candidates[order(info$mtime, decreasing = TRUE)][1]
}

find_latest_complete_run <- function(base_out, pattern, required_relpaths) {
  candidates <- list.files(base_out, full.names = TRUE, recursive = FALSE, pattern = pattern)
  candidates <- candidates[file.info(candidates)$isdir]
  if (length(candidates) == 0) stop("No run dir found: ", base_out, " pattern=", pattern)

  ok <- vapply(candidates, function(d) {
    all(file.exists(file.path(d, required_relpaths)))
  }, logical(1))

  candidates_ok <- candidates[ok]
  if (length(candidates_ok) == 0) {
    stop("No complete run found (missing ", paste(required_relpaths, collapse = ", "),
         "). Run earlier scripts first.")
  }
  info <- file.info(candidates_ok)
  candidates_ok[order(info$mtime, decreasing = TRUE)][1]
}

##############################
## DEG status helper
##############################
make_status <- function(df, alpha, lfc_threshold) {
  df$FDR[is.na(df$FDR)] <- 1
  df$Status <- dplyr::case_when(
    df$FDR < alpha & df$logFC >=  lfc_threshold ~ "Up",
    df$FDR < alpha & df$logFC <= -lfc_threshold ~ "Down",
    TRUE ~ "NS"
  )
  df
}

##############################
## Starify p-values
##############################
starify <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*",
                              ifelse(p < 0.10, ".", "")))))
}

##############################
## Volcano plot (publication quality)
##############################
plot_volcano <- function(df, label, alpha, lfc_threshold, deg_colors) {
  df$negLogP <- -log10(df$FDR)
  df$negLogP[is.infinite(df$negLogP)] <- max(df$negLogP[is.finite(df$negLogP)], na.rm = TRUE) + 1

  n_up   <- sum(df$Status == "Up", na.rm = TRUE)
  n_down <- sum(df$Status == "Down", na.rm = TRUE)

  # Order so NS is plotted first (behind colored points)
  df$Status <- factor(df$Status, levels = c("NS", "Down", "Up"))
  df <- df[order(df$Status), ]

  ggplot2::ggplot(df, ggplot2::aes(logFC, negLogP, color = Status)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.0) +
    ggplot2::scale_color_manual(values = deg_colors) +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed",
                        color = "grey40", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = c(-lfc_threshold, lfc_threshold),
                        linetype = "dashed", color = "grey40", linewidth = 0.4) +
    ggplot2::annotate("label", x = Inf, y = Inf,
                      label = paste0("Up: ", n_up),
                      hjust = 1.1, vjust = 1.3,
                      fill = deg_colors["Up"], color = "white",
                      size = 3.2, fontface = "bold", label.size = 0) +
    ggplot2::annotate("label", x = -Inf, y = Inf,
                      label = paste0("Down: ", n_down),
                      hjust = -0.1, vjust = 1.3,
                      fill = deg_colors["Down"], color = "white",
                      size = 3.2, fontface = "bold", label.size = 0) +
    ggplot2::labs(title = label,
                  x = expression(log[2]~fold~change),
                  y = expression(-log[10]~FDR),
                  colour = NULL) +
    theme_pub(10) +
    ggplot2::theme(legend.position = "none")
}

cat("✓ Helpers loaded\n")
