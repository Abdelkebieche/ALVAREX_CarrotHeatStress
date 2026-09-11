############################################################
## 00_config.R — Configuration
## P1 analysis: single DGEList with both genotypes
## Cell-means model: ~ 0 + GenoTemp (+ Block)
## Contrasts intra-genotype: T1vsT0 and T2vsT0 per genotype
##
## FAIR: Findable, Accessible, Interoperable, Reusable
############################################################

# ── Repository root / portable paths ─────────────────────
# Run scripts from analysis/R, or export CARROT_REPO_ROOT explicitly.
REPO_ROOT <- Sys.getenv(
  "CARROT_REPO_ROOT",
  unset = normalizePath(file.path(getwd(), "..", ".."), winslash = "/", mustWork = FALSE)
)
repo_path <- function(...) file.path(REPO_ROOT, ...)

# ── Global parameters ─────────────────────────────────────
SAMPLING_TIME_CHOSEN <- "P1"
ANALYSIS_MODE        <- "MERGED"   # Single DGEList, both genotypes
SEED       <- 123
alpha      <- 0.05
lfc_threshold <- 0.5
INSTALL_MISSING_PKGS <- tolower(Sys.getenv("INSTALL_MISSING_PKGS", "false")) %in% c("1","true","yes")

# ── Input files ───────────────────────────────────────────
counts_file <- Sys.getenv(
  "COUNTS_FILE",
  unset = repo_path("results", "04_counts", "featureCounts", "gene_counts_featureCounts.txt")
)
meta_file <- Sys.getenv(
  "METADATA_FILE",
  unset = repo_path("metadata", "metadata.csv")
)

# ── Output root ───────────────────────────────────────────
base_out <- Sys.getenv(
  "ANALYSIS_OUTPUT_DIR",
  unset = repo_path("results", "edgeR_heat_P1")
)
dir.create(base_out, recursive = TRUE, showWarnings = FALSE)
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

# ── Enrichment ────────────────────────────────────────────
map_file <- Sys.getenv(
  "PLANT2T_MAP_FILE",
  unset = repo_path("metadata", "reference", "GeneID_mapping_my_to_PlanT2T.csv")
)
annotation_file <- Sys.getenv(
  "CARROT_ANNOT_FILE",
  unset = repo_path("metadata", "reference", "Daucus_carota_DH13M14.txt")
)
ORGDB_URL  <- "https://biobigdata.nju.edu.cn/plant2t/orgdb/org.Daucus.carota.DH13M14.eg.db_1.0.tar.gz"
ORGDB_PKG  <- "org.Daucus.carota.DH13M14.eg.db"

DO_GO_ORA          <- TRUE
DO_GO_GSEA         <- TRUE
DO_PATHWAY_ORA     <- TRUE
DO_INTERACTION_ENRICH <- TRUE
GO_ONT_LIST        <- c("BP", "MF", "CC")
GO_SHOWCATEGORY    <- 20

# ── Figure parameters ─────────────────────────────────────
PCA_NTOP        <- 10000
PC_PAIRS        <- list(c(1,2), c(1,3), c(2,3), c(1,4), c(2,4), c(3,4))
HEATMAP_TOP_N   <- 10000
HEATMAP_ZSCORE  <- TRUE
DENDRO_TOP_N    <- 10000
FIG_W           <- 150
FIG_H           <- 115

# ── Color palette ─────────────────────────────────────────
temp_colors <- c(
  "T0" = "#2166AC",  # NH = bleu
  "T1" = "#B2182B",  # HS-7 = rouge foncé
  "T2" = "#F46D43"   # HS-2 = rouge clair / orangé
)
trt_colors  <- c("EAU" = "#4575B4", "SDP" = "#D73027")
geno_colors <- c("ROBILA" = "#1B7837", "PRESTO" = "#762A83")
deg_colors  <- c("NS" = "grey80", "Up" = "#D73027", "Down" = "#4575B4")
ud_colors   <- c("Down" = "#4575B4", "Up" = "#D73027")
hm_cols     <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)

# ── Display labels ────────────────────────────────────────
temp_display <- c("T0" = "NH", "T1" = "HS-7", "T2" = "HS-2")
time_display <- c("P1" = "D0", "P2" = "D2", "P3" = "D4")
temp_colors_disp <- setNames(temp_colors, temp_display[names(temp_colors)])

# ── Genotypes ─────────────────────────────────────────────
GENOTYPES <- c("ROBILA", "PRESTO")

# ── Cell-means groups ─────────────────────────────────────
# 6 groups: ROBILA_T0, ROBILA_T1, ROBILA_T2,
#           PRESTO_T0, PRESTO_T1, PRESTO_T2
# Contrasts: intra-genotype temperature only
CONTRAST_LIST <- list(
  ROBILA_T1_vs_T0 = c("GenoTempROBILA_T1",  "GenoTempROBILA_T0"),
  ROBILA_T2_vs_T0 = c("GenoTempROBILA_T2",  "GenoTempROBILA_T0"),
  PRESTO_T1_vs_T0 = c("GenoTempPRESTO_T1", "GenoTempPRESTO_T0"),
  PRESTO_T2_vs_T0 = c("GenoTempPRESTO_T2", "GenoTempPRESTO_T0")
)
# NOTE: actual coefficient names depend on factor levels;
#       script 03 resolves them dynamically from design colnames

# ── Heatmap groups order (for 04b, 04c) ──────────────────
HEATMAP_GROUPS_ORDER <- c(
  "ROBILA_T0", "ROBILA_T1", "ROBILA_T2",
  "PRESTO_T0", "PRESTO_T1", "PRESTO_T2"
)

# ── Final summary parameters ─────────────────────────────
PADJ_CUTOFF                <- 0.05
TOP_PER_CONTRAST_DIRECTION <- 12
MAX_TERMS_TOTAL_PATHWAY    <- 30
TOP_PER_CONTRAST_SIGN      <- 12
MAX_TERMS_TOTAL_GSEA       <- 35

# ── Seed + options ────────────────────────────────────────
set.seed(SEED)
options(stringsAsFactors = FALSE)

cat("✓ Config loaded: SAMPLING_TIME =", SAMPLING_TIME_CHOSEN,
    " | MODE =", ANALYSIS_MODE, "\n")
