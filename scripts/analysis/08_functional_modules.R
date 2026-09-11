############################################################
## 04c_functional_families_heat_stress_P1_merged.R
## Enhanced KEGG pathway-based functional families
##
## Functional classification for carrot heat-stress RNA-seq
## merged analysis across both genotypes
##
## STRATEGY:
##   - Broad functional categories defined using KEGG pathways
##   - Subfamilies refined using KO identifiers + annotation terms
##   - Categories are NOT mutually exclusive
##
## MAIN OUTPUTS:
##   - Per-family KEGG provenance tables
##   - Per-family expression tables
##   - Per-family DE per contrast tables
##   - Heatmaps PDF + SVG
##   - LogFC square plots PDF + SVG
##   - Cross category x contrast heatmap
##   - Grand summary barplot
##   - KEGG pathway usage summary
############################################################

source("00_config.R")
source("01_helpers.R")

load_pkgs(c("edgeR"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(c("AnnotationDbi"), install_missing = INSTALL_MISSING_PKGS, bioc = TRUE)
load_pkgs(
  c("dplyr", "tibble", "tidyr", "ggplot2", "pheatmap", "svglite"),
  install_missing = INSTALL_MISSING_PKGS,
  bioc = FALSE
)

if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
  install.packages("RColorBrewer")
}
library(RColorBrewer)

if (!requireNamespace("matrixStats", quietly = TRUE)) {
  install.packages("matrixStats")
}

############################################################
## Parameters
############################################################

ANNOT_FILE <- annotation_file

HEATMAP_MAX_GENES    <- 100
HEATMAP_ZSCORE_CLAMP <- 2
HEATMAP_CELL_SIZE_PT <- 12
HEATMAP_MARGIN_W_PT  <- 320
HEATMAP_MARGIN_H_PT  <- 280

LOGFC_TILE_SIZE_PT   <- 12
LOGFC_MAX_GENES      <- 200
LOGFC_CLAMP          <- 4
LOGFC_MARGIN_W_PT    <- 420
LOGFC_MARGIN_H_PT    <- 280

############################################################
## Enhanced KEGG-based functional families
############################################################
## Important:
## Categories are intentionally NOT mutually exclusive.
## A gene/pathway may contribute to several biological processes.
############################################################

FAMILIES <- list(

  ##########################################################
  ## 1. Protein folding, processing and degradation
  ##########################################################
  list(
    name  = "01_Protein_Folding_Processing_Degradation",
    label = "Protein folding, processing and degradation",
    color = "#FF7F00",
    kegg_ids = c(
      "map04141", # Protein processing in endoplasmic reticulum
      "map04120", # Ubiquitin mediated proteolysis
      "map03050", # Proteasome
      "map04130", # SNARE interactions in vesicular transport
      "map03060", # Protein export
      "map04140"  # Autophagy
    ),
    subfamilies = list(
      "sHSP/HSP20"       = c("K09542", "HSP20", "small heat shock", "sHSP"),
      "HSP70/HSC70"      = c("K03283", "K09489", "HSP70", "HSC70", "DnaK"),
      "HSP90"            = c("K04079", "K09487", "HSP90"),
      "HSP60/Chaperonin" = c("K04077", "K04078", "HSP60", "CPN60", "chaperonin", "GroEL"),
      "HSP101/ClpB"      = c("K03695", "HSP101", "ClpB"),
      "DnaJ co-chaperone" = c("K09503", "K09502", "DnaJ"),
      "BiP/GRP78"        = c("K09490", "BiP", "GRP78"),
      "FKBP/Cyclophilin" = c("K09569", "K09568", "FKBP", "cyclophilin"),
      "Proteasome"       = c("K03028", "K03029", "K03030", "K03031", "proteasome", "26S"),
      "Ubiquitin/E3 ligase" = c("K10601", "K10602", "K10576", "K10577", "ubiquitin", "E3 ligase", "CHIP"),
      "ERAD"             = c("ERAD", "ER-associated degradation", "misfolded"),
      "Autophagy"        = c("K08341", "K08342", "K08343", "K08344", "ATG", "autophagy")
    )
  ),

  ##########################################################
  ## 2. Hormone signaling and hormone-related metabolism
  ##########################################################
  list(
    name  = "02_Hormone_Signaling_Metabolism",
    label = "Hormone signaling and hormone-related metabolism",
    color = "#FFFF33",
    kegg_ids = c(
      "map04075", # Plant hormone signal transduction
      "map00906", # Carotenoid biosynthesis / ABA precursor
      "map00592", # alpha-Linolenic acid metabolism / JA precursor
      "map00591", # Linoleic acid metabolism
      "map00270", # Cysteine and methionine metabolism / ethylene-related
      "map00100", # Steroid biosynthesis
      "map00905", # Brassinosteroid biosynthesis
      "map00908"  # Zeatin biosynthesis
    ),
    subfamilies = list(
      "ABA signaling"      = c("K14496", "K14497", "K14498", "PYR", "PYL", "RCAR", "PP2C", "SnRK2", "ABF", "AREB"),
      "ABA biosynthesis"   = c("NCED", "ABA", "abscisic", "xanthoxin", "carotenoid cleavage"),
      "Ethylene signaling" = c("K14509", "K14514", "K14515", "ETR", "ERS", "CTR1", "EIN2", "EIN3", "ERF"),
      "Ethylene biosynthesis" = c("ACC synthase", "ACS", "ACC oxidase", "ACO", "ethylene"),
      "JA signaling"       = c("K13464", "K13463", "COI1", "JAZ", "MYC2", "jasmonate", "jasmonic"),
      "SA signaling"       = c("K14508", "NPR1", "TGA", "salicylic"),
      "Auxin signaling"    = c("K14484", "K14485", "K14486", "TIR1", "Aux/IAA", "IAA", "ARF", "SAUR", "GH3"),
      "BR signaling"       = c("K13416", "K13417", "BRI1", "BAK1", "BES1", "BZR1", "brassinosteroid"),
      "CK signaling"       = c("K14489", "K14490", "K14491", "AHK", "AHP", "ARR", "cytokinin"),
      "GA signaling"       = c("K14494", "K14493", "GID1", "DELLA", "gibberellin"),
      "Zeatin metabolism"  = c("zeatin", "cytokinin biosynthesis")
    )
  ),

  ##########################################################
  ## 3. MAPK, calcium and stress signaling
  ##########################################################
  list(
    name  = "03_MAPK_Calcium_Stress_Signaling",
    label = "MAPK, calcium and stress signaling",
    color = "#E41A1C",
    kegg_ids = c(
      "map04016", # MAPK signaling pathway - plant
      "map04626", # Plant-pathogen interaction / CNGC, CPK, RBOH, WRKY
      "map04070", # Phosphatidylinositol signaling system
      "map00562", # Inositol phosphate metabolism
      "map02020", # Two-component system
      "map04712"  # Circadian rhythm - plant
    ),
    subfamilies = list(
      "MAPKKK/MEKK"      = c("K13414", "K13415", "MEKK", "MAPKKK"),
      "MAPKK/MKK"        = c("K13413", "K04368", "MKK", "MAPKK"),
      "MAPK/MPK"         = c("K14512", "K14513", "MPK3", "MPK4", "MPK6", "MAPK"),
      "WRKY TFs"         = c("K13424", "WRKY"),
      "Calcium channels" = c("CNGC", "cyclic nucleotide-gated", "calcium channel"),
      "Calmodulin/CML"   = c("calmodulin", "CML", "CAM", "EF-hand"),
      "CDPK/CPK"         = c("K13412", "CDPK", "CPK", "calcium-dependent protein kinase"),
      "CBL/CIPK"         = c("CBL", "CIPK", "CBL-interacting"),
      "RBOH/ROS burst"   = c("K13447", "RBOH", "respiratory burst oxidase"),
      "Receptor kinase"  = c("K13430", "K13431", "FLS2", "CERK1", "RLK", "receptor-like kinase"),
      "Phosphoinositide" = c("phosphatidylinositol", "inositol phosphate", "PI4K", "PI3K", "PLC"),
      "Two-component"    = c("two-component", "histidine kinase", "response regulator"),
      "Circadian"        = c("circadian", "LHY", "CCA1", "TOC1", "PRR")
    )
  ),

  ##########################################################
  ## 4. Photosynthesis, carbon fixation and energy metabolism
  ##########################################################
  list(
    name  = "04_Photosynthesis_Energy_Metabolism",
    label = "Photosynthesis, carbon fixation and energy metabolism",
    color = "#377EB8",
    kegg_ids = c(
      "map00195", # Photosynthesis
      "map00196", # Photosynthesis - antenna proteins
      "map00710", # Carbon fixation in photosynthetic organisms
      "map00190", # Oxidative phosphorylation
      "map00194", # Photosynthesis proteins
      "map01200"  # Carbon metabolism
    ),
    subfamilies = list(
      "PSII core"          = c("K02703", "K02704", "K02705", "K02706", "PsbA", "PsbB", "PsbC", "PsbD", "photosystem II"),
      "PSII OEC"           = c("K02716", "K02717", "K02718", "PsbO", "PsbP", "PsbQ", "oxygen-evolving"),
      "PsbS/Photoprotection" = c("K03542", "PsbS", "photoprotection", "NPQ"),
      "PSI"                = c("K02689", "K02690", "K02691", "PsaA", "PsaB", "PsaC", "photosystem I"),
      "LHC antenna"        = c("K08907", "K08908", "K08909", "K08910", "LHCB", "LHCA", "light-harvesting"),
      "Cytochrome b6f"     = c("K02635", "K02636", "K02637", "cytochrome b6f"),
      "ATP synthase"       = c("K02108", "K02109", "K02110", "ATP synthase"),
      "Ferredoxin/FNR"     = c("K02639", "K00384", "ferredoxin", "FNR"),
      "Calvin cycle"       = c("Rubisco", "RBCS", "RBCL", "GAPDH", "PRK", "SBPase", "FBPase", "Calvin"),
      "Oxidative phosphorylation" = c("NADH dehydrogenase", "cytochrome c oxidase", "ATP synthase", "oxidative phosphorylation"),
      "Carbon metabolism"  = c("carbon fixation", "carbon metabolism", "glycolysis", "TCA")
    )
  ),

  ##########################################################
  ## 5. Terpenoid and secondary metabolism
  ##########################################################
  list(
    name  = "05_Terpenoid_Secondary_Metabolism",
    label = "Terpenoid and secondary metabolism",
    color = "#4DAF4A",
    kegg_ids = c(
      "map00900", # Terpenoid backbone biosynthesis
      "map00902", # Monoterpenoid biosynthesis
      "map00909", # Sesquiterpenoid and triterpenoid biosynthesis
      "map00904", # Diterpenoid biosynthesis
      "map00906", # Carotenoid biosynthesis
      "map00905", # Brassinosteroid biosynthesis
      "map00908", # Zeatin biosynthesis
      "map00940", # Phenylpropanoid biosynthesis
      "map00941", # Flavonoid biosynthesis
      "map00944", # Flavone and flavonol biosynthesis
      "map00945", # Stilbenoid, diarylheptanoid and gingerol biosynthesis
      "map00950", # Isoquinoline alkaloid biosynthesis
      "map00960", # Tropane, piperidine and pyridine alkaloid biosynthesis
      "map00965", # Betalain biosynthesis
      "map00966"  # Glucosinolate biosynthesis
    ),
    subfamilies = list(
      "Terpenoid backbone" = c("K00787", "K00806", "K00919", "K01662", "GGPPS", "FPPS", "DXS", "DXR", "terpenoid backbone"),
      "Monoterpenoid"      = c("K07385", "K15086", "TPS", "linalool", "geraniol", "monoterpene"),
      "Sesqui/Triterpenoid" = c("K14185", "K15817", "sesquiterpene", "triterpen", "squalene"),
      "Diterpenoid"        = c("K04119", "K12927", "diterpene", "copalyl", "kaurene"),
      "Carotenoid"         = c("K06443", "K09837", "K09838", "K02291", "phytoene", "lycopene", "carotenoid"),
      "Phenylpropanoid"    = c("K10775", "K00487", "K01904", "PAL", "C4H", "4CL", "phenylpropanoid"),
      "Flavonoid"          = c("K00660", "K01859", "K00475", "K05278", "CHS", "CHI", "F3H", "FLS", "DFR", "flavonoid"),
      "Lignin"             = c("K09753", "K00083", "K12355", "CCR", "CAD", "laccase", "peroxidase", "lignin"),
      "Alkaloid"           = c("K13065", "K01593", "alkaloid"),
      "Betalain"           = c("betalain", "betacyanin", "betaxanthin"),
      "Glucosinolate"      = c("glucosinolate")
    )
  ),

  ##########################################################
  ## 6. ROS detoxification and redox metabolism
  ##########################################################
  list(
    name  = "06_ROS_Redox_Glutathione",
    label = "ROS detoxification and redox metabolism",
    color = "#984EA3",
    kegg_ids = c(
      "map00480", # Glutathione metabolism
      "map04146", # Peroxisome
      "map00053", # Ascorbate and aldarate metabolism
      "map00270", # Cysteine and methionine metabolism
      "map00920", # Sulfur metabolism
      "map00190", # Oxidative phosphorylation
      "map01240"  # Biosynthesis of cofactors
    ),
    subfamilies = list(
      "SOD"              = c("K04565", "K04564", "K00518", "superoxide dismutase", "SOD"),
      "CAT/Catalase"    = c("K03781", "catalase", "CAT"),
      "APX"             = c("K00434", "ascorbate peroxidase", "APX"),
      "GPX"             = c("K00432", "glutathione peroxidase", "GPX"),
      "GR/DHAR/MDHAR"   = c("K00383", "K08232", "K00382", "glutathione reductase", "DHAR", "MDHAR"),
      "GST"             = c("K00799", "K00036", "glutathione S-transferase", "GST"),
      "PRX/TRX/GRX"     = c("K11187", "K03671", "K03676", "peroxiredoxin", "thioredoxin", "glutaredoxin"),
      "AOX"             = c("K17893", "alternative oxidase", "AOX"),
      "Ascorbate pathway" = c("K00225", "K00423", "L-galactono", "ascorbate", "VTC"),
      "Sulfur/Cysteine" = c("sulfur", "sulphur", "cysteine", "methionine", "sulfate"),
      "Peroxisome"      = c("peroxisome", "peroxisomal"),
      "Cofactors/redox" = c("NAD", "NADP", "FAD", "cofactor")
    )
  ),

  ##########################################################
  ## 7. Lipid and membrane metabolism
  ##########################################################
  list(
    name  = "07_Lipid_Membrane_Metabolism",
    label = "Lipid and membrane metabolism",
    color = "#F781BF",
    kegg_ids = c(
      "map00061", # Fatty acid biosynthesis
      "map00062", # Fatty acid elongation
      "map00071", # Fatty acid degradation
      "map00073", # Cutin, suberin and wax biosynthesis
      "map00564", # Glycerophospholipid metabolism
      "map00565", # Ether lipid metabolism
      "map00600", # Sphingolipid metabolism
      "map00561", # Glycerolipid metabolism
      "map00592", # alpha-Linolenic acid metabolism
      "map00591", # Linoleic acid metabolism
      "map01040", # Biosynthesis of unsaturated fatty acids
      "map04070", # Phosphatidylinositol signaling system
      "map00562"  # Inositol phosphate metabolism
    ),
    subfamilies = list(
      "FA biosynthesis" = c("K00665", "K00059", "K00645", "FAS", "KAS", "fatty acid synthase"),
      "FA elongation"   = c("K10703", "K10258", "KCS", "very long chain", "3-ketoacyl"),
      "FA desaturation" = c("K10256", "K10255", "K10257", "FAD2", "FAD3", "FAD7", "FAD8", "desaturase", "unsaturated"),
      "FA degradation"  = c("K00232", "K01897", "acyl-CoA oxidase", "beta-oxidation"),
      "Cutin/Wax"       = c("K15404", "K15400", "K15401", "CER1", "CER3", "wax", "cutin", "suberin", "CYP86"),
      "Phospholipid"    = c("K00901", "K06124", "K01046", "PLD", "PLC", "phospholipase", "GPAT", "phospholipid"),
      "Glycerolipid"    = c("glycerolipid", "diacylglycerol", "triacylglycerol", "DGAT"),
      "Sphingolipid"    = c("K00654", "K04708", "K04709", "sphingolipid", "ceramide"),
      "Linolenic/LOX"   = c("K00454", "K08022", "K01684", "LOX", "lipoxygenase", "AOS", "AOC", "OPR", "linolenic"),
      "LTP"             = c("K14457", "lipid transfer protein", "LTP")
    )
  ),

  ##########################################################
  ## 8. Carbon metabolism, starch/sucrose and osmoprotection
  ##########################################################
  list(
    name  = "08_Carbon_Starch_Sucrose_Osmoprotection",
    label = "Carbon metabolism, starch/sucrose and osmoprotection",
    color = "#A65628",
    kegg_ids = c(
      "map00500", # Starch and sucrose metabolism
      "map00051", # Fructose and mannose metabolism
      "map00052", # Galactose metabolism
      "map00260", # Glycine, serine and threonine metabolism
      "map00330", # Arginine and proline metabolism
      "map00053", # Ascorbate and aldarate metabolism
      "map00010", # Glycolysis / Gluconeogenesis
      "map00030", # Pentose phosphate pathway
      "map00630", # Glyoxylate and dicarboxylate metabolism
      "map01200", # Carbon metabolism
      "map00620", # Pyruvate metabolism
      "map00020"  # Citrate cycle / TCA cycle
    ),
    subfamilies = list(
      "Starch synth/deg" = c("K00703", "K00700", "K01176", "K01177", "starch synthase", "granule-bound", "amylase", "AGPase", "starch"),
      "Sucrose synth/deg" = c("K00695", "K00696", "K01193", "sucrose synthase", "SUS", "SPS", "invertase", "sucrose"),
      "Trehalose" = c("K00697", "K01087", "trehalose", "TPS", "TPP"),
      "Raffinose/Galactinol" = c("K01189", "K06617", "K01195", "galactinol", "GolS", "raffinose", "stachyose"),
      "Proline" = c("K00931", "K00286", "K00318", "P5CS", "P5CR", "ProDH", "proline"),
      "Betaine/BADH" = c("K00130", "K00137", "BADH", "betaine", "CMO", "choline monooxygenase"),
      "LEA/Dehydrin" = c("LEA", "dehydrin", "DHN", "late embryogenesis"),
      "Cell wall" = c("K01179", "K01183", "K01198", "cellulase", "xyloglucan", "pectinesterase", "pectin", "expansin"),
      "Glycolysis" = c("glycolysis", "hexokinase", "phosphofructokinase", "pyruvate kinase"),
      "PPP" = c("pentose phosphate", "G6PDH", "6-phosphogluconate"),
      "TCA/Pyruvate" = c("pyruvate", "citrate cycle", "TCA", "malate", "succinate")
    )
  )
)

############################################################
## OrgDb + pathway / KO mapping
############################################################

cat("── Loading OrgDb ──\n")

ensure_orgdb <- function(pkg_name, pkg_url, install_missing = FALSE) {
  if (!requireNamespace(pkg_name, quietly = TRUE)) {
    if (!install_missing) {
      stop("Missing OrgDb: ", pkg_name)
    }
    install.packages(pkg_url, repos = NULL, type = "source")
  }
  suppressPackageStartupMessages(library(pkg_name, character.only = TRUE))
}

get_orgdb_object <- function(pkg_name) {
  ns <- asNamespace(pkg_name)

  if (exists(pkg_name, envir = ns, inherits = FALSE)) {
    return(get(pkg_name, envir = ns))
  }

  for (o in ls(ns, all.names = TRUE)) {
    x <- try(get(o, envir = ns), silent = TRUE)
    if (!inherits(x, "try-error") && inherits(x, "OrgDb")) {
      return(x)
    }
  }

  stop("No OrgDb object found in package: ", pkg_name)
}

ensure_orgdb(ORGDB_PKG, ORGDB_URL, install_missing = INSTALL_MISSING_PKGS)
OrgDb_obj <- get_orgdb_object(ORGDB_PKG)

cat("  OrgDb columns:\n")
print(AnnotationDbi::columns(OrgDb_obj))

stopifnot(file.exists(map_file))

map_df <- read.csv(map_file, stringsAsFactors = FALSE) |>
  dplyr::select(my_gene_id, plant2t_id) |>
  dplyr::mutate(
    my_gene_id = trimws(as.character(my_gene_id)),
    plant2t_id = trimws(as.character(plant2t_id))
  ) |>
  dplyr::filter(!is.na(my_gene_id), my_gene_id != "") |>
  dplyr::filter(!is.na(plant2t_id), plant2t_id != "") |>
  dplyr::distinct()

all_plant2t_ids <- unique(map_df$plant2t_id)

############################################################
## Pathway -> gene
############################################################

pathway_gene_raw <- tryCatch({
  AnnotationDbi::select(
    OrgDb_obj,
    keys = all_plant2t_ids,
    columns = c("Pathway", "GID"),
    keytype = "GID"
  ) |>
    dplyr::filter(!is.na(Pathway), Pathway != "", !is.na(GID), GID != "") |>
    dplyr::distinct(Pathway, GID)
}, error = function(e) {
  message("Pathway query failed: ", conditionMessage(e))
  data.frame(Pathway = character(0), GID = character(0))
})

cat("  Pathway-gene pairs:", nrow(pathway_gene_raw), "\n")

############################################################
## KO -> gene, if available
############################################################

has_KO <- "KO" %in% AnnotationDbi::columns(OrgDb_obj)

ko_gene_raw <- NULL

if (has_KO) {
  ko_gene_raw <- tryCatch({
    AnnotationDbi::select(
      OrgDb_obj,
      keys = all_plant2t_ids,
      columns = c("KO", "GID"),
      keytype = "GID"
    ) |>
      dplyr::filter(!is.na(KO), KO != "", !is.na(GID), GID != "") |>
      dplyr::distinct(KO, GID)
  }, error = function(e) {
    message("KO query failed: ", conditionMessage(e))
    NULL
  })

  if (!is.null(ko_gene_raw)) {
    cat("  KO-gene pairs:", nrow(ko_gene_raw), "\n")
  }
} else {
  cat("  KO column not available in OrgDb; subfamily assignment will rely more on annotation terms.\n")
}

############################################################
## Map PlantT2T IDs to my_gene_id
############################################################

pathway_gene <- pathway_gene_raw |>
  dplyr::inner_join(map_df, by = c("GID" = "plant2t_id")) |>
  dplyr::distinct(Pathway, my_gene_id)

ko_gene <- NULL

if (!is.null(ko_gene_raw)) {
  ko_gene <- ko_gene_raw |>
    dplyr::inner_join(map_df, by = c("GID" = "plant2t_id")) |>
    dplyr::distinct(KO, my_gene_id)
}

############################################################
## Normalize pathway IDs
############################################################

strip_pathway_prefix <- function(x) {
  gsub("^[a-zA-Z]+", "", x)
}

pathway_gene$pathway_num <- strip_pathway_prefix(pathway_gene$Pathway)

############################################################
## KEGG pathway control table
############################################################

all_requested_pathways <- lapply(FAMILIES, function(fam) {
  data.frame(
    Family = fam$label,
    Family_name = fam$name,
    KEGG_ID = fam$kegg_ids,
    pathway_num = strip_pathway_prefix(fam$kegg_ids),
    stringsAsFactors = FALSE
  )
}) |>
  dplyr::bind_rows()

pathway_usage <- all_requested_pathways |>
  dplyr::left_join(
    pathway_gene |>
      dplyr::distinct(pathway_num, my_gene_id) |>
      dplyr::count(pathway_num, name = "n_genes_in_OrgDb"),
    by = "pathway_num"
  ) |>
  dplyr::mutate(
    n_genes_in_OrgDb = ifelse(is.na(n_genes_in_OrgDb), 0L, n_genes_in_OrgDb),
    status = ifelse(n_genes_in_OrgDb > 0, "Recovered", "No_gene_recovered")
  )

############################################################
## Assign genes per family
############################################################

cat("\n── Assigning genes to functional families via KEGG ──\n")

for (fam in FAMILIES) {
  kegg_nums <- strip_pathway_prefix(fam$kegg_ids)

  fg <- pathway_gene |>
    dplyr::filter(pathway_num %in% kegg_nums) |>
    dplyr::pull(my_gene_id) |>
    unique()

  assign(paste0("fam_genes_", fam$name), fg, envir = .GlobalEnv)

  cat("  ", fam$label, ":", length(fg), "genes\n")
}

############################################################
## Annotation file for function terms
############################################################

stopifnot(file.exists(ANNOT_FILE))

annot <- read.delim(
  ANNOT_FILE,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  quote = "",
  check.names = FALSE
)

colnames(annot) <- trimws(colnames(annot))

if (!"gene_ID" %in% colnames(annot)) {
  stop("Column 'gene_ID' not found in annotation file.")
}

if (!"function" %in% colnames(annot)) {
  stop("Column 'function' not found in annotation file.")
}

annot$func_clean <- ifelse(is.na(annot[["function"]]), "", annot[["function"]])

annot_map <- annot |>
  dplyr::select(gene_ID, func_clean) |>
  dplyr::inner_join(map_df, by = c("gene_ID" = "plant2t_id")) |>
  dplyr::distinct(my_gene_id, .keep_all = TRUE)

############################################################
## Helper functions
############################################################

safe_regex <- function(patterns) {
  patterns <- patterns[!is.na(patterns)]
  patterns <- patterns[patterns != ""]
  if (length(patterns) == 0) return("")
  paste(patterns, collapse = "|")
}

save_pheatmap_pdf_svg <- function(mat,
                                  annotation_col = NULL,
                                  annotation_colors = NULL,
                                  file_base,
                                  colors,
                                  breaks,
                                  main = NULL,
                                  show_rownames = FALSE,
                                  cluster_cols = FALSE,
                                  cell_size_pt = HEATMAP_CELL_SIZE_PT) {

  n_col <- ncol(mat)
  n_row <- nrow(mat)

  width_in  <- max(7, (n_col * cell_size_pt + HEATMAP_MARGIN_W_PT) / 72)
  height_in <- max(5, (n_row * cell_size_pt + HEATMAP_MARGIN_H_PT) / 72)

  ph <- pheatmap::pheatmap(
    mat,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    color = colors,
    breaks = breaks,
    main = main,
    show_rownames = show_rownames,
    cluster_cols = cluster_cols,
    silent = TRUE,
    fontsize = 9,
    border_color = NA,
    cellwidth = cell_size_pt,
    cellheight = cell_size_pt
  )

  grDevices::pdf(paste0(file_base, ".pdf"), width = width_in, height = height_in)
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  grDevices::dev.off()

  svglite::svglite(paste0(file_base, ".svg"), width = width_in, height = height_in)
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  grDevices::dev.off()

  invisible(ph)
}

assign_subfamily <- function(gene_ids, annot_map, ko_gene, subfam_rules) {

  df <- data.frame(Gene = gene_ids, stringsAsFactors = FALSE) |>
    dplyr::left_join(
      annot_map |>
        dplyr::select(my_gene_id, func_clean),
      by = c("Gene" = "my_gene_id")
    )

  if (!"func_clean" %in% colnames(df)) {
    df$func_clean <- ""
  }

  df$func_clean[is.na(df$func_clean)] <- ""

  if (!is.null(ko_gene)) {
    ko_lookup <- ko_gene |>
      dplyr::filter(my_gene_id %in% gene_ids) |>
      dplyr::group_by(my_gene_id) |>
      dplyr::summarise(KOs = paste(unique(KO), collapse = ";"), .groups = "drop")

    df <- df |>
      dplyr::left_join(ko_lookup, by = c("Gene" = "my_gene_id"))
  } else {
    df$KOs <- NA_character_
  }

  if (!"KOs" %in% colnames(df)) {
    df$KOs <- NA_character_
  }

  df$KOs[is.na(df$KOs)] <- ""
  df$Subfamily <- "Other"

  for (sf in names(subfam_rules)) {
    pats <- subfam_rules[[sf]]

    ko_pats <- pats[grepl("^K[0-9]{4,5}$", pats)]
    txt_pats <- pats[!grepl("^K[0-9]{4,5}$", pats)]

    hit <- rep(FALSE, nrow(df))

    if (length(ko_pats) > 0 && !is.null(ko_gene)) {
      ko_regex <- safe_regex(ko_pats)
      if (ko_regex != "") {
        hit <- hit | grepl(ko_regex, df$KOs, ignore.case = FALSE)
      }
    }

    if (length(txt_pats) > 0) {
      txt_regex <- safe_regex(txt_pats)
      if (txt_regex != "") {
        hit <- hit | grepl(txt_regex, df$func_clean, ignore.case = TRUE)
      }
    }

    df$Subfamily[hit & df$Subfamily == "Other"] <- sf
  }

  df |>
    dplyr::select(Gene, Subfamily)
}

make_logfc_square_plot <- function(fam_de_st,
                                   annot_map,
                                   ko_gene,
                                   subfam_rules,
                                   fam_label,
                                   file_base,
                                   tile_size_pt = LOGFC_TILE_SIZE_PT,
                                   max_genes = LOGFC_MAX_GENES,
                                   clamp = LOGFC_CLAMP) {

  df <- fam_de_st |>
    dplyr::filter(Status %in% c("Up", "Down")) |>
    dplyr::mutate(logFC_plot = pmax(pmin(logFC, clamp), -clamp))

  if (nrow(df) == 0) {
    cat("    Skip LogFC: no DE\n")
    return(invisible(NULL))
  }

  subfam_df <- assign_subfamily(
    unique(df$Gene),
    annot_map,
    ko_gene,
    subfam_rules
  )

  df <- df |>
    dplyr::left_join(subfam_df, by = "Gene")

  gene_order <- df |>
    dplyr::group_by(Subfamily, Gene) |>
    dplyr::summarise(max_fc = max(abs(logFC), na.rm = TRUE), .groups = "drop") |>
    dplyr::arrange(Subfamily, dplyr::desc(max_fc)) |>
    dplyr::slice_head(n = max_genes) |>
    dplyr::pull(Gene)

  df <- df |>
    dplyr::filter(Gene %in% gene_order)

  gene_subfam <- df |>
    dplyr::distinct(Gene, Subfamily) |>
    dplyr::arrange(match(Gene, gene_order))

  contrast_order <- unique(fam_de_st$Contrast)

  plot_df <- expand.grid(
    Gene = gene_order,
    Contrast = contrast_order,
    stringsAsFactors = FALSE
  ) |>
    dplyr::left_join(
      df |>
        dplyr::select(Gene, Contrast, logFC_plot, FDR, Status, Subfamily),
      by = c("Gene", "Contrast")
    ) |>
    dplyr::left_join(
      gene_subfam,
      by = "Gene",
      suffix = c("", ".fixed")
    ) |>
    dplyr::mutate(
      Subfamily = dplyr::coalesce(Subfamily, Subfamily.fixed, "Other"),
      Gene = factor(Gene, levels = rev(gene_order)),
      Contrast = factor(Contrast, levels = contrast_order),
      Subfamily = factor(Subfamily, levels = unique(gene_subfam$Subfamily))
    )

  n_gene <- length(gene_order)
  n_ct <- length(contrast_order)

  w <- max(6, (n_ct * tile_size_pt + LOGFC_MARGIN_W_PT) / 72)
  h <- max(4, (n_gene * tile_size_pt + LOGFC_MARGIN_H_PT) / 72)

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = Contrast, y = Gene, fill = logFC_plot)
  ) +
    ggplot2::geom_tile(color = "grey80", linewidth = 0.25) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-clamp, clamp),
      na.value = "white",
      name = expression(log[2]~FC)
    ) +
    ggplot2::facet_grid(
      Subfamily ~ .,
      scales = "free_y",
      space = "free_y",
      switch = "y"
    ) +
    ggplot2::labs(title = fam_label, x = NULL, y = NULL) +
    theme_pub(9) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      axis.text.y = ggplot2::element_text(size = 6),
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", size = 8),
      strip.background = ggplot2::element_rect(fill = "grey90", colour = "grey70"),
      panel.grid = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(0.15, "lines"),
      legend.position = "bottom"
    )

  ggplot2::ggsave(paste0(file_base, ".pdf"), p, width = w, height = h, units = "in")
  ggplot2::ggsave(paste0(file_base, ".svg"), p, width = w, height = h, units = "in")

  write.csv(plot_df, paste0(file_base, "_data.csv"), row.names = FALSE)

  cat("    LogFC square:", n_gene, "genes |", n_ct, "contrasts | PDF+SVG\n")

  invisible(p)
}

make_heatmap_merged <- function(gene_ids,
                                logcpm,
                                meta2,
                                groups_order,
                                title_str,
                                file_base,
                                show_rownames = FALSE,
                                max_genes = HEATMAP_MAX_GENES,
                                clamp = HEATMAP_ZSCORE_CLAMP) {

  genes_in <- intersect(gene_ids, rownames(logcpm))

  if (length(genes_in) < 2) {
    cat("    Skip heatmap (<2 genes)\n")
    return(invisible(NULL))
  }

  if (length(genes_in) > max_genes) {
    rv <- matrixStats::rowVars(logcpm[genes_in, , drop = FALSE])
    genes_in <- genes_in[order(rv, decreasing = TRUE)[seq_len(max_genes)]]
  }

  group_means <- sapply(groups_order, function(g) {
    samps <- meta2$Sample[meta2$GenoTemp == g]
    if (length(samps) == 0) {
      return(rep(NA, length(genes_in)))
    }
    rowMeans(logcpm[genes_in, samps, drop = FALSE])
  })

  if (!is.matrix(group_means)) {
    group_means <- matrix(
      group_means,
      nrow = 1,
      dimnames = list(genes_in[1], groups_order)
    )
  }

  disp_names <- sapply(colnames(group_means), function(g) {
    parts <- strsplit(g, "_")[[1]]
    paste0(parts[1], "_", temp_display[parts[2]])
  })

  colnames(group_means) <- disp_names

  mat_z <- zscore_rows(group_means)
  mat_z[mat_z > clamp] <- clamp
  mat_z[mat_z < -clamp] <- -clamp

  ann_col <- data.frame(
    Genotype = sub("_.*$", "", colnames(mat_z)),
    Temperature = sub("^[^_]+_", "", colnames(mat_z)),
    row.names = colnames(mat_z)
  )

  ann_colors <- list(
    Genotype = geno_colors,
    Temperature = setNames(temp_colors, temp_display)
  )

  save_pheatmap_pdf_svg(
    mat = mat_z,
    annotation_col = ann_col,
    annotation_colors = ann_colors,
    file_base = file_base,
    colors = hm_cols,
    breaks = seq(-clamp, clamp, length.out = length(hm_cols) + 1),
    main = title_str,
    show_rownames = show_rownames & (nrow(mat_z) <= 60),
    cluster_cols = FALSE
  )

  write.csv(
    data.frame(Gene = rownames(mat_z), mat_z, check.names = FALSE),
    paste0(file_base, "_zscore.csv"),
    row.names = FALSE
  )

  write.csv(
    data.frame(Gene = rownames(group_means), group_means, check.names = FALSE),
    paste0(file_base, "_meanLogCPM.csv"),
    row.names = FALSE
  )

  cat("    Heatmap:", nrow(mat_z), "genes | PDF+SVG\n")

  invisible(mat_z)
}

############################################################
## Load expression and DEG data
############################################################

pattern_run <- paste0("^", SAMPLING_TIME_CHOSEN, "_Merged_BothGenotypes_")

main_dir <- find_latest_complete_run(
  base_out,
  pattern_run,
  required_relpaths = c("01_edgeR_fit", "05_DEG_Contrasts/DEG_Tables")
)

cat("\n── Using run directory ──\n")
cat(main_dir, "\n")

y <- readRDS(
  file.path(
    main_dir,
    "01_edgeR_fit",
    paste0("dge_MERGED_", SAMPLING_TIME_CHOSEN, ".rds")
  )
)

logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)

meta2 <- y$samples
meta2$Sample <- rownames(meta2)

if (!"GenoTemp" %in% colnames(meta2)) {
  meta2$GenoTemp <- paste(meta2$Genotype, meta2$Temperature, sep = "_")
}

groups_order <- HEATMAP_GROUPS_ORDER[
  HEATMAP_GROUPS_ORDER %in% unique(meta2$GenoTemp)
]

dir_out <- file.path(main_dir, "10_Functional_Families_KEGG_Enhanced")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

log_msg <- init_logger(file.path(dir_out, "pipeline_04c_KEGG_enhanced.log"))

write.csv(
  pathway_usage,
  file.path(dir_out, "KEGG_pathway_usage_summary.csv"),
  row.names = FALSE
)

cat("\n── KEGG pathway usage summary written ──\n")
cat("  ", file.path(dir_out, "KEGG_pathway_usage_summary.csv"), "\n")

############################################################
## DEG tables
############################################################

dir_deg <- file.path(main_dir, "05_DEG_Contrasts", "DEG_Tables")

deg_files <- list.files(
  dir_deg,
  pattern = "^DEG_[^S].*\\.csv$",
  full.names = TRUE
)

deg_files <- deg_files[
  !grepl("summary|SIGNIFICANT|LRT", basename(deg_files), ignore.case = TRUE)
]

if (length(deg_files) == 0) {
  stop("No DEG files found in: ", dir_deg)
}

contrast_labels <- sub("^DEG_(.*)\\.csv$", "\\1", basename(deg_files))

all_deg <- lapply(seq_along(contrast_labels), function(i) {
  df <- read.csv(deg_files[i], check.names = FALSE)

  if (!"FDR" %in% colnames(df)) {
    stop("FDR column not found in: ", deg_files[i])
  }

  df$FDR[is.na(df$FDR)] <- 1

  if (!"Gene" %in% colnames(df)) {
    df$Gene <- rownames(df)
  }

  df$Contrast <- contrast_labels[i]

  make_status(df, alpha, lfc_threshold)
}) |>
  dplyr::bind_rows()

all_sig <- all_deg |>
  dplyr::filter(Status %in% c("Up", "Down"))

de_genes <- unique(all_sig$Gene)

############################################################
## Per-family analysis
############################################################

summary_rows <- list()

for (fam in FAMILIES) {

  cat("\n  ──", fam$label, "──\n")

  dir_fam <- file.path(dir_out, fam$name)
  dir.create(dir_fam, recursive = TRUE, showWarnings = FALSE)

  fam_genes <- get(paste0("fam_genes_", fam$name), envir = .GlobalEnv)
  fam_expr  <- intersect(fam_genes, rownames(logcpm))
  fam_de    <- intersect(fam_genes, de_genes)

  cat("    KEGG:", length(fam_genes),
      "| Expressed:", length(fam_expr),
      "| DE:", length(fam_de), "\n")

  ##########################################################
  ## KEGG provenance table
  ##########################################################

  kegg_prov <- pathway_gene |>
    dplyr::filter(
      my_gene_id %in% fam_genes,
      pathway_num %in% strip_pathway_prefix(fam$kegg_ids)
    ) |>
    dplyr::left_join(
      annot_map |>
        dplyr::select(my_gene_id, func_clean),
      by = "my_gene_id"
    ) |>
    dplyr::distinct(my_gene_id, Pathway, pathway_num, func_clean)

  write.csv(
    kegg_prov,
    file.path(dir_fam, paste0(fam$name, "_KEGG_provenance.csv")),
    row.names = FALSE
  )

  ##########################################################
  ## Subfamily assignment table
  ##########################################################

  if (length(fam_genes) > 0) {
    fam_subfam <- assign_subfamily(
      fam_genes,
      annot_map = annot_map,
      ko_gene = ko_gene,
      subfam_rules = fam$subfamilies
    )

    write.csv(
      fam_subfam,
      file.path(dir_fam, paste0(fam$name, "_subfamily_assignment.csv")),
      row.names = FALSE
    )
  }

  ##########################################################
  ## Expression table
  ##########################################################

  if (length(fam_expr) > 0) {

    expr_mat <- sapply(groups_order, function(g) {
      samps <- meta2$Sample[meta2$GenoTemp == g]
      if (length(samps) == 0) {
        return(rep(NA, length(fam_expr)))
      }
      rowMeans(logcpm[fam_expr, samps, drop = FALSE])
    })

    if (!is.matrix(expr_mat)) {
      expr_mat <- matrix(
        expr_mat,
        nrow = 1,
        dimnames = list(fam_expr[1], groups_order)
      )
    }

    expr_tbl <- annot_map |>
      dplyr::filter(my_gene_id %in% fam_expr) |>
      dplyr::select(my_gene_id, gene_ID, func_clean) |>
      dplyr::left_join(
        as.data.frame(expr_mat) |>
          tibble::rownames_to_column("my_gene_id"),
        by = "my_gene_id"
      )

    write.csv(
      expr_tbl,
      file.path(dir_fam, paste0(fam$name, "_expression.csv")),
      row.names = FALSE
    )
  }

  ##########################################################
  ## DE per contrast
  ##########################################################

  fam_de_st <- all_deg |>
    dplyr::filter(Gene %in% fam_genes) |>
    dplyr::select(Gene, Contrast, logFC, FDR, Status)

  write.csv(
    fam_de_st,
    file.path(dir_fam, paste0(fam$name, "_DE_per_contrast.csv")),
    row.names = FALSE
  )

  ##########################################################
  ## LogFC square plot
  ##########################################################

  make_logfc_square_plot(
    fam_de_st,
    annot_map,
    ko_gene,
    fam$subfamilies,
    fam$label,
    file.path(dir_fam, paste0("LogFC_square_", fam$name))
  )

  ##########################################################
  ## Heatmaps
  ##########################################################

  make_heatmap_merged(
    fam_expr,
    logcpm,
    meta2,
    groups_order,
    paste0(fam$label, " — all expressed (", length(fam_expr), ")"),
    file.path(dir_fam, paste0("Heatmap_ALL_", fam$name)),
    show_rownames = (length(fam_expr) <= 50)
  )

  if (length(fam_de) >= 2) {
    make_heatmap_merged(
      fam_de,
      logcpm,
      meta2,
      groups_order,
      paste0(fam$label, " — DE (", length(fam_de), ")"),
      file.path(dir_fam, paste0("Heatmap_DE_", fam$name)),
      show_rownames = TRUE,
      max_genes = 80
    )
  }

  ##########################################################
  ## Classic logFC barplot for small families
  ##########################################################

  fam_sig <- fam_de_st |>
    dplyr::filter(Status %in% c("Up", "Down"))

  if (nrow(fam_sig) > 0 && length(unique(fam_sig$Gene)) <= 50) {

    p_fc <- ggplot2::ggplot(
      fam_sig |>
        dplyr::mutate(Status = factor(Status, levels = c("Down", "Up"))),
      ggplot2::aes(x = Gene, y = logFC, fill = Status)
    ) +
      ggplot2::geom_col(width = 0.7, alpha = 0.9) +
      ggplot2::facet_wrap(~ Contrast, scales = "free_x") +
      ggplot2::scale_fill_manual(values = ud_colors) +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = paste0(fam$label, " — logFC"),
        x = NULL,
        y = expression(log[2]~FC),
        fill = NULL
      ) +
      theme_pub(9) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))

    save_figure(
      p_fc,
      file.path(dir_fam, paste0("LogFC_", fam$name)),
      280,
      200
    )
  }

  ##########################################################
  ## Summary counts
  ##########################################################

  fam_sig_unique <- fam_sig |>
    dplyr::distinct(Gene, Status)

  fam_sig_events <- fam_sig |>
    dplyr::distinct(Gene, Contrast, Status)

  summary_rows[[fam$name]] <- data.frame(
    Category = fam$label,
    n_genome = length(fam_genes),
    n_expressed = length(fam_expr),
    n_DE_unique = length(fam_de),
    n_Up_unique = sum(fam_de %in% unique(fam_sig_unique$Gene[fam_sig_unique$Status == "Up"])),
    n_Down_unique = sum(fam_de %in% unique(fam_sig_unique$Gene[fam_sig_unique$Status == "Down"])),
    n_Up_events = sum(fam_sig_events$Status == "Up"),
    n_Down_events = sum(fam_sig_events$Status == "Down"),
    color = fam$color,
    stringsAsFactors = FALSE
  )
}

############################################################
## Grand summary
############################################################

grand <- dplyr::bind_rows(summary_rows)

grand$pct_DE_unique <- round(
  100 * grand$n_DE_unique / pmax(grand$n_expressed, 1),
  1
)

write.csv(
  grand |>
    dplyr::select(-color),
  file.path(dir_out, "GRAND_SUMMARY_04c_KEGG_enhanced.csv"),
  row.names = FALSE
)

############################################################
## Grand summary barplot
############################################################

bar_long <- grand |>
  dplyr::select(Category, n_Up_events, n_Down_events) |>
  tidyr::pivot_longer(
    c(n_Up_events, n_Down_events),
    names_to = "Direction",
    values_to = "n"
  ) |>
  dplyr::mutate(
    Direction = factor(
      ifelse(Direction == "n_Up_events", "Up", "Down"),
      levels = c("Down", "Up")
    ),
    Category = factor(Category, levels = rev(grand$Category))
  )

p_grand <- ggplot2::ggplot(
  bar_long,
  ggplot2::aes(x = Category, y = n, fill = Direction)
) +
  ggplot2::geom_col(
    position = "stack",
    width = 0.7,
    alpha = 0.9,
    colour = "white",
    linewidth = 0.2
  ) +
  ggplot2::geom_text(
    data = grand |>
      dplyr::mutate(Category = factor(Category, levels = rev(grand$Category))),
    ggplot2::aes(
      x = Category,
      y = n_Up_events + n_Down_events + 1,
      label = paste0(n_DE_unique, "/", n_expressed, " (", pct_DE_unique, "%)")
    ),
    inherit.aes = FALSE,
    hjust = -0.05,
    size = 2.8,
    colour = "grey30"
  ) +
  ggplot2::scale_fill_manual(values = ud_colors) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "DE genes per functional category — enhanced KEGG-based classification",
    subtitle = paste0(time_display[SAMPLING_TIME_CHOSEN], " | both genotypes"),
    x = NULL,
    y = "Number of DE events",
    fill = NULL
  ) +
  theme_pub(10) +
  ggplot2::theme(plot.margin = ggplot2::margin(5, 60, 5, 5))

save_figure(
  p_grand,
  file.path(dir_out, "Grand_summary_barplot_KEGG_enhanced"),
  300,
  180
)

############################################################
## Cross heatmap: category x contrast
############################################################

cross_list <- list()

for (fam in FAMILIES) {
  fg <- get(paste0("fam_genes_", fam$name), envir = .GlobalEnv)

  fam_ct <- all_sig |>
    dplyr::filter(Gene %in% fg) |>
    dplyr::distinct(Gene, Contrast) |>
    dplyr::count(Contrast, name = "n") |>
    dplyr::mutate(Category = fam$label)

  cross_list[[fam$name]] <- fam_ct
}

cross_df <- dplyr::bind_rows(cross_list)

write.csv(
  cross_df,
  file.path(dir_out, "Cross_category_contrast_counts_long.csv"),
  row.names = FALSE
)

if (nrow(cross_df) > 0) {

  cross_mat <- cross_df |>
    tidyr::pivot_wider(
      names_from = Contrast,
      values_from = n,
      values_fill = 0
    ) |>
    tibble::column_to_rownames("Category") |>
    as.matrix()

  write.csv(
    data.frame(Category = rownames(cross_mat), cross_mat, check.names = FALSE),
    file.path(dir_out, "Cross_category_contrast_counts_matrix.csv"),
    row.names = FALSE
  )

  if (nrow(cross_mat) >= 2 && ncol(cross_mat) >= 2) {

    cw <- max(7, (ncol(cross_mat) * HEATMAP_CELL_SIZE_PT + HEATMAP_MARGIN_W_PT) / 72)
    ch <- max(5, (nrow(cross_mat) * HEATMAP_CELL_SIZE_PT + HEATMAP_MARGIN_H_PT) / 72)

    ph_cross <- pheatmap::pheatmap(
      cross_mat,
      display_numbers = TRUE,
      number_format = "%d",
      color = grDevices::colorRampPalette(c("white", "#C6DBEF", "#08519C"))(50),
      cluster_cols = FALSE,
      main = "DE genes per category x contrast — enhanced KEGG",
      fontsize = 9,
      border_color = "grey90",
      silent = TRUE,
      cellwidth = HEATMAP_CELL_SIZE_PT,
      cellheight = HEATMAP_CELL_SIZE_PT
    )

    grDevices::pdf(
      file.path(dir_out, "Cross_category_contrast_heatmap_KEGG_enhanced.pdf"),
      width = cw,
      height = ch
    )
    grid::grid.newpage()
    grid::grid.draw(ph_cross$gtable)
    grDevices::dev.off()

    svglite::svglite(
      file.path(dir_out, "Cross_category_contrast_heatmap_KEGG_enhanced.svg"),
      width = cw,
      height = ch
    )
    grid::grid.newpage()
    grid::grid.draw(ph_cross$gtable)
    grDevices::dev.off()
  }
}

############################################################
## Extra diagnostic: genes assigned to multiple families
############################################################

family_gene_membership <- lapply(FAMILIES, function(fam) {
  fg <- get(paste0("fam_genes_", fam$name), envir = .GlobalEnv)
  data.frame(
    Gene = fg,
    Category = fam$label,
    Family_name = fam$name,
    stringsAsFactors = FALSE
  )
}) |>
  dplyr::bind_rows()

write.csv(
  family_gene_membership,
  file.path(dir_out, "Gene_family_membership_all.csv"),
  row.names = FALSE
)

multi_family_genes <- family_gene_membership |>
  dplyr::group_by(Gene) |>
  dplyr::summarise(
    n_categories = dplyr::n_distinct(Category),
    Categories = paste(unique(Category), collapse = " | "),
    .groups = "drop"
  ) |>
  dplyr::filter(n_categories > 1) |>
  dplyr::arrange(dplyr::desc(n_categories), Gene)

write.csv(
  multi_family_genes,
  file.path(dir_out, "Genes_assigned_to_multiple_categories.csv"),
  row.names = FALSE
)

############################################################
## Session info
############################################################

sink(file.path(dir_out, "sessionInfo_04c_KEGG_enhanced.txt"))
print(sessionInfo())
sink()

log_msg("DONE 04c enhanced KEGG functional families")

cat("\n✓ Part 04c complete — enhanced KEGG-based functional families, PDF+SVG\n")
cat("Output directory:\n")
cat(dir_out, "\n")
