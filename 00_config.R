# ==============================================================================
# 00_config_ipsc.R
# Settings, paths and helpers shared by all scripts. Sourced at the top of:
#   01_pipeline_ipsc.R    IG -> statistics -> identity TF lists (passing TFs, identity levels)
#   02_plots_ipsc.R       all figures, from the outputs of 01_pipeline_ipsc.R
# ==============================================================================

library(arrow)
library(locfdr)
library(qvalue)

# 1. RUN ####
DATA                <- "IG_4_levels_IPSCs"                                      # input data folder
RUN_DATE            <- Sys.getenv("RUN_DATE", format(Sys.Date(), "%Y-%m-%d"))   # output folder; set RUN_DATE to reuse an earlier run
LEVELS              <- c("Lineage", "Type", "Subtype", "State")                 # top to bottom
IG_SCALE            <- "norm"                                                   # "raw" or "norm" (IG / sum |IG| per cell)
SHUFFLE_LABELS      <- FALSE                                                    # TRUE = calibration run with random labels                

# 2. PATHS ####
PROJECT_DIR         <- "/Users/akauro/IG_analysis_pipeline"
FINALS_DIR          <- file.path(PROJECT_DIR, "FINALS_v2")
INPUT_DIR           <- file.path(PROJECT_DIR, "input_data", DATA)
RUN_DIR             <- file.path(FINALS_DIR, "output", "ipsc", RUN_DATE)
TABLE_DIR           <- file.path(RUN_DIR, "tables")              
PLOT_DIR            <- file.path(RUN_DIR, "plots")              
CANONICAL_FILE      <- file.path(FINALS_DIR, "input", "canonical_TF_reference_merged_v2.csv")

# 3. STATISTICS ####
N_BAL               <- 1000                                                     # cells per class after balancing
FAKE_N              <- 1000                                                     # cells per fake TF (decoy null)
ROUNDS              <- 1000                                                     # fake TFs per target
NULL_PCT            <- 0.99                                                     # decoy null threshold = this quantile of fake d values
UPPER_PCT           <- 0.95                                                     # background upper quantile line
LOWER_PCT           <- 0.05                                                     # background lower quantile line
FDR_CUT             <- 0.01                                                   # Dirichlet posterior draws (reporting only)
DROP_PATTERN        <- "_General"
D_MIN               <- 0.8                                                      # pass needs Cohen's d >= D_MIN
INPUT_SHARE_MIN     <- 0.5                                                      # child is active if its activity >= this share of the most active sibling's (stated convention)
BROAD_LINEAGES      <- 3                                                        # broad_programme = identity nodes in more than this many lineages

# 4. SEEDS ####
SEED_BALANCE        <- 11                                                       # Part 1: balancing classes to N_BAL
SEED_SHUFFLE        <- 123                                                      # Part 1: label shuffle (calibration run only)
SEED_DECOY          <- 1                                                       # 2h: net exceedance intervals (reporting only)

# 5. COMPARISON GROUPS PER LEVEL ####
# "flat" = all other classes, "siblings" = classes with the same parent

COMPARISON_BY_LEVEL <- c(Lineage = "flat",    Type = "flat",    Subtype = "siblings", State = "siblings")
PARENT_COL_BY_LEVEL <- c(Lineage = NA,        Type = "Lineage", Subtype = "Type",     State = "Subtype")   # parent column in cells_meta.parquet
LABEL_COL_BY_LEVEL  <- c(Lineage = "Lineage", Type = "Type",    Subtype = "Subtype",  State = "State")     # label column in cells_meta.parquet


# 6. HELPERS ####

# Hierarchy: one row per node (level, node, parent, lineage); node names are unique within a level
load_hierarchy    <- function() {
  meta <- unique(as.data.frame(read_parquet(file.path(INPUT_DIR, "cells_meta.parquet"),
                                            col_select = unname(LABEL_COL_BY_LEVEL))))
  rows <- list()
  for (level in LEVELS) {
    parent_column <- PARENT_COL_BY_LEVEL[[level]]
    
    x <- unique(data.frame(level   = level,
                           node    = meta[[LABEL_COL_BY_LEVEL[[level]]]],
                           parent  = if (is.na(parent_column)) NA_character_ else meta[[parent_column]],
                           lineage = meta[["Lineage"]]))
    
    rows[[level]] <- x[!is.na(x$node) & !grepl(DROP_PATTERN, x$node, ignore.case = TRUE), ]
  }
  h <- do.call(rbind, rows)
  rownames(h) <- NULL
  if (any(duplicated(h[, c("level", "node")]))) {
    stop("A node has more than one parent: ", paste(unique(h$node[duplicated(h[, c("level", "node")])]), collapse = ", "))
  }
  return(h)
}

# Children of one node (names at the next level)
children_of       <- function(hierarchy, level, node) {
  child_level <- LEVELS[match(level, LEVELS) + 1]
  if (is.na(child_level)) return(character(0))
  hierarchy$node[hierarchy$level == child_level & hierarchy$parent %in% node]
}

# Canonical TFs (include_final = yes) mapped to the iPSC hierarchy
load_canonical    <- function() {
  x <- read.csv(CANONICAL_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  x <- x[tolower(trimws(x$include_final)) %in% "yes" & !is.na(x$ipsc_cell_type) & nzchar(x$ipsc_cell_type), ]
  unique(data.frame(Level = x$ipsc_level, `Cell type` = x$ipsc_cell_type, TF = trimws(x$tf), check.names = FALSE))
}

canonical_tfs_for <- function(canonical, cell_type, level) {
  unique(canonical$TF[tolower(canonical$Level) == tolower(level) & canonical$`Cell type` == cell_type])
}









