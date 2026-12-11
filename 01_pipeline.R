# =====================================================================================
# 01_pipeline_ipsc.R
# Which TFs separate each cell type from its competitors, and which node owns each TF?
#
# Input : IG, gradients, model input and cell metadata
# Output: RUN_DIR/tables/tf_master.csv
#
# 1. Per level: drop unusable cells, scale IG per cell, balance classes to N_BAL
# 2. Per target vs pooled competitors (flat: Lineage, Type; siblings: Subtype, State):
#    Cohen's d, decoy null, net exceedance (95th/5th pct), empirical Bayes FDR, double negative
# 3. Master table over the 4 levels; assign each passing TF to its owner node
#
# Pass: q < FDR_CUT, z > 0, d > decoy null, not double negative, d >= D_MIN
# =====================================================================================

source("/Users/akauro/IG_analysis_pipeline/FINALS_v2/scripts_ipsc/files/00_config_ipsc.R")

GROUPS <- c("Pass", "Double neg", "Fails d null", "Not passing")


#### PART 1. Data preparation ####

# Read a binary float32 matrix (cells x TFs, stored row by row)
read_matrix      <- function(file_name, n_cells, tf_names) {
  connection <- file(file.path(INPUT_DIR, file_name), "rb")
  on.exit(close(connection))
  values <- readBin(connection, "double", n = n_cells * length(tf_names), size = 4, endian = "little")
  matrix(values, nrow = n_cells, byrow = TRUE, dimnames = list(NULL, tf_names))
}

# One level's analysis data: 
# kept cells, scaled and balanced IG, class means of input and gradient
build_level_data <- function(level) {
  
  tf_names      <- readLines(file.path(INPUT_DIR, "regulons_950_column_order.txt"))
  metadata      <- as.data.frame(read_parquet(file.path(INPUT_DIR, "cells_meta.parquet")))
  n_cells       <- nrow(metadata)
  label_column  <- LABEL_COL_BY_LEVEL[[level]]
  parent_column <- PARENT_COL_BY_LEVEL[[level]]
  labels        <- metadata[[label_column]]
  parents       <- if (is.na(parent_column)) rep(NA, n_cells) else metadata[[parent_column]]
  ig            <- read_matrix(paste0("IG_", label_column, ".dat"), n_cells, tf_names)
  
  # Keep cells that are labelled, have IG and are not a "_General" class; keep TFs with any IG signal
  keep          <- !is.na(labels) & !is.na(ig[, 1]) & !grepl(DROP_PATTERN, labels, ignore.case = TRUE)
  labels        <- labels[keep]
  parents       <- parents[keep]
  tf_cols       <- tf_names[colSums(abs(ig[keep, , drop = FALSE])) > 0]
  ig            <- ig[keep, tf_cols, drop = FALSE]
  classes       <- unique(labels)
  cat(level, ": cells kept", sum(keep), "| removed", sum(!keep), "| TFs analysed", length(tf_cols), "\n")
  
  # Mean model input and mean gradient per class (all kept cells), for the double negative filter
  class_means   <- function(file_name) {
    m <- read_matrix(file_name, n_cells, tf_names)[keep, tf_cols, drop = FALSE]
    t(sapply(classes, function(ct) colMeans(m[labels == ct, , drop = FALSE])))
  }
  mean_input    <- class_means("X_input.dat")
  mean_gradient <- class_means(paste0("grad_", label_column, ".dat"))
  
  # Scale: each cell's IG divided by its total absolute IG
  if (IG_SCALE == "norm") {
    total_abs_ig <- rowSums(abs(ig))
    ig           <- ig / ifelse(total_abs_ig == 0, 1, total_abs_ig)
  }
  
  # Balance: every class gets N_BAL cells (downsampled, or all cells plus draws with replacement)
  set.seed(SEED_BALANCE)
  rows    <- unlist(lapply(classes, function(ct) {
    r <- which(labels == ct)
    if (length(r) >= N_BAL) sample(r, N_BAL) else c(r, sample(r, N_BAL - length(r), replace = TRUE))
  }))
  labels  <- labels[rows]
  parents <- parents[rows]
  
  # Calibration run: random labels (within each parent at sibling levels)
  if (SHUFFLE_LABELS) {
    set.seed(SEED_SHUFFLE)
    labels <- if (COMPARISON_BY_LEVEL[[level]] == "siblings") ave(labels, parents, FUN = sample) else sample(labels)
    cat("Labels shuffled: calibration run\n")
  }
  
  list(level         = level,
       tf_cols       = tf_cols,
       ig            = ig[rows, , drop = FALSE],
       labels        = labels,
       parents       = parents,
       classes       = unique(labels),
       mean_input    = mean_input,
       mean_gradient = mean_gradient)
}


#### PART 2. ANALYSE EVERY TARGET OF EVERY LEVEL ####

# Balanced, scaled IG of one class (cells x TFs)
class_ig        <- function(data, cell_type) data$ig[data$labels == cell_type, , drop = FALSE]

# Competitors: all other classes (flat levels), or classes with the same parent (sibling levels)
competitors_of  <- function(data, target, target_parent) {
  if (COMPARISON_BY_LEVEL[[data$level]] == "flat") return(setdiff(data$classes, target))
  setdiff(unique(data$labels[data$parents %in% na.omit(target_parent)]), target)
}

# Share of target cells above the reference's UPPER_PCT and below its LOWER_PCT, per TF
exceedance      <- function(target_ig, ref_ig) {
  list(above = colMeans(sweep(target_ig, 2, apply(ref_ig, 2, quantile, UPPER_PCT), ">")),
       below = colMeans(sweep(target_ig, 2, apply(ref_ig, 2, quantile, LOWER_PCT), "<")))
}

# Pooled standard deviation of two groups
pooled_sd       <- function(var_a, n_a, var_b, n_b) sqrt(((n_a - 1) * var_a + (n_b - 1) * var_b) / (n_a + n_b - 2))

# Cohen's d of the target against the background, per TF (constant TF -> 0)
cohens_d        <- function(target_ig, background_ig) {
  d <- (colMeans(target_ig) - colMeans(background_ig)) /
    pooled_sd(apply(target_ig, 2, var), nrow(target_ig), apply(background_ig, 2, var), nrow(background_ig))
  d[is.nan(d)] <- 0
  d
}

# Decoy null: d of a fake TF (FAKE_N values drawn from all of the target's IG values), ROUNDS times;
# threshold = NULL_PCT quantile per TF
decoy_null      <- function(target_ig, background_ig) {
  set.seed(SEED_DECOY)
  values  <- as.vector(target_ig)
  bg_mean <- colMeans(background_ig)
  bg_var  <- apply(background_ig, 2, var)
  fake_d  <- t(sapply(seq_len(ROUNDS), function(i) {
    fake <- sample(values, FAKE_N)
    (mean(fake) - bg_mean) / pooled_sd(var(fake), FAKE_N, bg_var, nrow(background_ig))
  }))
  apply(fake_d, 2, quantile, NULL_PCT, na.rm = TRUE)
}

# Empirical Bayes FDR: robust z of net exceedance -> empirical null (locfdr; fallback N(0, 1)) -> q-values
empirical_fdr   <- function(net_shift) {
  z    <- (net_shift - median(net_shift)) / mad(net_shift)
  fit  <- tryCatch(locfdr(z, nulltype = 1, plot = 0), error = function(e) NULL)
  null <- if (is.null(fit)) c(delta = 0, sigma = 1, p0 = 1) else fit$fp0["mlest", c("delta", "sigma", "p0")]
  p    <- pnorm(z, null[["delta"]], null[["sigma"]], lower.tail = FALSE)
  list(z = z, q = qvalue(p, pi0 = min(1, null[["p0"]]))$qvalues)
}

# Group: Not passing -> Fails d null -> Double neg -> Pass, checked in that order
assign_group    <- function(significant, d, d_null, double_neg) {
  group <- ifelse(!(significant & d >= D_MIN), "Not passing",
                  ifelse(!(d > d_null),        "Fails d null",
                         ifelse(double_neg,    "Double neg",
                                "Pass")))
  factor(group, GROUPS)
}

# One target: all statistics for every TF
analyse_target  <- function(data, target) {
  
  target_parent <- unique(data$parents[data$labels == target])[1]
  competitors   <- competitors_of(data, target, target_parent)
  if (length(competitors) == 0) {
    cat("  no competitors, skipped:", target, "\n")
    return(NULL)
  }
  cat(data$level, ":", target, format(Sys.time(), "%H:%M"), "\n")
  
  target_ig     <- class_ig(data, target)
  background_ig <- do.call(rbind, lapply(competitors, function(comp) class_ig(data, comp)))   # pooled competitors
  
  # 2a. Closest competitor (annotation only): lowest net exceedance against a single competitor
  net_by_comp   <- t(sapply(competitors, function(comp) {
    e <- exceedance(target_ig, class_ig(data, comp))
    e$above - e$below
  }))
  closest_row   <- apply(net_by_comp, 2, which.min)
  
  # 2b. Net exceedance, Cohen's d and decoy null against the pooled background
  e             <- exceedance(target_ig, background_ig)
  
  tab <- data.frame(level              = data$level,
                    parent             = target_parent,                            # raw hierarchy parent
                    cell_type          = target,
                    tf                 = data$tf_cols,
                    mean_ig            = colMeans(target_ig),                      # balanced scaled IG
                    mean_ig_background = colMeans(background_ig),                  # pooled competitors
                    mean_input         = data$mean_input[target, data$tf_cols],    # all kept cells
                    mean_gradient      = data$mean_gradient[target, data$tf_cols], # all kept cells
                    d                  = cohens_d(target_ig, background_ig),
                    d_null             = decoy_null(target_ig, background_ig),
                    closest_comp       = competitors[closest_row],
                    closest_net_shift  = net_by_comp[cbind(closest_row, seq_along(closest_row))],
                    share_above        = e$above,
                    share_below        = e$below,
                    net_shift          = e$above - e$below)
  
  # 2c. Significance
  fdr            <- empirical_fdr(tab$net_shift)
  tab$z          <- fdr$z
  tab$fdr        <- fdr$q
  significant    <- tab$fdr < FDR_CUT & tab$z > 0
  
  # 2d. Double negative and group
  tab$double_neg <- !SHUFFLE_LABELS & tab$mean_input < 0 & tab$mean_gradient < 0
  tab$group      <- assign_group(significant, tab$d, tab$d_null, tab$double_neg)
  
  tab            <- tab[order(-tab$net_shift), ]
  rownames(tab)  <- NULL
  tab
}

# One level: build its data once, analyse every target (targets without competitors drop out)
analyse_level   <- function(level) {
  cat("\n=====", level, "=====\n")
  data <- build_level_data(level)
  do.call(rbind, lapply(data$classes, analyse_target, data = data))
}

tf_master           <- do.call(rbind, lapply(LEVELS, analyse_level))
rownames(tf_master) <- NULL

#### PART 3. HIERARCHICAL IDENTITY ####
#
#   pass     group == "Pass" at this node
#   active   regulon activity >= INPUT_SHARE_MIN x the most active sibling's
#   shared   active and shared all the way down (rule in 3c)
#   owner    the node the TF is assigned to (rules and labels in 3c)
#
#   3a parent of each row   3b counts   3c identity   3d checks and save
#   
#   

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)



# 3a. PARENT OF EACH ROW
#     Placeholder nodes (in the hierarchy but not analysed) are skipped, so a node's
#     parent is its nearest analysed ancestor, which need not be one level up.

hierarchy <- load_hierarchy()
analysed  <- lapply(setNames(LEVELS, LEVELS), function(l) unique(tf_master$cell_type[tf_master$level == l]))


# Walk down a branch until analysed nodes are found, passing through placeholders
descend <- function(level_i, node) {
  if (level_i >= length(LEVELS)) return(NULL)
  
  kids <- children_of(hierarchy, LEVELS[level_i], node)
  if (length(kids) == 0) return(NULL)
  
  found   <- intersect(kids, analysed[[LEVELS[level_i + 1]]])
  skipped <- setdiff(kids,   analysed[[LEVELS[level_i + 1]]])
  
  out <- NULL
  if (length(found) > 0) out <- data.frame(child_level = LEVELS[level_i + 1], child = found)
  for (s in skipped) out <- rbind(out, descend(level_i + 1, s))
  out
}

child_parent <- NULL
for (i in seq_len(length(LEVELS) - 1)) {
  for (node in analysed[[LEVELS[i]]]) {
    kids <- descend(i, node)
    if (!is.null(kids)) {
      child_parent <- rbind(child_parent,
                            data.frame(parent_level = LEVELS[i],
                                       parent_node  = node,
                                       kids))
    }
  }
}

child_parent           <- unique(child_parent)

node_key               <- paste(tf_master$level, tf_master$cell_type)
child_key              <- paste(child_parent$child_level, child_parent$child)

tf_master$parent_level <- child_parent$parent_level[match(node_key, child_key)]
tf_master$parent_node  <- child_parent$parent_node[match(node_key, child_key)]

# Lineage of every node (a lineage node is its own lineage)
node_lineage           <- ifelse(tf_master$level == LEVELS[1],
                                 tf_master$cell_type,
                                 hierarchy$lineage[match(node_key, 
                                                         paste(hierarchy$level, hierarchy$node))])

# Shared by 3b to 3c
n                      <- nrow(tf_master)
passes                 <- tf_master$group %in% "Pass"
row_key                <- paste(node_key, tf_master$tf)
parent_row             <- match(paste(tf_master$parent_level, 
                                      tf_master$parent_node, 
                                      tf_master$tf), row_key)   # NA at Lineage

# Checks: fail here rather than produce a wrong table later
below                  <- tf_master$level != LEVELS[1]
sib_rows               <- COMPARISON_BY_LEVEL[tf_master$level] == "siblings"

stopifnot(!anyDuplicated(child_key),                                      # each node has one parent
          !anyNA(parent_row[below]),                                      # every row below Lineage finds its parent row
          !anyDuplicated(row_key),                                        # one row per node and TF
          all(table(node_key) == length(unique(tf_master$tf))),           # every node has every TF
          !anyNA(tf_master$mean_input),
          all(tapply(tf_master$parent[sib_rows],                          # siblings in the test (raw parent) =
                     paste(tf_master$parent_level, tf_master$parent_node)[sib_rows],  # siblings here (analysed parent)
                     function(x) length(unique(x))) == 1))



# 3b. COUNTS
#     Children of every row (same TF), and where else the TF passes at this level.

n_children         <- tabulate(parent_row, n)              # analysed children
n_children_passing <- tabulate(parent_row[passes], n)
n_siblings_passing <- n_children_passing[parent_row]       # including the node itself; NA at Lineage

# Sharing at this level (descriptive; 3d does not read it)
#   specific        passes at this node only
#   lineage_shared  passes at several nodes, all in one lineage
#   cross_lineage   passes at nodes in different lineages
level_tf          <- paste(tf_master$level, tf_master$tf)
n_level_passing   <- ave(as.integer(passes), level_tf, FUN = sum)
n_lineage_passing <- ave(as.integer(passes), level_tf, node_lineage, FUN = sum)

sharing <- ifelse(n_level_passing == 1,                 "specific",
                  ifelse(n_level_passing == n_lineage_passing, "lineage_shared",
                         "cross_lineage"))
sharing[!passes] <- NA


# 3c. IDENTITY
#   Deepest split wins: a TF belongs to the most specific node where its signal is shared.
#
#   active  regulon activity (mean_input, negative counts as 0) >= INPUT_SHARE_MIN x the most active sibling's
#   shared  a State always; a higher node if enough of its children are active AND share it themselves
#           (3+ children: at least half; 2 children: both; 1 child: that child)
#
#   Walk the tree top-down, one TF at a time:
#   1. A node that passes takes the TF, unless a node above already owns it.
#   2. It keeps the TF if it shares it (or has no children).
#   3. Otherwise the TF moves down along active children to the first node(s) that pass and share it,
#      any number of levels down; nodes passed through cannot claim it themselves. A passing node with
#      nothing below to take it claims it itself, unless it is an only child (same cells as its parent).
#   4. If nothing below takes it, the node keeps it.
#
#   <Level> TF     owns the TF
#   Handed down    took the TF but passed it down to a more specific node
#   Inherited      a node above owns it
#   Not identity   not owned here or above

level_rank <- match(tf_master$level, LEVELS)

# Each child's regulon activity (mean_input) as a share of its most active sibling's (negative counts as 0)
activity       <- pmax(tf_master$mean_input, 0)
sibling_max    <- ave(activity, parent_row, FUN = max)
activity_share <- ifelse(sibling_max > 0, activity / sibling_max, 0)
activity_share[is.na(parent_row)] <- NA                          # Lineage has no siblings
active         <- !is.na(activity_share) & activity_share >= INPUT_SHARE_MIN
children       <- split(seq_len(n), factor(parent_row, levels = seq_len(n)))   # child rows of every row


# Shared, bottom-up: 3+ children need at least half sharing (a broad TF is not lost to a few weak
# branches, e.g. SPI1 in Myeloid); 1-2 children need all (KLF1: only erythroid of 2 -> moves down)
shares <- rep(TRUE, n)
for (i in order(-level_rank)) {
  kids <- children[[i]]
  if (length(kids) > 0) {
    n_sharing <- sum(active[kids] & shares[kids])
    shares[i] <- if (length(kids) >= 3) n_sharing >= length(kids) / 2 else n_sharing > length(kids) / 2
  }
}


# Claimants below a node: along active children, the first node that passes and shares the TF;
# a passing node with no claimant below claims it itself, unless it is an only child
visited <- integer(0)
find_claimants <- function(i) {
  out  <- integer(0)
  kids <- children[[i]]
  visited <<- c(visited, kids)
  
  for (k in kids[active[kids]]) {
    if (passes[k] && shares[k]) {
      out <- c(out, k)
    } else {
      deeper <- find_claimants(k)
      out    <- c(out, if (length(deeper) > 0) deeper else if (passes[k] && length(kids) >= 2) k else integer(0))
    }
  }
  out
}


# Walk top-down; owner = row number of the node that owns the TF
owner    <- rep(NA_integer_, n)
handed   <- rep(FALSE, n)
claimant <- rep(FALSE, n)
blocked  <- rep(FALSE, n)

for (i in order(level_rank)) {
  
  p <- parent_row[i]
  if (!is.na(p) && !is.na(owner[p])) {
    owner[i] <- owner[p]                                         # inherited
    next
  }
  if (!passes[i] || (blocked[i] && !claimant[i])) next          # does not pass, or passed through by a hand-down
  
  if (length(children[[i]]) == 0 || shares[i]) {
    owner[i] <- i                                                # keeps it
  } else {
    visited <- integer(0)
    takers  <- find_claimants(i)
    if (length(takers) == 0) {
      owner[i] <- i                                              # nobody below takes it: keeps it
    } else {
      handed[i]        <- TRUE                                   # moves down to the takers
      claimant[takers] <- TRUE
      blocked[visited] <- TRUE
    }
  }
}

owns <- !is.na(owner) & owner == seq_len(n)


# Labels; each line overwrites the one above
identity               <- rep("Not identity", n)
identity[!is.na(owner)] <- "Inherited"
identity[owns]         <- paste(tf_master$level[owns], "TF")
identity[handed]       <- "Handed down"

# Core vs core + specialized: does any node inheriting the TF also pass it on its own?
specialized       <- identity == "Inherited" & passes            # inherited, but stands out among its siblings too
n_specialized     <- tabulate(owner[specialized], n)             # per owner: specialized nodes below it, any depth
core_type         <- ifelse(owns & n_specialized >  0, "core + specialized",
                            ifelse(owns,                       "core", NA))

# Helper columns: the counts and the decision behind each row
tf_master$n_children                       <- n_children
tf_master$n_children_passing               <- n_children_passing
tf_master$n_siblings_passing               <- n_siblings_passing
tf_master$n_level_passing                  <- n_level_passing
tf_master$sharing                          <- sharing
tf_master$activity_share                   <- activity_share
tf_master$shared                           <- shares
tf_master$owner_level                      <- tf_master$level[owner]
tf_master$owner_node                       <- tf_master$cell_type[owner]
tf_master$identity                         <- identity
tf_master$specialized                      <- specialized
tf_master$core_type                        <- core_type


# 3d. CHECKS AND SAVE
lvl_rank <- setNames(seq_along(LEVELS), LEVELS)

stopifnot(all(tf_master$owner_node[owns] == tf_master$cell_type[owns]),                               # owners name themselves
          all(lvl_rank[tf_master$owner_level] <= lvl_rank[tf_master$level], na.rm = TRUE))            # owners sit at or above the row


write.csv(tf_master, file.path(TABLE_DIR, "tf_master.csv"), row.names = FALSE, na = "")
table(tf_master$identity)                               # 4 labels per level: <Level> TF, Handed down, Inherited, Not passing

cat("\nidentity per level:\n")
print(table(tf_master$level, tf_master$identity))
sessionInfo()









