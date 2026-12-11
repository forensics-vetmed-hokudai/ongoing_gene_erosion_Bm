#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript fitch_parsimony_and_ci.R <rooted_tree.nwk> <binary_profiles.csv> <multistate_profiles.csv> [outgroup_tip]")
}

tree_file  <- args[1]
binary_csv <- args[2]
multi_csv  <- args[3]
outgroup   <- if (length(args) >= 4) args[4] else "VBP21822"

tr_full <- read.tree(tree_file)
tr_full$tip.label <- gsub("_", " ", gsub("^'|'$", "", tr_full$tip.label))

if (outgroup %in% tr_full$tip.label) {
  tr_out <- tr_full
  tr_in  <- drop.tip(tr_full, outgroup)
} else {
  tr_in  <- tr_full
  og_tip <- structure(list(edge = matrix(c(2L, 1L), 1, 2), tip.label = outgroup, edge.length = 0, Nnode = 1L), class = "phylo")
  tr_out <- bind.tree(tr_in, og_tip, where = "root")
}

run_binary_fitch <- function(df, tree_in, tree_out, og_name) {
  tips <- tree_in$tip.label
  mat <- as.matrix(df[, tips, drop = FALSE])
  storage.mode(mat) <- "character"
  mat_og <- cbind(mat, setNames(data.frame(rep("0", nrow(mat)), stringsAsFactors = FALSE), og_name))
  mat_og <- as.matrix(mat_og[, tree_out$tip.label, drop = FALSE])

  pd <- phyDat(t(mat_og), type = "USER", levels = c("0", "1"))
  idx <- attr(pd, "index")
  s <- as.numeric(parsimony(tree_out, pd, method = "fitch", site = "site")[idx])
  ci <- as.numeric(CI(tree_out, pd, sitewise = TRUE)[idx])
  n_aff <- rowSums(mat == "1")

  cls <- ifelse(n_aff == 1 & s == 1, "singleton",
         ifelse(n_aff >= 2 & s == 1, "monophyletic", "homoplastic"))
  data.frame(locus_id = df$locus_id, category = df$category, n_affected = n_aff, s = s, CI = round(ci, 4), H = s - 1, class = cls, stringsAsFactors = FALSE)
}

bin_df <- read.csv(binary_csv, check.names = FALSE, stringsAsFactors = FALSE)
bin_res <- run_binary_fitch(bin_df, tr_in, tr_out, outgroup)
for (cat_name in unique(bin_res$category)) {
  sub <- bin_res[bin_res$category == cat_name, ]
  n_multi <- sum(sub$n_affected >= 2)
  n_mono  <- sum(sub$class == "monophyletic")
  cat(sprintf("%s\tn=%d\tsingleton=%d\tmonophyletic=%d/%d (%.1f%%)\thomoplastic=%d\n",
              cat_name, nrow(sub), sum(sub$class == "singleton"),
              n_mono, n_multi, 100 * n_mono / n_multi, sum(sub$class == "homoplastic")))
}

run_multistate_fitch <- function(df, tree_in) {
  tips <- tree_in$tip.label
  res <- lapply(seq_len(nrow(df)), function(i) {
    vals <- as.character(unlist(df[i, tips, drop = TRUE]))
    u <- unique(vals)
    k <- length(u)
    informative <- sum(table(vals) >= 2L) >= 2L
    pd <- phyDat(matrix(as.character(match(vals, u)), ncol = 1, dimnames = list(tips, df$locus_id[i])),
                 type = "USER", levels = as.character(seq_len(k)))
    s <- as.numeric(parsimony(tree_in, pd, method = "fitch"))
    data.frame(locus_id = df$locus_id[i], k = k, s = s, CI = round((k - 1) / s, 4),
               H = s - (k - 1), informative = informative, homoplasy_free = (s == k - 1), stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

ms_df <- read.csv(multi_csv, check.names = FALSE, stringsAsFactors = FALSE)
ms_res <- run_multistate_fitch(ms_df, tr_in)
inf <- ms_res[ms_res$informative, ]
cat(sprintf("multistate\tn=%d\tinformative=%d\thomoplasy_free=%d/%d (%.1f%%)\n",
            nrow(ms_res), nrow(inf), sum(inf$homoplasy_free), nrow(inf), 100 * mean(inf$homoplasy_free)))
