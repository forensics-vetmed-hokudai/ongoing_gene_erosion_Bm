#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript terminal_branch_correlation.R <rooted_tree.nwk> <strain_singletons.csv> [out_jpg] [outgroup_tip]")
}

tree_file <- args[1]
data_csv  <- args[2]
out_jpg   <- if (length(args) >= 3) args[3] else ""
outgroup  <- if (length(args) >= 4) args[4] else "VBP21822"

tr <- read.tree(tree_file)
tr$tip.label <- gsub("_", " ", gsub("^'|'$", "", tr$tip.label))
if (outgroup %in% tr$tip.label) {
  tr <- drop.tip(tr, outgroup)
}

tip_edge <- match(seq_len(Ntip(tr)), tr$edge[, 2])
term_bl  <- setNames(tr$edge.length[tip_edge], tr$tip.label)

df <- read.csv(data_csv, check.names = FALSE, stringsAsFactors = FALSE)
df$terminal_bl <- unname(term_bl[df$strain])
df$bl_1e5      <- df$terminal_bl * 1e5
stopifnot(!any(is.na(df$terminal_bl)))

orf_col  <- "singleton_orf_modification_570"
loss_col <- "singleton_regional_sequence_loss_830"

report_spearman <- function(x, y, label) {
  sp <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  cat(sprintf("%s\tn=%d\tnonzero=%d\ttotal=%d\trho=%.3f\tP=%.3e\n",
              label, length(y), sum(y > 0), sum(y), unname(sp$estimate), sp$p.value))
}

report_spearman(df$terminal_bl, df[[orf_col]],  "orf_modification")
report_spearman(df$terminal_bl, df[[loss_col]], "regional_sequence_loss")

if (nzchar(out_jpg)) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
  sub_cols <- c(
    "L1"      = "#2B9E77",
    "L2B1"    = "#C94A3D",
    "L2B2sB1" = "#E07A2B",
    "L2B2sB2" = "#E8AD38",
    "L3B1"    = "#3168A2",
    "L3B2-3"  = "#6BA3D6"
  )
  df$subcluster <- factor(df$subcluster, levels = names(sub_cols))

  make_panel <- function(y_col, y_lab, y_max, y_by) {
    ggplot(df, aes(x = bl_1e5, y = .data[[y_col]])) +
      geom_smooth(method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
                  colour = "black", fill = "grey65", alpha = 0.25,
                  linewidth = 0.85, linetype = "dashed") +
      geom_point(aes(fill = subcluster, colour = subcluster),
                 shape = 21, size = 3.4, stroke = 0.7, alpha = 0.92) +
      scale_fill_manual(values = sub_cols, name = "Lineage") +
      scale_colour_manual(values = sub_cols, name = "Lineage") +
      scale_x_continuous(breaks = seq(0, 10, 2), expand = expansion(mult = c(0.01, 0.04))) +
      scale_y_continuous(breaks = seq(0, y_max, y_by), expand = expansion(mult = c(0.01, 0.04))) +
      coord_cartesian(xlim = c(-0.35, 10.8), ylim = c(-y_max * 0.025, y_max)) +
      labs(x = expression("Terminal branch length (" * 10^-5 * " substitutions/site)"), y = y_lab) +
      theme_classic(base_size = 12, base_family = "sans") +
      theme(
        axis.title = element_text(face = "bold", size = 12),
        axis.text  = element_text(colour = "black", size = 10.5),
        legend.title = element_text(face = "bold", size = 11),
        legend.text  = element_text(size = 10)
      )
  }

  p1 <- make_panel(orf_col,  "Number of strain-specific ORF modification loci", 58, 10)
  p2 <- make_panel(loss_col, "Number of strain-specific sequence loss loci",   100, 20)
  comb <- (p1 + p2) +
    plot_layout(ncol = 2, guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(plot.tag = element_text(face = "bold", size = 16, family = "sans"))

  ggsave(out_jpg, comb, width = 13.0, height = 5.4, dpi = 300, bg = "white", device = "jpeg", quality = 98)
}
