#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
usage <- function(message = NULL, status = 1) {
  if (!is.null(message)) cat(message, "\n")
  cat("Usage: VisualizeTree.R <treefile> <output_name>\n")
  quit(save = "no", status = status)
}

if (length(args) == 0) {
  cat("Read a Newick tree, root it using tips named 'outgroup|...', and save a PDF.\n")
  usage(status = 0)
}
if (length(args) != 2) usage("Supply exactly two arguments.")

tree_file <- args[1]
output_pdf <- paste0(args[2], ".pdf")

if (!file.exists(tree_file) || dir.exists(tree_file) || file.access(tree_file, 4) != 0)
  usage("The first argument must be a readable tree file.")
if (!nzchar(args[2]) || !dir.exists(dirname(output_pdf)) || dir.exists(output_pdf) ||
    file.access(dirname(output_pdf), 2) != 0 ||
    (file.exists(output_pdf) && file.access(output_pdf, 2) != 0))
  usage("The second argument must be an output name without .pdf, in a writable directory.")

library(ggplot2)
library(ggtree)
library(ape)

# Read and root the tree using tips labeled "outgroup|...".
tree <- tryCatch(
  read.tree(file = tree_file),
  error = function(e) usage("The first argument could not be read as a Newick tree.")
)
if (!inherits(tree, "phylo"))
  usage("The first argument must contain a single Newick tree.")
outgroup <- grep("^outgroup\\|", tree$tip.label, value = TRUE)
rooted_tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)

# Plot branch lengths, tip names, and internal support labels.
plot <- ggtree(rooted_tree) +
  geom_tiplab(size = 2) +
  geom_text2(
    aes(subset = !isTip, label = label),
    size = 1.7,
    hjust = -0.2
  ) +
  geom_treescale(y = 0, fontsize = 2) +
  scale_x_continuous(
    expand = expansion(mult = c(0.02, 0.7))
  )

# Save the PDF using the output name supplied as the second argument.
ggsave(
  filename = output_pdf,
  plot = plot,
  width = 12,
  height = 30,
  units = "in"
)
