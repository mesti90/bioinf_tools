#!/usr/bin/env Rscript

# Load required packages
suppressMessages(library(ape))
suppressMessages(library(optparse))

# Define command-line options
option_list <- list(
  make_option(c("-t", "--tree"), type = "character", help = "Input .rds tree file", metavar = "FILE"),
  make_option(c("-o", "--output"), type = "character", default = NULL, help = "Output PDF file (optional)", metavar = "PDF")
)

# Parse options
opt <- parse_args(OptionParser(option_list = option_list))

# Check if input is provided
if (is.null(opt$tree)) {
  stop("Error: Tree file must be provided with -t or --tree")
}

# Auto-generate output file name if not provided
if (is.null(opt$output)) {
  base <- tools::file_path_sans_ext(basename(opt$tree))
  opt$output <- paste0(base, ".pdf")
}

# Load tree
tree <- readRDS(opt$tree)

# Plot to PDF
pdf(opt$output, width = 8, height = 10)
plot(tree, cex = 0.6)
tiplabels(tree$tip.label, adj = -0.1, cex = 0.5, frame = "none")
dev.off()

cat("Tree plot saved to", opt$output, "\n")
