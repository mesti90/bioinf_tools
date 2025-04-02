# Load required libraries
library(devtools)
library(treeio)
library(ggplot2)
library(ggtree)
library(dplyr)
library(tidyr)

# Load external scripts
script_dir <- dirname(normalizePath(
  sub("--file=", "", commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(), fixed = TRUE)])
))
source(file.path(script_dir, "RScripts", "custom_plot_tree_long.R"))
source(file.path(script_dir, "RScripts", "get_colors.R"))
source(file.path(script_dir, "RScripts", "read_df.R"))

#' Parse collection_date column into full Date objects
#'
#' Adds a new column `collection_day` to `tree_tbl` with proper Date class entries.
#' Handles three formats: yyyy-mm-dd, yyyy-mm, and yyyy.
#'
#' @param tree_tbl A tibble with a character column `collection_date`.
#' @param seed Integer; optional random seed for reproducibility.
#' @return The same tibble, with a new column `collection_day` of class Date.
parse_collection_dates <- function(tree_tbl, seed = 598234) {
  set.seed(seed)

  tree_tbl$collection_day <- sapply(tree_tbl$collection_date, function(date_str) {
    if (is.na(date_str)) return(NA)

    if (grepl("^\\d{4}-\\d{2}-\\d{2}$", date_str)) {
      return(as.Date(date_str))
    }

    if (grepl("^\\d{4}-\\d{2}$", date_str)) {
      first_day <- as.Date(paste0(date_str, "-01"))
      last_day <- seq(first_day, length = 2, by = "1 month")[2] - 1
      return(sample(seq(first_day, last_day, by = "day"), 1))
    }

    if (grepl("^\\d{4}$", date_str)) {
      year <- as.numeric(date_str)
      first_day <- as.Date(paste0(year, "-01-01"))
      last_day <- as.Date(paste0(year, "-12-31"))
      return(sample(seq(first_day, last_day, by = "day"), 1))
    }

    return(NA)
  })

  tree_tbl$collection_day <- as.Date(tree_tbl$collection_day, origin = "1970-01-01")
  return(tree_tbl)
}

#' Generate the heatmap plot for a phylogenetic tree
#'
#' Reads a tree and metadata, processes inputs, and saves a PDF plot.
#' @param tree_file Path to the Newick tree file.
#' @param heatmap_file Path to the metadata TSV file.
#' @param output_file Path where the PDF output will be saved.
#' @return NULL (plot is saved to file)
generate_tree_plot <- function(tree_file, heatmap_file, output_file) {
  # Read tree and convert to tibble
  tree <- read.tree(tree_file)
  tree_tbl <- as_tibble(tree)


  # Read metadata and join
  gentypes <- read.delim(heatmap_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  gentypes$highlight <- FALSE
  tree_tbl <- left_join(tree_tbl, gentypes, by = c("label" = "assembly"))

  # Replace NA values in heatmap vars
  heatmap_vars <- c("H.type", "O.type", "UNRegion", "country")
  for (col in heatmap_vars) {
    tree_tbl[[col]][is.na(tree_tbl[[col]])] <- "NA"
  }

  # Prepare country color map
  country_colors <- data.frame(country = sort(unique(tree_tbl$country)))
  country_colors <- get_colors(country_colors, var = "country")
  if ("Hungary" %in% country_colors$country) {
    country_colors$color[which(country_colors$country == "Hungary")] <- "red"
  }

  # Extract and clean collection dates
  tree_tbl <- parse_collection_dates(tree_tbl)
  dates <- as.Date(tree_tbl$collection_day)

  # Generate tree plot
  g <- custom_plot_tree_long(
    tree_tbl,
    heatmap_opts = list(
      var = heatmap_vars,
      colors = list(country = country_colors),
      offset = 15
    ),
    mrsd = max(dates, na.rm = TRUE),
    linewidth = 0.1,
    verbose = TRUE
  )

  # Adjust legend appearance
  g <- g & theme(
    legend.title = element_text(size = 5),
    legend.text = element_text(size = 5),
    legend.key.size = unit(5, "points")
  )

  # Save to file
  ggsave(
    filename = output_file,
    plot = g,
    height = 0.05 * nrow(tree_tbl),
    width = 15,
    limitsize = FALSE
  )

  message(paste0("Ready with ", output_file))
}


if (interactive() || (!interactive() && !is.null(commandArgs(trailingOnly = TRUE)))) {
  suppressPackageStartupMessages(library(optparse))

  option_list <- list(
    make_option(c("-t", "--tree"), type = "character", help = "Path to Newick tree file", metavar = "FILE"),
    make_option(c("-m", "--meta"), type = "character", help = "Path to metadata TSV file", metavar = "FILE"),
    make_option(c("-o", "--out"), type = "character", default = "tree_with_heatmap.pdf", help = "Output PDF file [default: %default]", metavar = "FILE")
  )

  parser <- OptionParser(option_list = option_list)
  args <- parse_args(parser)

  generate_tree_plot(
    tree_file = args$tree,
    heatmap_file = args$meta,
    output_file = args$out
  )
}
