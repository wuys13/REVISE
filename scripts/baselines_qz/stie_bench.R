# Official STIE (zhushijia/STIE) deconvolution on one sST placement-bench case; called by stie_bench_sim.py.
# Usage: Rscript stie_bench.R <stie_src> <in_dir> <out_dir> <features comma-separated> [steps] [lambda]
# in_dir: ST_expr.csv (spot x gene counts), Signature.csv (gene x type), cells.csv (cell_id, spot ('' = gap), features)
# Writes PME_uni_cell.csv (in-spot cells), PM_all.csv (morphology model on every cell), mu.csv, sigma.csv.
args <- commandArgs(trailingOnly = TRUE)
stie_src <- args[1]; in_dir <- args[2]; out_dir <- args[3]
features <- strsplit(args[4], ",")[[1]]
steps <- if (length(args) >= 5) as.integer(args[5]) else 30L
lambda <- if (length(args) >= 6) as.numeric(args[6]) else 0
suppressMessages(library(quadprog))
for (f in list.files(file.path(stie_src, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ST_expr <- as.matrix(read.csv(file.path(in_dir, "ST_expr.csv"), row.names = 1, check.names = FALSE))
Signature <- as.matrix(read.csv(file.path(in_dir, "Signature.csv"), row.names = 1, check.names = FALSE))
cells <- read.csv(file.path(in_dir, "cells.csv"), check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c(cell_id = "character", spot = "character"))
cells$spot[is.na(cells$spot)] <- ""
cells_on_spot <- cells[cells$spot != "", ]
cat("spots", nrow(ST_expr), "genes", ncol(ST_expr), "types", ncol(Signature), "cells on spot", nrow(cells_on_spot),
    "all cells", nrow(cells), "features", paste(features, collapse = ","), "\n")

t0 <- Sys.time()
result <- STIE(ST_expr, Signature, cells_on_spot, features, lambda = lambda, steps = steps,
               known_signature = TRUE, known_cell_types = FALSE)
cat("STIE done in", format(Sys.time() - t0), "\n")
write.csv(result$PME_uni_cell, file.path(out_dir, "PME_uni_cell.csv"))
write.csv(result$mu, file.path(out_dir, "mu.csv"))
write.csv(result$sigma, file.path(out_dir, "sigma.csv"))
# STIE's morphology model (learned mu, sigma per type) applied to every nucleus, in-spot and gap
PM_all <- calculate_morphology_probability(cells, features, result$mu, result$sigma, scaled = TRUE)
rownames(PM_all) <- cells$cell_id
colnames(PM_all) <- rownames(result$mu)
write.csv(PM_all, file.path(out_dir, "PM_all.csv"))
cat("STIE-R-OK\n")
