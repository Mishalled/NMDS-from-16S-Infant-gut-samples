# =============================================================================
# Focused NMDS (Bray-Curtis) driver — REAL DATA from the 16S feature table
# DIABIMMUNE 16S amplicon (PRJNA497734) | THRIVE / Hall Lab style
# =============================================================================
# Why this script (vs analysis.R): analysis.R runs in DEMO MODE on simulated
# data and its alpha/taxonomy/ALDEx2 sections crash on a small taxonomy-free
# test set before any output is saved. The project objective is the NMDS plot
# ONLY, fed by the exported feature table. This script does exactly that and
# writes the three declared outputs, reusing analysis.R's run_nmds /
# run_permanova logic and its nmds_scores.csv column layout.
# =============================================================================

# ── Fast binary package install (Posit PM linux/jammy) ───────────────────────
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"))
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan")
library(vegan)

RESULTS_DIR <- "/home/rstudio/results"
EXPORT_DIR  <- file.path(RESULTS_DIR, "exported")
OUT_DIR     <- file.path(RESULTS_DIR, "r_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── 1. Import exported QIIME2 feature table (biom -> tsv) ─────────────────────
# biom convert format: line1 "# Constructed from biom file", line2 header
# "#OTU ID\t<sample1>\t<sample2>..." then ASV rows.
ft_path <- file.path(EXPORT_DIR, "feature-table.tsv")
otu <- read.delim(ft_path, skip = 1, header = TRUE, check.names = FALSE,
                  comment.char = "", row.names = 1)
otu <- as.matrix(otu)                       # taxa (rows) x samples (cols)
mode(otu) <- "numeric"
cat("Feature table:", nrow(otu), "ASVs x", ncol(otu), "samples\n")

# ── 2. Metadata with grouping column ─────────────────────────────────────────
meta <- read.delim(file.path(RESULTS_DIR, "metadata.tsv"), header = TRUE,
                   check.names = FALSE)
rownames(meta) <- meta[["sample-id"]]
meta[["sample-id"]] <- NULL                    # held in rownames; avoid dup column
meta <- meta[colnames(otu), , drop = FALSE]   # align to feature-table order
stopifnot(all(rownames(meta) == colnames(otu)))
cat("Metadata sample IDs match feature table:", all(rownames(meta) == colnames(otu)), "\n")

# samples x taxa for vegan; drop all-zero taxa
comm <- t(otu)
comm <- comm[, colSums(comm) > 0, drop = FALSE]
cat("Per-sample read sums (merged ASV counts):\n"); print(rowSums(comm))

# ── 3. Rarefy to even depth (mirrors analysis.R ps_rare) ─────────────────────
min_depth <- min(rowSums(comm))
cat("Rarefying to even depth:", min_depth, "reads\n")
set.seed(42)
comm_rare <- if (min_depth > 0) rrarefy(comm, sample = min_depth) else comm

# ── 4. Bray-Curtis NMDS (run_nmds logic) ─────────────────────────────────────
set.seed(42)
dist_bray <- vegdist(comm_rare, method = "bray")
cat("\nBray-Curtis distances:\n"); print(round(as.matrix(dist_bray), 4))

set.seed(42)
nmds <- metaMDS(dist_bray, k = 2, trymax = 200, autotransform = FALSE,
                trace = TRUE)
cat("\nNMDS stress:", nmds$stress, "\n")
if (nmds$stress > 0.2) warning("NMDS stress > 0.2 - interpret with caution")
if (nmds$stress > 0.3) warning("NMDS stress > 0.3 - poor fit, consider PCoA")

# ── 5. NMDS scores (scores_df layout: sample_id, MDS1, MDS2, metadata...) ─────
pts <- scores(nmds, display = "sites")
nmds_df <- data.frame(sample_id = rownames(pts),
                      MDS1 = pts[, 1], MDS2 = pts[, 2],
                      row.names = NULL, check.names = FALSE)
nmds_df <- merge(nmds_df, cbind(`sample_id` = rownames(meta), meta),
                 by = "sample_id", all.x = TRUE, sort = FALSE)
write.csv(nmds_df, file.path(OUT_DIR, "nmds_scores.csv"), row.names = FALSE)
cat("\nnmds_scores.csv columns:", paste(colnames(nmds_df), collapse = ", "), "\n")

# ── 6. NMDS plot -> figures.pdf ──────────────────────────────────────────────
palette_country <- c(FIN = "#2196F3", RUS = "#F44336", EST = "#4CAF50")
grp <- as.character(nmds_df$country)
cols <- palette_country[grp]; cols[is.na(cols)] <- "#777777"

pdf(file.path(OUT_DIR, "figures.pdf"), width = 10, height = 8)
plot(nmds_df$MDS1, nmds_df$MDS2, type = "n",
     xlab = "NMDS1", ylab = "NMDS2",
     main = sprintf("NMDS - Bray-Curtis dissimilarity (stress = %.3f)", nmds$stress))
mtext("DIABIMMUNE 16S (PRJNA497734) | coloured by country", side = 3, line = 0.2, cex = 0.9)
points(nmds_df$MDS1, nmds_df$MDS2, pch = 19, cex = 2.4, col = cols)
text(nmds_df$MDS1, nmds_df$MDS2, labels = nmds_df$sample_id, pos = 3, cex = 0.8)
legend("topright", legend = names(palette_country), col = palette_country,
       pch = 19, pt.cex = 1.6, title = "country", bty = "n")
dev.off()

# ── 7. PermANOVA (run_permanova logic, adonis2 ~ country) ────────────────────
sink(file.path(OUT_DIR, "permanova_results.txt"))
cat("=== PermANOVA: Bray-Curtis ~ country (adonis2) ===\n")
cat("Samples:", nrow(comm_rare), "| groups:", length(unique(grp)),
    "(", paste(table(grp), collapse = "/"), "per group )\n")
cat("NOTE: this is an n=3 test run (1 sample/country). With no within-group\n")
cat("replication, PermANOVA has 0 residual df and the p-value is not\n")
cat("meaningful - reported for pipeline-completeness only.\n\n")
res <- tryCatch({
  set.seed(42)
  adonis2(dist_bray ~ country, data = meta, permutations = 999)
}, error = function(e) e)
print(res)
sink()

cat("\n=== NMDS analysis complete ===\n")
cat("figures.pdf           ->", file.path(OUT_DIR, "figures.pdf"), "\n")
cat("nmds_scores.csv       ->", file.path(OUT_DIR, "nmds_scores.csv"), "\n")
cat("permanova_results.txt ->", file.path(OUT_DIR, "permanova_results.txt"), "\n")
