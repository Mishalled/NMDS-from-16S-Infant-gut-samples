# =============================================================================
# Infant Gut Microbiome – Statistical Analysis & Visualization
# DIABIMMUNE Cohort (PRJNA290729) | Hall Lab / THRIVE Style
# =============================================================================
# Author: Mishal Shaheen | University of Manitoba – THRIVE Discovery Lab
# Tools: vegan, phyloseq, ggplot2, ALDEx2, ANCOM-BC2, microbiome
# Dataset: 16S rRNA V4 | Groups: Finland (FIN), Russia (RUS), Estonia (EST)
# Includes: NMDS, PermANOVA, Spearman correlations, differential abundance
# =============================================================================

# ─── PACKAGES ─────────────────────────────────────────────────────────────────
# Use Posit Package Manager binaries on Linux containers (fast, no compiling).
if (.Platform$OS.type == "unix" && grepl("linux", R.version$os))
  options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# Core packages: required for the NMDS + PermANOVA path (always installed).
core_pkgs <- c("vegan", "phyloseq", "ggplot2", "dplyr", "tidyr", "readr", "tibble")
.need <- setdiff(core_pkgs, rownames(installed.packages()))
if (length(.need)) BiocManager::install(.need, update = FALSE, ask = FALSE)

# Optional packages: only used by the full clinical/taxonomic analysis. Install
# on demand (INSTALL_OPTIONAL=1) so a minimal NMDS run is not blocked by them.
opt_pkgs <- c("RColorBrewer", "viridis", "patchwork", "ggpubr", "corrplot",
              "Hmisc", "reshape2", "pheatmap", "FSA", "ALDEx2", "ANCOMBC",
              "microbiome", "DESeq2", "SummarizedExperiment")
if (Sys.getenv("INSTALL_OPTIONAL") == "1") {
  .miss <- setdiff(opt_pkgs, rownames(installed.packages()))
  if (length(.miss)) try(BiocManager::install(.miss, update = FALSE, ask = FALSE))
}

# ─── LOAD LIBRARIES ──────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(vegan); library(phyloseq); library(ggplot2)
  library(dplyr); library(tidyr); library(readr); library(tibble)
})
# Load optional libs only if installed; their use is gated by FULL_ANALYSIS.
for (.p in opt_pkgs)
  if (requireNamespace(.p, quietly = TRUE))
    suppressPackageStartupMessages(library(.p, character.only = TRUE))

# ─── COLOUR PALETTE (Hall Lab / publication style) ────────────────────────────
palette_country <- c("FIN" = "#2196F3", "RUS" = "#F44336", "EST" = "#4CAF50")
palette_t1d     <- c("Yes" = "#E91E63", "No"  = "#607D8B")
theme_mb <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        plot.title       = element_text(face = "bold", size = 13))

# =============================================================================
# SECTION 1: DATA IMPORT
# =============================================================================

# ── 1a. Import from QIIME2 exports ──────────────────────────────────────────
# docker-compose mounts ../results -> /home/rstudio/results. Use ABSOLUTE paths:
# the container runs as root, so "~" expands to /root and would MISS the mount
# (this is the classic ~/results vs results/ mismatch). Override via RESULTS_DIR.
RESULTS_BASE <- Sys.getenv("RESULTS_DIR", "/home/rstudio/results")
DATA_DIR <- file.path(RESULTS_BASE, "exported")
META_DIR <- RESULTS_BASE
OUT_DIR  <- file.path(RESULTS_BASE, "r_outputs")

import_qiime2_to_phyloseq <- function(data_dir, meta_dir) {
  # Feature (OTU/ASV) table — biom-convert tsv has a comment line 1 and a
  # "#OTU ID\t<samples>" header on line 2. read.delim is robust to the '#'.
  otu_tab <- read.delim(file.path(data_dir, "feature-table.tsv"),
                        skip = 1, header = TRUE, check.names = FALSE,
                        comment.char = "", row.names = 1) |>
    as.matrix()

  # Sample metadata (must carry a grouping column, e.g. country)
  meta <- read_tsv(file.path(meta_dir, "metadata.tsv")) |>
    tibble::column_to_rownames("sample-id")
  meta <- meta[colnames(otu_tab), , drop = FALSE]   # align to feature table

  comps <- list(otu_table(otu_tab, taxa_are_rows = TRUE),
                sample_data(meta))

  # Taxonomy is OPTIONAL — present only if the SILVA step ran. Bray-Curtis NMDS
  # does not need it; include it when available so taxon-level plots can run.
  tax_path <- file.path(data_dir, "taxonomy", "taxonomy.tsv")
  if (file.exists(tax_path)) {
    tax_tab <- read_tsv(tax_path) |>
      tibble::column_to_rownames("Feature ID") |>
      dplyr::select(Taxon) |>
      tidyr::separate(Taxon,
        into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
        sep = ";\\s*", fill = "right") |>
      as.matrix()
    comps[[length(comps) + 1]] <- tax_table(tax_tab)
  }

  do.call(phyloseq, comps)
}

# ── 1b. Import from MetaPhlAn4 merged table (shotgun) ─────────────────────
import_metaphlan_to_phyloseq <- function(file_path, meta_path) {
  mpa <- read_tsv(file_path, comment = "#") |>
    dplyr::filter(grepl("\\|s__", `#clade_name`)) |>    # species level only
    tidyr::separate(`#clade_name`,
      into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
      sep = "\\|", fill = "right")

  otu <- mpa |> dplyr::select(-c(Kingdom:Species)) |>
    tibble::column_to_rownames("Species") |>
    as.matrix()
  tax <- mpa |> dplyr::select(Kingdom:Species) |>
    as.matrix()
  rownames(tax) <- rownames(otu)

  meta <- read_tsv(meta_path) |>
    tibble::column_to_rownames("sample-id")

  ps <- phyloseq(
    otu_table(otu, taxa_are_rows = TRUE),
    tax_table(tax),
    sample_data(meta)
  )
  return(ps)
}

# DEMO MODE: Simulate DIABIMMUNE-like data if files not yet available
# Replace with real import calls above once pipeline outputs are ready
generate_demo_data <- function(n_samples = 60, n_taxa = 150, seed = 42) {
  set.seed(seed)
  groups   <- rep(c("FIN","RUS","EST"), each = n_samples/3)
  t1d      <- sample(c("Yes","No"), n_samples, replace = TRUE, prob = c(0.3, 0.7))
  age_mo   <- round(runif(n_samples, 3, 24), 1)
  antibiox <- sample(c("Yes","No"), n_samples, replace = TRUE, prob = c(0.4, 0.6))
  delivery <- sample(c("Vaginal","Cesarean"), n_samples, replace = TRUE)
  brstfd   <- round(runif(n_samples, 0, 12), 1)
  shannon  <- rnorm(n_samples,
    mean = ifelse(groups == "RUS", 2.8, ifelse(groups == "FIN", 2.2, 2.5)),
    sd = 0.5)

  meta <- data.frame(
    sample_id = paste0("S", sprintf("%03d", 1:n_samples)),
    country   = groups,
    t1d       = t1d,
    age_months = age_mo,
    antibiotics = antibiox,
    delivery_mode = delivery,
    breastfeeding_months = brstfd,
    shannon_alpha = shannon,
    row.names = paste0("S", sprintf("%03d", 1:n_samples))
  )

  # Simulate OTU table with group-specific community structure
  otu_mat <- matrix(0, nrow = n_taxa, ncol = n_samples)
  for (i in 1:n_samples) {
    base <- abs(rnorm(n_taxa, 0, 1))
    if (groups[i] == "RUS") base[1:30]  <- base[1:30]  * 3  # higher Prevotella
    if (groups[i] == "FIN") base[31:60] <- base[31:60] * 3  # higher Bacteroides
    if (groups[i] == "EST") base[61:90] <- base[61:90] * 2  # intermediate
    otu_mat[, i] <- round(base * 500 + 10)
  }
  colnames(otu_mat) <- rownames(meta)
  rownames(otu_mat) <- paste0("ASV", sprintf("%04d", 1:n_taxa))

  # Simulate taxonomy
  phyla <- c("Firmicutes","Bacteroidota","Proteobacteria","Actinobacteriota","Verrucomicrobiota")
  genera <- c("Bacteroides","Prevotella","Faecalibacterium","Bifidobacterium","Akkermansia",
              "Ruminococcus","Clostridium","Lachnospiraceae","Blautia","Streptococcus")
  tax_mat <- data.frame(
    Kingdom = "Bacteria",
    Phylum  = sample(phyla, n_taxa, replace = TRUE),
    Class   = paste0("c__", sample(letters, n_taxa, replace = TRUE)),
    Order   = paste0("o__", sample(letters, n_taxa, replace = TRUE)),
    Family  = paste0("f__", sample(letters, n_taxa, replace = TRUE)),
    Genus   = sample(genera, n_taxa, replace = TRUE),
    Species = paste0(sample(genera, n_taxa, replace = TRUE), "_sp"),
    row.names = rownames(otu_mat)
  ) |> as.matrix()

  ps <- phyloseq(
    otu_table(otu_mat, taxa_are_rows = TRUE),
    tax_table(tax_mat),
    sample_data(meta)
  )
  return(ps)
}

# Load data: use the REAL QIIME2 export when present, else fall back to demo.
ft_file <- file.path(DATA_DIR, "feature-table.tsv")
if (file.exists(ft_file)) {
  message("Importing REAL feature table from: ", DATA_DIR)
  ps_raw <- import_qiime2_to_phyloseq(DATA_DIR, META_DIR)
} else {
  message("No exported feature table found - using simulated DEMO data.")
  ps_raw <- generate_demo_data()
}
cat("Phyloseq object created:\n"); print(ps_raw)

# How much of the downstream analysis can run? The clinical sections and
# taxon-level plots need rich metadata + a taxonomy table + >1 sample/group.
# On a minimal NMDS test set we run only NMDS + PermANOVA(country).
.meta_cols <- colnames(sample_data(ps_raw))
.has_clinical <- all(c("t1d","age_months","antibiotics","delivery_mode",
                       "breastfeeding_months") %in% .meta_cols)
.has_tax <- !is.null(phyloseq::tax_table(ps_raw, errorIfNULL = FALSE))
.min_group_n <- if ("country" %in% .meta_cols)
  min(table(as.character(sample_data(ps_raw)$country))) else 0L
FULL_ANALYSIS <- .has_clinical && .has_tax && .min_group_n >= 2
cat(sprintf("FULL_ANALYSIS = %s (clinical=%s, taxonomy=%s, min/group=%s)\n",
            FULL_ANALYSIS, .has_clinical, .has_tax, .min_group_n))

# =============================================================================
# SECTION 2: PREPROCESSING & QUALITY CHECKS
# =============================================================================

# ── 2a. Filter low-abundance taxa and low-read samples ─────────────────────
# NOTE: native pipe |> does not support the magrittr "." placeholder — use
# explicit calls (the original |>+"." form raised "unused argument (.)").
ps_filtered <- prune_taxa(taxa_sums(ps_raw) > 10, ps_raw)        # drop rare taxa
ps_filtered <- prune_samples(sample_sums(ps_filtered) > 1000, ps_filtered)  # min reads

# ── 2b. Rarefaction (equal depth) for diversity metrics ────────────────────
min_depth <- min(sample_sums(ps_filtered))
cat("Rarefying to:", min_depth, "reads\n")
ps_rare <- rarefy_even_depth(ps_filtered, sample.size = min_depth,
                              rngseed = 42, replace = FALSE)

# ── 2c. Relative abundance transformation ──────────────────────────────────
ps_relabund <- transform_sample_counts(ps_filtered, function(x) x / sum(x))

# ── 2d. Phylum-level agglomeration (needs taxonomy) ────────────────────────
ps_phylum <- if (.has_tax) tax_glom(ps_relabund, taxrank = "Phylum") else NULL

# =============================================================================
# SECTION 3: ALPHA DIVERSITY
# =============================================================================

alpha_diversity <- function(ps_rarefied) {
  alpha_df <- estimate_richness(ps_rarefied,
    measures = c("Observed","Shannon","Simpson","Chao1","ACE")) |>
    tibble::rownames_to_column("sample_id") |>
    left_join(data.frame(sample_data(ps_rarefied)) |>
                tibble::rownames_to_column("sample_id"), by = "sample_id")

  # Box plot: Shannon diversity by country
  p_shannon <- ggplot(alpha_df, aes(x = country, y = Shannon,
                                     fill = country, colour = country)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
    scale_fill_manual(values = palette_country) +
    scale_colour_manual(values = palette_country) +
    stat_compare_means(comparisons = list(c("FIN","RUS"), c("FIN","EST"), c("RUS","EST")),
                       method = "wilcox.test", label = "p.signif") +
    labs(title = "Alpha diversity by country",
         x = "Country", y = "Shannon diversity index") +
    theme_mb + theme(legend.position = "none")

  # Shannon over time (age in months)
  p_time <- ggplot(alpha_df, aes(x = age_months, y = Shannon, colour = country)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.15) +
    scale_colour_manual(values = palette_country) +
    labs(title = "Shannon diversity over time",
         x = "Age (months)", y = "Shannon index") +
    theme_mb

  # Chao1 (richness) by T1D status
  p_t1d <- ggplot(alpha_df, aes(x = t1d, y = Chao1, fill = t1d)) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.5) +
    scale_fill_manual(values = palette_t1d) +
    stat_compare_means(method = "wilcox.test", label.y = max(alpha_df$Chao1) * 1.05) +
    labs(title = "Species richness by T1D autoimmunity",
         x = "T1D autoimmunity", y = "Chao1 richness") +
    theme_mb + theme(legend.position = "none")

  return(list(data = alpha_df,
              plot_shannon = p_shannon,
              plot_time    = p_time,
              plot_t1d     = p_t1d))
}

alpha_results <- NULL
if (FULL_ANALYSIS) {
  alpha_results <- alpha_diversity(ps_rare)
  print(alpha_results$plot_shannon / alpha_results$plot_t1d)

  # ─── Kruskal-Wallis + post-hoc (Dunn test) ───────────────────────────────
  alpha_df <- alpha_results$data
  kw_result <- kruskal.test(Shannon ~ country, data = alpha_df)
  cat("\nKruskal-Wallis test (Shannon ~ country):\n"); print(kw_result)

  if (kw_result$p.value < 0.05 && requireNamespace("FSA", quietly = TRUE)) {
    dunn_result <- FSA::dunnTest(Shannon ~ as.factor(country),
                                 data = alpha_df, method = "BH")
    cat("\nDunn post-hoc test (Bonferroni-Holm adjusted):\n")
    print(dunn_result$res)
  }
} else {
  message("Skipping alpha-diversity/clinical section (needs rich metadata + replication).")
}

# =============================================================================
# SECTION 4: BETA DIVERSITY & NMDS
# The core of the pipeline as emphasised in Hall Lab training
# =============================================================================

run_nmds <- function(ps_rare, distance_metric = "bray", metadata_var = "country") {
  # ── Calculate distance matrix ─────────────────────────────────────────────
  dist_mat <- phyloseq::distance(ps_rare, method = distance_metric)

  # ── NMDS ordination ───────────────────────────────────────────────────────
  set.seed(42)
  nmds_ord <- ordinate(ps_rare, method = "NMDS", distance = dist_mat)
  cat("\nNMDS stress:", nmds_ord$stress, "\n")
  if (nmds_ord$stress > 0.2) warning("NMDS stress > 0.2 – interpret with caution")
  if (nmds_ord$stress > 0.3) warning("NMDS stress > 0.3 – poor fit, consider PCoA instead")

  # ── Extract NMDS scores ───────────────────────────────────────────────────
  nmds_df <- data.frame(nmds_ord$points) |>
    tibble::rownames_to_column("sample_id") |>
    left_join(data.frame(sample_data(ps_rare)) |>
                tibble::rownames_to_column("sample_id"), by = "sample_id")

  # ── Calculate group centroids and standard error ellipses ────────────────
  centroids <- nmds_df |>
    group_by(.data[[metadata_var]]) |>
    summarise(MDS1_mean = mean(MDS1), MDS2_mean = mean(MDS2), .groups = "drop")

  # ── NMDS plot ─────────────────────────────────────────────────────────────
  p_nmds <- ggplot(nmds_df, aes(x = MDS1, y = MDS2,
                                  colour = .data[[metadata_var]],
                                  shape  = .data[[metadata_var]])) +
    stat_ellipse(aes(fill = .data[[metadata_var]]),
                 type = "t", level = 0.95, geom = "polygon",
                 alpha = 0.08, colour = NA) +
    geom_point(size = 3, alpha = 0.8) +
    geom_point(data = centroids, aes(x = MDS1_mean, y = MDS2_mean),
               size = 5, shape = 18, show.legend = FALSE) +
    scale_colour_manual(values = palette_country) +
    scale_fill_manual(values = palette_country) +
    labs(
      title = paste0("NMDS – Bray-Curtis dissimilarity (stress = ",
                     round(nmds_ord$stress, 3), ")"),
      subtitle = paste0("Coloured by: ", metadata_var),
      x = "NMDS1", y = "NMDS2",
      colour = metadata_var, fill = metadata_var, shape = metadata_var
    ) +
    theme_mb

  return(list(ordination = nmds_ord,
              distances  = dist_mat,
              scores_df  = nmds_df,
              plot       = p_nmds))
}

# Run NMDS with Bray-Curtis (abundance-weighted, standard for 16S) — core output
nmds_bray  <- run_nmds(ps_rare, distance_metric = "bray",   metadata_var = "country")
# Run with UniFrac (phylogeny-aware – requires phylogenetic tree)
# nmds_uw  <- run_nmds(ps_rare, distance_metric = "unifrac", metadata_var = "country")

print(nmds_bray$plot)

# Colour NMDS by antibiotics exposure (only if that column is present)
p_nmds_abx <- NULL
if ("antibiotics" %in% .meta_cols) {
  p_nmds_abx <- nmds_bray$scores_df |>
    ggplot(aes(x = MDS1, y = MDS2, colour = antibiotics, shape = country)) +
    geom_point(size = 3, alpha = 0.8) +
    scale_colour_manual(values = palette_t1d) +
    labs(title = "NMDS coloured by antibiotic exposure") +
    theme_mb
  print(p_nmds_abx)
}

# =============================================================================
# SECTION 5: PERMANOVA – Testing Group Differences
# Key test for significance of clustering seen in NMDS
# =============================================================================

run_permanova <- function(dist_mat, sample_data_df, formula_str,
                           permutations = 9999, strata_var = NULL) {
  set.seed(42)
  formula_full <- as.formula(paste("dist_mat ~", formula_str))

  # PermANOVA with vegan::adonis2
  if (!is.null(strata_var)) {
    strata <- sample_data_df[[strata_var]]
    perm_result <- adonis2(formula_full,
                           data = sample_data_df,
                           permutations = permutations,
                           method = "bray",
                           strata = strata)
  } else {
    perm_result <- adonis2(formula_full,
                           data = sample_data_df,
                           permutations = permutations,
                           method = "bray")
  }

  # Homogeneity of dispersions (check PermANOVA assumption)
  main_var <- strsplit(formula_str, " ")[[1]][1]
  betadisp <- betadisper(dist_mat, sample_data_df[[main_var]])
  disp_test <- permutest(betadisp, permutations = permutations)

  cat("\n=== PermANOVA Results ===\n")
  print(perm_result)
  cat("\n=== Betadispersion Test (homogeneity assumption) ===\n")
  print(disp_test)
  cat("Note: If betadispersion p < 0.05, group differences may reflect\n")
  cat("      dispersion rather than location. Interpret PermANOVA cautiously.\n")

  return(list(permanova   = perm_result,
              betadisper  = betadisp,
              disp_test   = disp_test))
}

sample_df <- data.frame(sample_data(ps_rare))

# Main PermANOVA: country effect (core). With 1 sample/group there is no
# residual df and the p-value is undefined; guard so it cannot abort the saves.
perm_country <- tryCatch(
  run_permanova(nmds_bray$distances, sample_df, "country"),
  error = function(e) { message("PermANOVA(country) note: ", conditionMessage(e)); NULL })

# Multi-factor model: only when the extra covariates are present.
perm_multi <- NULL
if (FULL_ANALYSIS) {
  perm_multi <- run_permanova(nmds_bray$distances, sample_df,
                              "country + antibiotics + delivery_mode")
}

# =============================================================================
# SECTION 6: PHYLUM BAR PLOTS & HEATMAPS
# =============================================================================

# ── Phylum-level stacked bar chart ───────────────────────────────────────────
plot_phylum_bars <- function(ps_phylum, metadata_var = "country") {
  psmelt_df <- psmelt(ps_phylum) |>
    dplyr::rename(Abundance = Abundance) |>
    mutate(Phylum = ifelse(Abundance < 0.01, "Other (<1%)", Phylum))

  p <- ggplot(psmelt_df, aes(x = Sample, y = Abundance, fill = Phylum)) +
    geom_bar(stat = "identity", width = 0.9) +
    facet_wrap(~ .data[[metadata_var]], scales = "free_x", ncol = 3) +
    scale_fill_brewer(palette = "Set2") +
    scale_y_continuous(labels = scales::percent) +
    labs(title = "Phylum-level relative abundance",
         x = NULL, y = "Relative abundance") +
    theme_mb +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          legend.key.size = unit(0.4, "cm"))
  return(p)
}

if (.has_tax && !is.null(ps_phylum)) print(plot_phylum_bars(ps_phylum))

# ── Genus heatmap (top 25) ────────────────────────────────────────────────────
plot_genus_heatmap <- function(ps_relabund, n_top = 25, metadata_var = "country") {
  ps_genus <- tax_glom(ps_relabund, taxrank = "Genus")
  top_taxa  <- names(sort(taxa_sums(ps_genus), decreasing = TRUE))[1:n_top]
  ps_top    <- prune_taxa(top_taxa, ps_genus)

  otu_hm <- otu_table(ps_top) |> as.data.frame()
  rownames(otu_hm) <- tax_table(ps_top)[, "Genus"]

  ann_col <- data.frame(sample_data(ps_top)) |>
    dplyr::select(all_of(metadata_var))

  pheatmap(otu_hm,
           annotation_col = ann_col,
           annotation_colors = list(country = palette_country),
           scale = "row",
           show_colnames = FALSE,
           cluster_rows  = TRUE,
           cluster_cols  = TRUE,
           color         = viridis(100),
           main          = paste0("Top ", n_top, " genera – row-scaled relative abundance"),
           fontsize_row  = 8)
}

if (.has_tax) plot_genus_heatmap(ps_relabund)

# =============================================================================
# SECTION 7: SPEARMAN CORRELATIONS WITH CLINICAL PARAMETERS
# =============================================================================

run_clinical_correlations <- function(ps_rare, clinical_vars) {
  alpha_df <- estimate_richness(ps_rare,
                measures = c("Observed","Shannon","Simpson","Chao1")) |>
    tibble::rownames_to_column("sample_id") |>
    left_join(data.frame(sample_data(ps_rare)) |>
                tibble::rownames_to_column("sample_id"), by = "sample_id")

  # Top 20 genera relative abundance
  ps_genus <- tax_glom(transform_sample_counts(ps_rare, function(x) x/sum(x)),
                       taxrank = "Genus")
  top20    <- names(sort(taxa_sums(ps_genus), TRUE))[1:20]
  ps_top20 <- prune_taxa(top20, ps_genus)
  genus_df <- otu_table(ps_top20) |> t() |> as.data.frame()
  colnames(genus_df) <- tax_table(ps_top20)[, "Genus"]
  genus_df <- genus_df |> tibble::rownames_to_column("sample_id")

  combined <- alpha_df |>
    dplyr::select(sample_id, Shannon, Observed, Chao1, all_of(clinical_vars)) |>
    left_join(genus_df, by = "sample_id") |>
    mutate(across(where(is.character), ~ as.numeric(as.factor(.))))

  # Spearman correlation matrix
  num_cols <- combined |>
    dplyr::select(-sample_id) |>
    dplyr::select(where(is.numeric))

  cor_result <- Hmisc::rcorr(as.matrix(num_cols), type = "spearman")

  # Filter significant correlations (p < 0.05)
  cor_sig <- cor_result$r
  cor_sig[cor_result$P >= 0.05] <- NA

  # Correlation plot: alpha diversity vs clinical vars
  div_clinical_r <- cor_result$r[c("Shannon","Observed","Chao1"), clinical_vars,
                                   drop = FALSE]
  div_clinical_p <- cor_result$P[c("Shannon","Observed","Chao1"), clinical_vars,
                                   drop = FALSE]

  cat("\n=== Spearman correlations: Alpha diversity ~ clinical parameters ===\n")
  cat("Rho values:\n"); print(round(div_clinical_r, 3))
  cat("P-values:\n");   print(round(div_clinical_p, 4))

  # Bubble plot of correlations
  cor_long <- melt(div_clinical_r) |>
    dplyr::rename(Diversity = Var1, Clinical = Var2, Rho = value) |>
    left_join(melt(div_clinical_p) |>
                dplyr::rename(Diversity = Var1, Clinical = Var2, P_value = value),
              by = c("Diversity","Clinical")) |>
    filter(!is.na(Rho))

  p_bubble <- ggplot(cor_long, aes(x = Clinical, y = Diversity,
                                     size = abs(Rho), colour = Rho,
                                     alpha = -log10(P_value + 1e-4))) +
    geom_point() +
    geom_text(data = filter(cor_long, P_value < 0.05),
              aes(label = sprintf("%.2f\np=%.3f", Rho, P_value)),
              size = 2.5, colour = "black", vjust = -1.2) +
    scale_colour_gradient2(low = "#2196F3", mid = "white", high = "#F44336",
                            midpoint = 0, limits = c(-1, 1)) +
    scale_size_continuous(range = c(2, 12)) +
    scale_alpha_continuous(range = c(0.3, 1)) +
    labs(title = "Spearman correlations: Diversity ~ clinical parameters",
         subtitle = "Bubble size = |Rho|, colour = direction, transparency = significance",
         x = NULL, y = "Diversity metric") +
    theme_mb + coord_flip()

  return(list(cor_matrix   = cor_result,
              alpha_data   = alpha_df,
              plot_bubbles = p_bubble))
}

cor_results <- NULL; p_scatter_bf <- NULL
if (FULL_ANALYSIS) {
  clinical_vars <- c("age_months", "breastfeeding_months")
  cor_results <- run_clinical_correlations(ps_rare, clinical_vars)
  print(cor_results$plot_bubbles)

  # ── Scatter: Shannon vs breastfeeding duration ─────────────────────────────
  p_scatter_bf <- cor_results$alpha_data |>
    ggplot(aes(x = breastfeeding_months, y = Shannon, colour = country)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.12) +
    stat_cor(method = "spearman", label.x.npc = "left") +
    scale_colour_manual(values = palette_country) +
    labs(title = "Shannon diversity vs breastfeeding duration",
         x = "Breastfeeding (months)", y = "Shannon index") +
    facet_wrap(~ country) +
    theme_mb
  print(p_scatter_bf)
}

# =============================================================================
# SECTION 8: DIFFERENTIAL ABUNDANCE – ALDEx2
# Compositionally correct test for differentially abundant taxa
# =============================================================================

run_aldex2 <- function(ps_filtered, group_var, ref_group) {
  # Prepare count matrix (taxa x samples)
  count_mat <- otu_table(ps_filtered) |> as.data.frame()
  group_vec  <- sample_data(ps_filtered)[[group_var]]

  # ALDEx2: Dirichlet-multinomial Bayesian approach
  set.seed(42)
  clr_obj  <- aldex.clr(count_mat, conds = group_vec, mc.samples = 128,
                          denom = "all", verbose = TRUE)
  glm_test <- aldex.glm(clr_obj)
  aldex_df <- aldex.glm.effect(clr_obj) |>
    tibble::rownames_to_column("feature_id") |>
    left_join(data.frame(tax_table(ps_filtered)) |>
                tibble::rownames_to_column("feature_id"),
              by = "feature_id")

  # Volcano plot (effect size vs significance)
  aldex_sig <- aldex_df |>
    mutate(significant = glm_test[, paste0("model.", ref_group, " Pr(>|t|).BH")] < 0.05)

  cat("\n=== ALDEx2 Differential Abundance ===\n")
  cat("Significant taxa (BH-adjusted p < 0.05):", sum(aldex_sig$significant, na.rm = TRUE), "\n")

  p_volcano <- ggplot(aldex_df, aes(x = effect, y = -log10(glm_test[,4] + 1e-10),
                                      colour = abs(effect) > 1)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "red") +
    scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "#F44336"),
                         name = "|effect| > 1") +
    labs(title = paste0("ALDEx2 volcano plot (", group_var, ")"),
         x = "Effect size (CLR difference)", y = "-log10(BH-adjusted p)") +
    theme_mb

  return(list(results = aldex_df, plot_volcano = p_volcano))
}

# Run ALDEx2 (country comparison: FIN vs RUS) — needs taxonomy + replication
aldex_finrus <- NULL
if (FULL_ANALYSIS && requireNamespace("ALDEx2", quietly = TRUE)) {
  ps_finrus <- subset_samples(ps_filtered,
    sample_data(ps_filtered)[["country"]] %in% c("FIN","RUS"))
  aldex_finrus <- run_aldex2(ps_finrus, group_var = "country", ref_group = "FIN")
  print(aldex_finrus$plot_volcano)
}

# =============================================================================
# SECTION 9: SAVE ALL RESULTS
# =============================================================================

# Create output directory
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Save phyloseq object
saveRDS(ps_rare, file.path(OUT_DIR, "phyloseq_rarefied.rds"))
saveRDS(nmds_bray, file.path(OUT_DIR, "nmds_braycurtis.rds"))

# Save PermANOVA results
sink(file.path(OUT_DIR, "permanova_results.txt"))
cat("=== PermANOVA: Country effect ===\n")
if (!is.null(perm_country)) print(perm_country$permanova) else
  cat("not computable (insufficient within-group replication; e.g. n=1/group)\n")
if (!is.null(perm_multi)) {
  cat("\n=== PermANOVA: Multi-factor ===\n"); print(perm_multi$permanova)
}
sink()

# Export NMDS scores for reporting
write_csv(nmds_bray$scores_df, file.path(OUT_DIR, "nmds_scores.csv"))

# Save plots as PDF — NMDS always first; the rest only if they were produced.
pdf(file.path(OUT_DIR, "figures.pdf"), width = 10, height = 8)
print(nmds_bray$plot)
if (!is.null(alpha_results)) { print(alpha_results$plot_shannon); print(alpha_results$plot_t1d) }
if (!is.null(cor_results))   print(cor_results$plot_bubbles)
if (!is.null(p_scatter_bf))  print(p_scatter_bf)
if (!is.null(aldex_finrus))  print(aldex_finrus$plot_volcano)
dev.off()

cat("\n=== Analysis complete ===\n")
cat("Outputs saved to:", OUT_DIR, "\n")
cat("Figures:         ", file.path(OUT_DIR, "figures.pdf"), "\n")
cat("NMDS scores:     ", file.path(OUT_DIR, "nmds_scores.csv"), "\n")
cat("PermANOVA:       ", file.path(OUT_DIR, "permanova_results.txt"), "\n")
