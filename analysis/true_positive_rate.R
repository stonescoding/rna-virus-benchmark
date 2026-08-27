# =============================================================================
# true_positive_rate.R
# =============================================================================
# Sensitivity (TPR) figures for the spiked-in benchmarking experiment.
#
# This is a condensed, sanitised extract of the true-positive-rate analysis
# from the full thesis pipeline. It covers only the synthetic spike-in
# benchmark (known ground truth, public reference genomes) — the sections
# that characterised the real, unpublished study cohort have been removed.
# Paths and sample IDs below are placeholders; set PROJECT_ROOT and populate
# a benchmark run to reproduce the figures.
#
# Four figures:
#
#   TP_01  Sensitivity decay curves  — TPR vs mutation rate, coloured by
#           method, at four representative read depths; faceted by species.
#
#   TP_02  Depth sensitivity curves  — TPR vs reads spiked in (log x-axis)
#           at four representative mutation rates; faceted by species.
#
#   TP_03  Mean TPR summary          — bar chart of mean TPR averaged over
#           all 7 × 8 = 56 conditions; Panel A: per species, Panel B: all
#           four species averaged (headline summary).
#
#   TP_04  TPR heatmap               — full 7 × 8 rate × depth tile grid,
#           faceted method (rows) × species (columns).
#
# NOTE ON PER-SPECIES VS MERGED ANALYSIS
# ----------------------------------------
# The four spike-in species span two phyla (Lenarviricota / Pisuviricota) and
# four families. All detailed figures (TP_01, TP_02, TP_04) are shown per
# species: merging would hide lineage-specific sensitivity differences, which
# are a core finding. TP_03 includes both a per-species and a
# species-averaged panel so a single headline number is also available.
# =============================================================================


# ── 1. Configuration ──────────────────────────────────────────────────────────

SPIKE_SPECIES <- c(
  "Alphanodavirus nodamuraense",
  "Marnavirus taichanarum",
  "Apeevirus quebecense",
  "Pepevirus rubrum"
)
SPIKE_FAMILIES <- c("duinviridae", "fiersviridae", "nodaviridae", "marnaviridae")
SPIKE_FAMILY_TO_SPECIES <- c(
  "Duinviridae"  = "Apeevirus quebecense",
  "Fiersviridae" = "Pepevirus rubrum",
  "Nodaviridae"  = "Alphanodavirus nodamuraense",
  "Marnaviridae" = "Marnavirus taichanarum"
)
SPIKE_LABELS <- c(
  "Alphanodavirus nodamuraense" = "A. nodamuraense",
  "Marnavirus taichanarum"      = "M. taichanarum",
  "Apeevirus quebecense"        = "A. quebecense",
  "Pepevirus rubrum"            = "P. rubrum"
)

MUT_RATES   <- c(0, 5, 10, 15, 20, 25, 30)
READ_COUNTS <- c(50, 100, 200, 500, 1000, 2000, 3000, 5000)
KMER_SIZES_SPIKED <- c(35)

# Placeholder sample IDs — replace with your own benchmark sample codes.
SAMPLES <- c("S1", "S2", "S3", "S4", "S5")

DETECT_THRESHOLD_BRACKEN <- 1L
DETECT_THRESHOLD_BAQLAVA <- 0

VITAP_MIN_CONFIDENCE <- c("High-confidence", "Medium-confidence")

# ── Paths ─────────────────────────────────────────────────────────────────────
# Set PROJECT_ROOT to your HPC project's data directory before running.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = "./data")

bracken_base     <- file.path(PROJECT_ROOT, "bracken/benchmarking")
baqlava_combined <- file.path(PROJECT_ROOT, "BAQLaVa/benchmarking/combined")
vitap_base       <- file.path(PROJECT_ROOT, "VITAP/benchmarking")
genomad_base     <- file.path(PROJECT_ROOT, "geNomad/benchmarking")

baqlava_spiked_table    <- file.path(baqlava_combined, "spiked-in",
                                     "spiked-in_BAQLaVa_VGB_table.tsv")
baqlava_spiked_auxiltab <- file.path(baqlava_combined, "spiked-in",
                                     "spiked-in_VGB_auxiltab.tsv")

out_dir <- file.path(PROJECT_ROOT, "R/benchmarking/figures")

# ── Subsets used in multi-panel line plots ────────────────────────────────────
KEY_READ_DEPTHS <- c(100, 500, 2000, 5000)   # TP_01 columns
KEY_MUT_RATES   <- c(0, 10, 20, 30)          # TP_02 columns


# ── 2. Libraries ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(viridis)
})

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ── 3. Theme, palette, and save helper ───────────────────────────────────────

theme_tp <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(face = "bold"),
      legend.position  = "bottom",
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(angle = 30, hjust = 1)
    )
}

save_fig <- function(p, name, width = 10, height = 7) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")),
         p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")),
         p, width = width, height = height, dpi = 300)
  message("Saved -> ", name)
}

# Method ordering and colours — consistent across all figures
TPR_METHODS <- c("Kraken2/Bracken kmer 35", "BAQLaVa",
                 "geNomad\n(family-level)", "VITAP")
METHOD_COLOURS <- c(
  "Kraken2/Bracken kmer 35" = "#abd9e9",
  "BAQLaVa"                 = "#d73027",
  "geNomad\n(family-level)" = "#f46d43",
  "VITAP"                   = "#1a9641"
)


# ── 4. Loading helpers ────────────────────────────────────────────────────────

# ── 4.1  Bracken ──────────────────────────────────────────────────────────────

load_combined_bracken <- function(path) {
  if (!file.exists(path)) {
    message("  [MISS] ", path)
    return(NULL)
  }
  df <- read.table(path, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE,
                   strip.white = TRUE)
  num_cols  <- grep("_num$",  names(df), value = TRUE)
  frac_cols <- grep("_frac$", names(df), value = TRUE)
  samples   <- sub("_num$", "", num_cols)
  long <- lapply(seq_along(samples), function(i)
    data.frame(name     = df$name,
               taxid    = df$taxonomy_id,
               sample   = samples[i],
               est_num  = df[[num_cols[i]]],
               est_frac = df[[frac_cols[i]]],
               stringsAsFactors = FALSE))
  do.call(rbind, long)
}

load_bracken_spiked_in <- function() {
  message("Loading Bracken spiked-in data ...")
  results <- list()
  for (k in KMER_SIZES_SPIKED) {
    path <- file.path(bracken_base,
                      paste0("ICTV_RNA_viruses_k", k), "spiked-in",
                      "bracken_combined_S.txt")
    df <- load_combined_bracken(path)
    if (!is.null(df)) {
      parsed     <- regmatches(df$sample,
                               regexec("^(.+)_(\\d+)pc_(\\d+)reads$",
                                       df$sample, perl = TRUE))
      df$kmer    <- k
      df$rate    <- as.integer(sapply(parsed, `[`, 3))
      df$n_reads <- as.integer(sapply(parsed, `[`, 4))
      df$sample  <- sapply(parsed, `[`, 2)
      results[[length(results) + 1]] <- df[df$name %in% SPIKE_SPECIES, ]
    }
  }
  if (length(results) == 0)
    return(tibble(name = character(), taxid = integer(), sample = character(),
                  kmer = integer(), rate = integer(), n_reads = integer(),
                  est_num = integer(), est_frac = numeric()))
  bind_rows(results)
}


# ── 4.2  BAQLaVa ─────────────────────────────────────────────────────────────

load_baqlava_spiked_table <- function() {
  message("Loading BAQLaVa spiked-in table ...")
  wide <- read.table(baqlava_spiked_table, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE)
  wide %>%
    pivot_longer(cols = -`BAQLaVa VGB`, names_to = "col_name", values_to = "rpk") %>%
    rename(vgb_id = `BAQLaVa VGB`) %>%
    mutate(col_name = sub("_Abundance-RPKs$", "", col_name)) %>%
    extract(col_name,
            into    = c("sample", "rate", "n_reads"),
            regex   = "^(.+?)_(\\d+)pc_(\\d+)reads$",
            convert = TRUE) %>%
    mutate(detected = rpk > DETECT_THRESHOLD_BAQLAVA,
           sample   = factor(sample, levels = SAMPLES))
}

load_baqlava_auxiltab <- function() {
  message("Loading BAQLaVa spiked-in auxiltab ...")
  read.table(baqlava_spiked_auxiltab, header = TRUE, sep = "\t",
             stringsAsFactors = FALSE, check.names = FALSE)
}


# ── 4.3  VITAP ────────────────────────────────────────────────────────────────

parse_vitap_lineage <- function(lineage_vec) {
  fields <- strsplit(lineage_vec, ";", fixed = TRUE)
  data.frame(
    vitap_species = sapply(fields, function(x) x[1]),
    Genus         = sapply(fields, function(x) x[2]),
    Family        = sapply(fields, function(x) x[3]),
    Order         = sapply(fields, function(x) x[4]),
    Class         = sapply(fields, function(x) x[5]),
    Phylum        = sapply(fields, function(x) x[6]),
    Kingdom       = sapply(fields, function(x) x[7]),
    Realm         = sapply(fields, function(x) x[8]),
    stringsAsFactors = FALSE
  ) %>% mutate(across(everything(), ~ ifelse(. == "-", NA_character_, .)))
}

load_vitap_file <- function(path) {
  if (!file.exists(path)) {
    message("  [MISS] ", path)
    return(NULL)
  }
  df <- read.table(path, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE, quote = "")
  df <- df[grepl("^NODE_|^k\\d+_", df$Genome_ID), ]
  if (nrow(df) == 0) return(NULL)
  tax <- parse_vitap_lineage(df$lineage)
  out <- bind_cols(
    tibble(genome_id  = df$Genome_ID,
           lin_score  = as.numeric(df[["lineage_score/participation_index"]]),
           confidence = df$Confidence_level),
    tax
  ) %>% filter(!is.na(Realm), Realm %in% c("Riboviria", "Ribozyviria"))
  if (!is.null(VITAP_MIN_CONFIDENCE))
    out <- filter(out, confidence %in% VITAP_MIN_CONFIDENCE)
  if (nrow(out) == 0) NULL else out
}

load_vitap_spiked_in <- function() {
  message("Loading VITAP spiked-in data ...")
  results <- list()
  for (s in SAMPLES)
    for (rate in MUT_RATES)
      for (n in READ_COUNTS) {
        path <- file.path(vitap_base, "spiked-in", s,
                          paste0(rate, "pc"), paste0(n, "_reads"),
                          "best_determined_lineages.tsv")
        df <- load_vitap_file(path)
        if (!is.null(df)) {
          df$sample <- s; df$rate <- rate; df$n_reads <- n
          results[[length(results) + 1]] <- df
        }
      }
  if (length(results) == 0) {
    message("  [WARN] No VITAP spiked-in files found.")
    return(tibble())
  }
  bind_rows(results)
}


# ── 4.4  geNomad ─────────────────────────────────────────────────────────────

parse_genomad_taxonomy <- function(tax_vec) {
  fields <- strsplit(tax_vec, ";", fixed = TRUE)
  fix <- function(x, i) {
    v <- if (length(x) >= i) x[i] else NA_character_
    if (is.na(v) || nchar(trimws(v)) == 0) NA_character_ else v
  }
  data.frame(
    Realm   = sapply(fields, fix, 2L),
    Kingdom = sapply(fields, fix, 3L),
    Phylum  = sapply(fields, fix, 4L),
    Class   = sapply(fields, fix, 5L),
    Order   = sapply(fields, fix, 6L),
    Family  = sapply(fields, fix, 7L),
    Genus   = sapply(fields, fix, 8L),
    stringsAsFactors = FALSE
  )
}

load_genomad_file <- function(dir_path) {
  candidates <- Sys.glob(file.path(dir_path, "*_summary", "*_virus_summary.tsv"))
  if (length(candidates) == 0) {
    message("  [MISS] No virus_summary.tsv in: ", dir_path)
    return(NULL)
  }
  df <- tryCatch(
    read.table(candidates[1], header = TRUE, sep = "\t",
               stringsAsFactors = FALSE, check.names = FALSE, quote = ""),
    error = function(e) { message("  [ERR] ", candidates[1], ": ", e$message); NULL }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- df[grepl("^NODE_|^k\\d+_", df$seq_name), ]
  if (nrow(df) == 0) return(NULL)
  df <- df[grepl("Riboviria|Ribozyviria", df$taxonomy, ignore.case = TRUE), ]
  if (nrow(df) == 0) return(NULL)
  tax <- parse_genomad_taxonomy(df$taxonomy)
  bind_cols(tibble(genome_id   = df$seq_name,
                   virus_score = as.numeric(df$virus_score),
                   genomad_fdr = as.numeric(df$fdr)),
            tax)
}

load_genomad_spiked_in <- function() {
  message("Loading geNomad spiked-in data ...")
  results <- list()
  for (s in SAMPLES)
    for (rate in MUT_RATES)
      for (n in READ_COUNTS) {
        dir_path <- file.path(genomad_base, "spiked-in", s,
                              paste0(rate, "pc"), paste0(n, "_reads"))
        df <- load_genomad_file(dir_path)
        if (!is.null(df)) {
          df$sample <- s; df$rate <- rate; df$n_reads <- n
          results[[length(results) + 1]] <- df
        }
      }
  if (length(results) == 0) {
    message("  [WARN] No geNomad spiked-in files found.")
    return(tibble())
  }
  bind_rows(results) %>% mutate(sample = factor(sample, levels = SAMPLES))
}


# ── 5. Load spiked-in data ────────────────────────────────────────────────────

message("\n-- Loading spiked-in data --------------------------------------------")

bracken_spiked <- load_bracken_spiked_in() %>%
  mutate(
    detected = est_num >= DETECT_THRESHOLD_BRACKEN,
    species  = factor(name, levels = SPIKE_SPECIES)
  )

baqlava_aux   <- load_baqlava_auxiltab()
spike_vgb_ids <- baqlava_aux %>%
  filter(tolower(Family) %in% SPIKE_FAMILIES) %>%
  pull(VGB_ID)

baqlava_spiked <- load_baqlava_spiked_table() %>%
  left_join(baqlava_aux %>% select(VGB_ID, Reference_Species, Family),
            by = c("vgb_id" = "VGB_ID")) %>%
  filter(vgb_id %in% spike_vgb_ids)

vitap_spiked <- load_vitap_spiked_in() %>%
  mutate(
    sample        = factor(sample, levels = SAMPLES),
    is_spike_hit  = tolower(Family) %in% SPIKE_FAMILIES,
    spike_species = ifelse(vitap_species %in% SPIKE_SPECIES,
                           vitap_species, NA_character_)
  )

genomad_spiked <- load_genomad_spiked_in() %>%
  mutate(
    is_spike_hit  = tolower(Family) %in% SPIKE_FAMILIES,
    spike_species = SPIKE_FAMILY_TO_SPECIES[Family]
  )

message("-- Bracken spiked : ", nrow(bracken_spiked), " rows")
message("-- BAQLaVa spiked : ", nrow(baqlava_spiked), " rows (spike VGBs only)")
message("-- VITAP spiked   : ", nrow(vitap_spiked),   " Riboviria contig rows")
message("-- geNomad spiked : ", nrow(genomad_spiked), " Riboviria contig rows")


# ── 6. Compute tpr_combined ───────────────────────────────────────────────────

message("\n-- Computing per-condition TPR -----------------------------------------")

# Bracken k35 — species directly detected
bracken_tpr <- bracken_spiked %>%
  filter(kmer == 35) %>%
  group_by(species, rate, n_reads) %>%
  summarise(n_samples  = length(SAMPLES),
            n_detected = sum(detected),
            tpr        = n_detected / n_samples,
            .groups    = "drop") %>%
  mutate(method = "Kraken2/Bracken kmer 35")

# BAQLaVa — sample "detects" a species if any of its VGBs has RPK > 0
baqlava_tpr <- baqlava_spiked %>%
  group_by(Reference_Species, rate, n_reads, sample) %>%
  summarise(any_detected = any(detected), .groups = "drop") %>%
  right_join(
    expand_grid(Reference_Species = SPIKE_SPECIES, sample = SAMPLES,
                rate = MUT_RATES, n_reads = READ_COUNTS),
    by = c("Reference_Species", "sample", "rate", "n_reads")
  ) %>%
  mutate(any_detected = replace_na(any_detected, FALSE)) %>%
  group_by(Reference_Species, rate, n_reads) %>%
  summarise(n_samples  = length(SAMPLES),
            n_detected = sum(any_detected),
            tpr        = n_detected / n_samples,
            .groups    = "drop") %>%
  rename(species = Reference_Species) %>%
  mutate(method  = "BAQLaVa",
         species = factor(species, levels = SPIKE_SPECIES))

# VITAP — species-level classification required for a true positive
vitap_tpr <- vitap_spiked %>%
  filter(!is.na(spike_species)) %>%
  distinct(spike_species, sample, rate, n_reads) %>%
  mutate(any_detected = TRUE) %>%
  right_join(
    expand_grid(spike_species = SPIKE_SPECIES, sample = SAMPLES,
                rate = MUT_RATES, n_reads = READ_COUNTS),
    by = c("spike_species", "sample", "rate", "n_reads")
  ) %>%
  mutate(any_detected = replace_na(any_detected, FALSE)) %>%
  group_by(spike_species, rate, n_reads) %>%
  summarise(n_samples  = n(),
            n_detected = sum(any_detected),
            tpr        = n_detected / n_samples,
            .groups    = "drop") %>%
  rename(species = spike_species) %>%
  mutate(method  = "VITAP",
         species = factor(species, levels = SPIKE_SPECIES))

# geNomad — family-level proxy (each spike species maps to a unique family)
genomad_tpr <- genomad_spiked %>%
  filter(is_spike_hit, !is.na(spike_species)) %>%
  distinct(spike_species, sample, rate, n_reads) %>%
  mutate(any_detected = TRUE) %>%
  right_join(
    expand_grid(spike_species = SPIKE_SPECIES, sample = SAMPLES,
                rate = MUT_RATES, n_reads = READ_COUNTS),
    by = c("spike_species", "sample", "rate", "n_reads")
  ) %>%
  mutate(any_detected = replace_na(any_detected, FALSE)) %>%
  group_by(spike_species, rate, n_reads) %>%
  summarise(n_samples  = length(SAMPLES),
            n_detected = sum(any_detected),
            tpr        = n_detected / n_samples,
            .groups    = "drop") %>%
  rename(species = spike_species) %>%
  mutate(method  = "geNomad\n(family-level)",
         species = factor(species, levels = SPIKE_SPECIES))

# Complete grid — zero-fill any method x species x condition not yet present
tpr_grid <- expand_grid(
  method  = TPR_METHODS,
  species = factor(SPIKE_SPECIES, levels = SPIKE_SPECIES),
  rate    = MUT_RATES,
  n_reads = READ_COUNTS
)

tpr_combined <- bind_rows(bracken_tpr, baqlava_tpr, genomad_tpr, vitap_tpr) %>%
  mutate(species = as.character(species)) %>%
  right_join(tpr_grid %>% mutate(species = as.character(species)),
             by = c("method", "species", "rate", "n_reads")) %>%
  mutate(
    tpr        = replace_na(tpr,        0),
    n_detected = replace_na(n_detected, 0L),
    n_samples  = replace_na(n_samples,  5L),
    species    = factor(species, levels = SPIKE_SPECIES),
    method     = factor(method,  levels = TPR_METHODS),
    rate_f     = factor(rate,    levels = MUT_RATES),
    n_reads_f  = factor(n_reads, levels = READ_COUNTS)
  )

message("-- tpr_combined: ", nrow(tpr_combined), " rows | ",
        n_distinct(tpr_combined$method), " methods x ",
        n_distinct(tpr_combined$species), " species x ",
        n_distinct(tpr_combined$rate), " rates x ",
        n_distinct(tpr_combined$n_reads), " read depths")


# ── 7. Figures ────────────────────────────────────────────────────────────────

# ── TP_01  Sensitivity decay curves ──────────────────────────────────────────
# How TPR falls as sequence divergence increases, at four fixed read depths.

message("\n-- TP_01: Sensitivity decay curves")

METHOD_LINETYPES <- c(
  "Kraken2/Bracken kmer 35" = "solid",
  "BAQLaVa"                 = "dashed",
  "geNomad\n(family-level)" = "dotdash",
  "VITAP"                   = "dotted"
)
METHOD_SHAPES <- c(
  "Kraken2/Bracken kmer 35" = 16,   # filled circle
  "BAQLaVa"                 = 17,   # filled triangle
  "geNomad\n(family-level)" = 15,   # filled square
  "VITAP"                   = 18    # filled diamond
)

p_tp01 <- tpr_combined %>%
  filter(n_reads %in% KEY_READ_DEPTHS) %>%
  mutate(n_reads_lab = factor(paste0(n_reads, " reads"),
                              levels = paste0(KEY_READ_DEPTHS, " reads"))) %>%
  ggplot(aes(x = rate, y = tpr, colour = method, linetype = method,
             shape = method, group = method)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.8)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = METHOD_COLOURS,   name = NULL) +
  scale_linetype_manual(values = METHOD_LINETYPES, name = NULL) +
  scale_shape_manual(values = METHOD_SHAPES,     name = NULL) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1),
                     breaks = seq(0, 1, 0.2)) +
  scale_x_continuous(breaks = MUT_RATES) +
  facet_grid(species ~ n_reads_lab, labeller = labeller(species = SPIKE_LABELS)) +
  labs(
    title    = "Sensitivity decay with increasing sequence divergence",
    subtitle = paste0("True positive rate vs mutation rate at ",
                      length(KEY_READ_DEPTHS), " representative read depths"),
    x        = "Mutation rate (%)",
    y        = "True positive rate"
  ) +
  theme_tp()

save_fig(p_tp01, "TP_01_sensitivity_decay", width = 12, height = 10)


# ── TP_02  Depth sensitivity curves ──────────────────────────────────────────
# How TPR rises with sequencing depth, at four fixed mutation rates.
# x-axis: log10(n_reads) so that position_dodge operates uniformly in visual
# space, unlike dodge applied in original linear units.

message("-- TP_02: Depth sensitivity curves")

p_tp02 <- tpr_combined %>%
  filter(rate %in% KEY_MUT_RATES) %>%
  mutate(
    rate_lab  = factor(paste0(rate, "% mutation"),
                       levels = paste0(KEY_MUT_RATES, "% mutation")),
    log_reads = log10(n_reads)
  ) %>%
  ggplot(aes(x = log_reads, y = tpr, colour = method, linetype = method,
             shape = method, group = method)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.04)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.04)) +
  scale_colour_manual(values = METHOD_COLOURS,    name = NULL) +
  scale_linetype_manual(values = METHOD_LINETYPES, name = NULL) +
  scale_shape_manual(values = METHOD_SHAPES,      name = NULL) +
  scale_x_continuous(breaks = log10(READ_COUNTS), labels = READ_COUNTS) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1),
                     breaks = seq(0, 1, 0.2)) +
  facet_grid(species ~ rate_lab, labeller = labeller(species = SPIKE_LABELS)) +
  labs(
    title    = "Sensitivity as a function of sequencing depth",
    subtitle = paste0("True positive rate vs reads spiked in at ",
                      length(KEY_MUT_RATES), " representative mutation rates"),
    x        = "Reads spiked in (log10 scale)",
    y        = "True positive rate"
  ) +
  theme_tp() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_fig(p_tp02, "TP_02_depth_curves", width = 12, height = 10)


# ── TP_03  Mean TPR summary ───────────────────────────────────────────────────
# Panel A: mean TPR per method x species (averaged over 56 conditions).
# Panel B: mean TPR per method averaged over all four species combined.

message("-- TP_03: Mean TPR summary")

mean_tpr_species <- tpr_combined %>%
  group_by(method, species) %>%
  summarise(mean_tpr = mean(tpr), .groups = "drop") %>%
  mutate(species_lab = factor(SPIKE_LABELS[as.character(species)],
                              levels = SPIKE_LABELS))

mean_tpr_all <- tpr_combined %>%
  group_by(method) %>%
  summarise(mean_tpr = mean(tpr), .groups = "drop") %>%
  mutate(species_lab = factor("All species\n(mean)",
                              levels = "All species\n(mean)"))

y_ceiling <- ceiling(max(mean_tpr_species$mean_tpr,
                         mean_tpr_all$mean_tpr) * 10) / 10 + 0.06

bar_theme <- theme_tp() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_tp03a <- ggplot(mean_tpr_species, aes(x = method, y = mean_tpr, fill = method)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = scales::percent(mean_tpr, accuracy = 1)),
            vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = METHOD_COLOURS, guide = "none") +
  scale_y_continuous(labels = percent_format(), limits = c(0, y_ceiling),
                     expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  facet_wrap(~ species_lab, nrow = 1) +
  labs(x = NULL, y = "Mean TPR (all 56 conditions)") +
  bar_theme

p_tp03b <- ggplot(mean_tpr_all, aes(x = method, y = mean_tpr, fill = method)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = scales::percent(mean_tpr, accuracy = 1)),
            vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = METHOD_COLOURS, guide = "none") +
  scale_y_continuous(labels = percent_format(), limits = c(0, y_ceiling),
                     expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  facet_wrap(~ species_lab, nrow = 1) +
  labs(x = NULL, y = NULL) +
  bar_theme

p_tp03 <- p_tp03a + p_tp03b +
  plot_layout(widths = c(4, 1)) +
  plot_annotation(
    title    = "Mean true positive rate across all factorial conditions",
    subtitle = "Left: per spike-in species | Right: averaged over all four species"
  )

save_fig(p_tp03, "TP_03_mean_tpr_summary", width = 14, height = 5)


# ── TP_04  TPR heatmap (full factorial grid) ──────────────────────────────────
# Complete 7 (mutation rates) x 8 (read depths) tile grid.
# facet_grid(method ~ species): methods are rows, species are columns.

message("-- TP_04: TPR heatmap (full factorial grid)")

p_tp04 <- tpr_combined %>%
  ggplot(aes(x = rate_f, y = n_reads_f, fill = tpr)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = scales::percent(tpr, accuracy = 1)),
            size = 1.8, colour = "grey15") +
  facet_grid(method ~ species, labeller = labeller(species = SPIKE_LABELS)) +
  scale_fill_viridis_c(name = "True positive rate", limits = c(0, 1),
                       labels = percent_format()) +
  labs(
    title    = "Detection sensitivity: full mutation-rate x read-depth factorial design",
    subtitle = "Methods (rows) x spike-in species (columns); TPR = fraction of 5 samples detected",
    x        = "Mutation rate (%)",
    y        = "Reads spiked in"
  ) +
  theme_tp()

save_fig(p_tp04, "TP_04_tpr_heatmap", width = 12, height = 9)

message("\nDone -- figures saved to: ", out_dir)
