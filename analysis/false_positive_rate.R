# =============================================================================
# false_positive_rate.R
# =============================================================================
# False-positive rate of each detection tool, estimated from decoy samples
# (trinucleotide-shuffled reads, k=3 — see decoy/decoy_reads.py).
#
# This is a condensed, sanitised extract of the false-positive-rate analysis
# from the full thesis pipeline. It covers only the decoy-based estimate,
# which uses synthetic null-model reads with no biological signal — the
# section that additionally checked real, unpublished cohort blank samples
# has been removed. Paths and sample IDs below are placeholders; set
# PROJECT_ROOT and populate a benchmark run to reproduce the figure.
#
# Viral taxa detected across the 5 benchmark samples, broken down by method
# (Kraken2/Bracken k25/k30/k35, BAQLaVa, geNomad, VITAP). Since decoy reads
# carry no real viral signal, any detection here is by definition a false
# positive — the count directly estimates each tool's false-positive rate.
# =============================================================================

# ── 1. Configuration ──────────────────────────────────────────────────────────

# Placeholder sample IDs — replace with your own benchmark sample codes.
BENCH_SAMPLES <- c("S1", "S2", "S3", "S4", "S5")
KMER_SIZES    <- c(25, 30, 35)          # all three used in the decoy FPR analysis

DETECT_THRESHOLD_BRACKEN <- 1L          # est_num >= 1 -> detected
DETECT_THRESHOLD_BAQLAVA <- 0           # RPK > 0 -> detected

RNA_REALMS <- c("Riboviria", "Ribozyviria")

# ── Paths ─────────────────────────────────────────────────────────────────────
# Set PROJECT_ROOT (HPC project data dir) and REF_DB_ROOT (reference DBs)
# before running.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = "./data")
REF_DB_ROOT  <- Sys.getenv("REF_DB_ROOT",  unset = "./ref_dbs")

bench_bracken_base  <- file.path(PROJECT_ROOT, "bracken/benchmarking")
bench_baqlava_decoy <- file.path(PROJECT_ROOT,
                                  "BAQLaVa/benchmarking/combined/decoy/decoy_BAQLaVa_VGB_table.tsv")
bench_vitap_base    <- file.path(PROJECT_ROOT, "VITAP/benchmarking")
bench_genomad_base  <- file.path(PROJECT_ROOT, "geNomad/benchmarking")

# Reference taxonomy table (public ICTV RNA virus taxonomy, not sample data)
kraken2_otu_path <- file.path(REF_DB_ROOT, "kraken2/ICTV/kraken2_ICTV_RNA_viruses_k35/kraken2_OTU_table.tsv")

out_dir <- file.path(PROJECT_ROOT, "R/benchmarking/figures")


# ── 2. Libraries ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(scales)
  library(viridis)
})

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ── 3. Shared theme and helpers ───────────────────────────────────────────────

theme_fp <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(face = "bold"),
      legend.position  = "bottom",
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(angle = 30, hjust = 1)
    )
}

save_fig <- function(p, name, width = 9, height = 5) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")),
         p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")),
         p, width = width, height = height, dpi = 300)
  message("Saved -> ", name)
}

METHOD_LEVELS_DECOY <- c(
  "Kraken2/Bracken kmer 25", "Kraken2/Bracken kmer 30",
  "Kraken2/Bracken kmer 35", "BAQLaVa", "geNomad", "VITAP"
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

load_bracken_decoy <- function() {
  message("Loading Bracken decoy data ...")
  results <- lapply(KMER_SIZES, function(k) {
    path <- file.path(bench_bracken_base,
                      paste0("ICTV_RNA_viruses_k", k), "decoy",
                      "bracken_combined_S.txt")
    df <- load_combined_bracken(path)
    if (!is.null(df)) { df$kmer <- k; df }
  })
  bind_rows(Filter(Negate(is.null), results))
}

# ── 4.2  BAQLaVa ─────────────────────────────────────────────────────────────

load_baqlava_decoy <- function() {
  message("Loading BAQLaVa decoy table ...")
  if (!file.exists(bench_baqlava_decoy)) {
    message("  [INFO] Decoy BAQLaVa table absent — FPR = 0.")
    return(tibble(vgb_id = character(),
                  sample = factor(character(), levels = BENCH_SAMPLES),
                  rpk    = numeric(), detected = logical()))
  }
  wide <- read.table(bench_baqlava_decoy, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE)
  wide %>%
    pivot_longer(cols = -`BAQLaVa VGB`, names_to = "col_name", values_to = "rpk") %>%
    rename(vgb_id = `BAQLaVa VGB`) %>%
    mutate(
      col_name = sub("_Abundance-RPKs$", "", col_name),
      sample   = sub("_decoy$", "", col_name),
      detected = rpk > DETECT_THRESHOLD_BAQLAVA,
      sample   = factor(sample, levels = BENCH_SAMPLES)
    ) %>%
    select(-col_name)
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
  bind_cols(
    tibble(genome_id  = df$Genome_ID,
           lin_score  = as.numeric(df[["lineage_score/participation_index"]]),
           confidence = df$Confidence_level),
    tax
  ) %>% filter(!is.na(Realm), Realm %in% RNA_REALMS)
}

load_vitap_decoy <- function() {
  message("Loading VITAP decoy data ...")
  results <- lapply(BENCH_SAMPLES, function(s) {
    path <- file.path(bench_vitap_base, "decoy", s, "best_determined_lineages.tsv")
    df <- load_vitap_file(path)
    if (!is.null(df)) { df$sample <- s; df }
  })
  bind_rows(Filter(Negate(is.null), results))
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

load_genomad_dir <- function(dir_path) {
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
  bind_cols(tibble(genome_id = df$seq_name, virus_score = as.numeric(df$virus_score),
                   genomad_fdr = as.numeric(df$fdr)), tax)
}

load_genomad_decoy <- function() {
  message("Loading geNomad decoy data ...")
  results <- lapply(BENCH_SAMPLES, function(s) {
    df <- load_genomad_dir(file.path(bench_genomad_base, "decoy", s))
    if (!is.null(df)) { df$sample <- s; df }
  })
  results <- Filter(Negate(is.null), results)
  if (length(results) == 0) {
    message("  [WARN] No geNomad decoy files found.")
    return(tibble())
  }
  bind_rows(results) %>% mutate(sample = factor(sample, levels = BENCH_SAMPLES))
}

# ── 4.5  Taxonomy reference table (public ICTV taxonomy, not sample data) ────

.find_col <- function(df, name) {
  m <- grep(paste0("^", name, "$"), names(df), ignore.case = TRUE, value = TRUE)
  if (length(m) > 0) m[1] else NA_character_
}

load_kraken2_taxonomy <- function() {
  message("Loading Kraken2 taxonomy reference table ...")
  if (!file.exists(kraken2_otu_path)) {
    message("  [MISS] ", kraken2_otu_path)
    return(tibble(name = character(), k2_Realm = character()))
  }
  df <- read.table(kraken2_otu_path, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE, quote = "")
  name_col  <- .find_col(df, "species"); if (is.na(name_col)) name_col <- .find_col(df, "name")
  realm_col <- .find_col(df, "realm")
  tibble(
    name     = if (!is.na(name_col))  df[[name_col]]  else rep(NA_character_, nrow(df)),
    k2_Realm = if (!is.na(realm_col)) df[[realm_col]] else rep(NA_character_, nrow(df))
  ) %>% mutate(across(where(is.character), ~ ifelse(trimws(.) == "", NA_character_, trimws(.))))
}


# ── 5. Plot — Decoy detections ────────────────────────────────────────────────
# Any detection in decoy reads is by construction a false positive, since
# uShuffle destroys biological sequence signal while preserving trinucleotide
# frequencies (see decoy/decoy_reads.py).

message("\n-- Loading data for decoy false-positive plot --------------------------")

kraken2_tax <- load_kraken2_taxonomy()

bracken_decoy <- load_bracken_decoy() %>%
  mutate(
    detected = est_num >= DETECT_THRESHOLD_BRACKEN,
    kmer_f   = factor(paste0("k", kmer), levels = paste0("k", KMER_SIZES))
  )

baqlava_decoy <- load_baqlava_decoy()
vitap_decoy   <- load_vitap_decoy()
genomad_decoy <- load_genomad_decoy()

message("-- Bracken decoy  : ", nrow(bracken_decoy), " rows")
message("-- BAQLaVa decoy  : ", nrow(baqlava_decoy), " rows")
message("-- VITAP decoy    : ", nrow(vitap_decoy),   " Riboviria contig rows")
message("-- geNomad decoy  : ", nrow(genomad_decoy), " Riboviria contig rows")

# Count detected taxa per method x sample. Join to the ICTV taxonomy table and
# apply the RNA_REALMS filter so any non-RNA-virus species in the database are
# not counted as false positives.
bracken_decoy_n <- bracken_decoy %>%
  left_join(kraken2_tax %>% select(name, k2_Realm), by = "name") %>%
  filter(is.na(k2_Realm) | k2_Realm %in% RNA_REALMS) %>%
  group_by(kmer_f, sample) %>%
  summarise(n_detected = sum(detected), .groups = "drop") %>%
  mutate(method = factor(
    paste0("Kraken2/Bracken kmer ", gsub("^k", "", as.character(kmer_f))),
    levels = METHOD_LEVELS_DECOY
  ))

baqlava_decoy_n <- baqlava_decoy %>%
  group_by(sample) %>%
  summarise(n_detected = n_distinct(vgb_id[detected]), .groups = "drop") %>%
  mutate(method = factor("BAQLaVa", levels = METHOD_LEVELS_DECOY))

# VITAP: use finest available rank (species > family > order)
vitap_decoy_n <- vitap_decoy %>%
  mutate(taxon = coalesce(vitap_species, Family, Order)) %>%
  filter(!is.na(taxon)) %>%
  group_by(sample) %>%
  summarise(n_detected = n_distinct(taxon), .groups = "drop") %>%
  mutate(method = factor("VITAP", levels = METHOD_LEVELS_DECOY))

# geNomad: use finest available rank (genus > family > order)
genomad_decoy_n <- genomad_decoy %>%
  mutate(taxon = coalesce(Genus, Family, Order)) %>%
  filter(!is.na(taxon)) %>%
  group_by(sample) %>%
  summarise(n_detected = n_distinct(taxon), .groups = "drop") %>%
  mutate(method = factor("geNomad", levels = METHOD_LEVELS_DECOY))

# Complete grid: every method x sample combination, zero-fill missing entries
decoy_grid <- expand_grid(
  method = factor(METHOD_LEVELS_DECOY, levels = METHOD_LEVELS_DECOY),
  sample = factor(BENCH_SAMPLES,       levels = BENCH_SAMPLES)
)

decoy_n <- bind_rows(bracken_decoy_n, baqlava_decoy_n,
                     vitap_decoy_n, genomad_decoy_n) %>%
  mutate(sample = factor(sample, levels = BENCH_SAMPLES)) %>%
  right_join(decoy_grid, by = c("method", "sample")) %>%
  mutate(n_detected = replace_na(n_detected, 0L))

p_decoy <- ggplot(decoy_n, aes(x = method, y = n_detected, fill = sample)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_viridis_d(name = "Sample") +
  # log1p scale: 0 maps to 0, compresses the k25 spike while keeping the
  # low-FPR bars for k35 and VITAP visible.
  scale_y_continuous(
    trans  = "log1p",
    breaks = c(0, 1, 5, 10, 50, 100, 500, 1000, 5000),
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 14)) +
  labs(
    title = "Viral taxa detected in decoy samples",
    x     = NULL,
    y     = "Distinct viral taxa detected (log1p scale)"
  ) +
  theme_fp() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_fig(p_decoy, "FP_01_decoy_detections", width = 9, height = 5)

message("\nDone -- figure saved to: ", out_dir)
