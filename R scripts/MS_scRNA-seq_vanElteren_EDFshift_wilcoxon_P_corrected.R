# ==============================================================================
# Van Elteren Stratified Wilcoxon - Genome-Wide Multiple-Testing Correction
# Single-cell protein expression - patient samples only (controls excluded)
# ==============================================================================
#
# PURPOSE
#   Recomputes the Van Elteren stratified Wilcoxon test (strata = patient)
#   and corrects for multiple testing at GENOME-WIDE scale, rather than only
#   within the local set of tests run for one protein/gene at a time.
#
# WHY GENOME-WIDE CORRECTION
#   This script is run once per protein. Local BH (Benjamini-Hochberg)
#   correction only accounts for the ~19 cell types x ~3 timepoint
#   comparisons tested WITHIN one protein's run (~50-60 tests). It does not
#   know that the same procedure is repeated independently across the full
#   panel of GENOME_WIDE_N genes/proteins. Two consequences:
#     1. Local BH stringency varies gene-to-gene depending on how many cell
#        types happened to pass filtering for that particular gene -- an
#        artifact of missing data, not evidence strength.
#     2. If "significant" hits are later pooled across all genes, the true
#        number of comparisons is GENOME_WIDE_N x (tests per gene), not just
#        the local ~60 -- local BH offers no protection against this.
#
#   Fix: apply a FIXED, GENOME-WIDE significance threshold to every gene,
#   using GENOME_WIDE_N as the family size (same logic as GWAS "genome-wide
#   significance" thresholds).
#
# TWO CORRECTIONS COMPUTED SIDE BY SIDE
#   1. Bonferroni  : p_adj = min(1, p_raw * GENOME_WIDE_N)
#                    Valid regardless of the other GENOME_WIDE_N-1 genes'
#                    p-values -- no ranking assumption required.
#   2. Holm (genome-wide, practitioner form):
#                    Sort this gene's m local p-values ascending; use
#                    denominator (GENOME_WIDE_N - rank + 1) instead of the
#                    usual local (m - rank + 1); step down with cummax.
#                    CAVEAT: a fully rigorous, assumption-free extension of
#                    Holm to an unseen family of this size collapses back to
#                    ORDINARY LOCAL HOLM (the worst-case-safe assumption
#                    contains no information about the other genes). The
#                    formula used here is the common practitioner shortcut,
#                    which will sit numerically very close to Bonferroni
#                    whenever GENOME_WIDE_N >> local test count (true here:
#                    45,675 >> ~60). This is shown alongside Bonferroni so
#                    you can see how close they are, not as an independently
#                    rigorous alternative.
#
#   With alpha = 0.05 and GENOME_WIDE_N = 45,675:
#     alpha / N = 1.095e-6   (two-sided)
#     Z_critical = qnorm(1 - alpha/N/2) ~= 4.87
#   This is computed programmatically below (Z_CRIT), not hardcoded.
#
# DATA SELECTION (UNCHANGED from the original single-folder version)
#   Filenames must follow SampleID_Timepoint_Protein.xlsx (>= 3 underscore
#   parts; the protein name is taken from the filename, exactly as before).
#   Control samples (ctrl_*.xlsx / ctrl-*.xlsx) are excluded before loading.
#   Canonical CT_ORDER cell-type list, MIN_CELLS / MIN_TOTAL_CELLTYPE_CELLS
#   thresholds, fixed timepoint colour scheme -- all identical to before.
#
# BATCH PROCESSING (new -- added as an outer wrapper only)
#   The script now asks for a BATCH folder that contains one SUBFOLDER per
#   gene. For each subfolder, the ORIGINAL file-discovery / loading / Van
#   Elteren / correction / plotting pipeline runs completely unchanged,
#   exactly as it did for a single folder before. The only difference is
#   where results are written: each gene's output goes to
#     {batch_dir}/Results/{gene_folder_name}/results_{protein_name}/
#   where {protein_name} is still the protein parsed from the XLSX filenames
#   (unchanged logic). If your files are named consistently with their gene
#   folder, results_{protein_name} and {gene_folder_name} will normally
#   match or closely correspond.
#
# EDF-SHIFT / WILCOXON EXTENSION (new; everything above is unchanged)
#   The question this addresses: at each timepoint the data give an empirical
#   distribution function (EDF) of expression per cell type. Is the SHIFT
#   between those curves real - for all cells pooled, and for each individual
#   immune cell type? Three tests of the same shift are now reported side by
#   side, each corrected to the same genome-wide family size:
#
#     VE  Van Elteren stratified Wilcoxon (strata = patient).  PRIMARY.
#         Unchanged code; only its p-value is now additionally carried on the
#         -log10 scale so it can no longer underflow to 0.
#     WX  Pooled Wilcoxon rank-sum on cells, unstratified. Cell-level and
#         therefore PSEUDOREPLICATED (n = cells, not patients). Reported for
#         comparability with the usual single-cell literature, not as primary.
#     PT  Wilcoxon signed-rank on the per-patient AUC. For each patient with
#         both timepoints, AUC_i = P(cell at TP_b > cell at TP_a) is that
#         patient's own EDF shift; the test asks whether those shifts sit
#         consistently on one side of 0.5. The independent unit is the
#         PATIENT, so this is the conservative, reproducibility-based claim.
#
#   Descriptive EDF quantiles (Q50/Q75/Q90/Q95) per timepoint and their
#   shifts, the pooled AUC and the rank-biserial effect size are reported on
#   the same rows, so effect magnitude can be read independently of p.
#
# WHY RAW p-VALUES CAN APPEAR AS 0
#   A double cannot represent a value below ~4.94e-324. The two-sided normal
#   tail 2*pnorm(-|Z|) reaches that floor at |Z| > 38.485, so coin::pvalue()
#   returns EXACTLY 0 for larger |Z| (e.g. Z = -49.79 has true p = 8.24e-541).
#   This is a printing/storage artefact, not a true zero. Every p in the new
#   MASTER output is therefore carried as -log10(p), recovered from Z via
#   pnorm(..., log.p = TRUE), plus a text rendering in the *_p_exact columns.
#   Such enormous |Z| also reflects the CELL count, not effect size - hence
#   the patient-level test above.
#
# OUTPUT (per gene folder, per protein found inside it)
#   VanElteren_stratifiedWilcoxon_perCellType.csv   (genome-wide corrected)
#   VanElteren_ALL_combined.csv                     (genome-wide corrected)
#   {protein}_MASTER_EDFshift_VanElteren_Wilcoxon_GenomeWide.csv   [NEW]
#        ONE file: ALL-cells-pooled row + one row per immune cell type,
#        per timepoint comparison, with all three tests, both genome-wide
#        corrections, effect sizes, EDF quantile shifts and QC flags.
#   Significance_definitions.csv                                   [NEW]
#   {protein}_VanElteren_GenomeWide_Analysis.pdf    (forest plot + heatmaps
#        + 3 new pages: three-test heatmap, per-patient AUC forest, methods)
#
#
# READING THE OUTPUT BACK IN
#   The *_p_exact columns are TEXT (e.g. "8.242e-541"). If they are re-parsed
#   as numeric they will underflow to 0 again, and Excel will do the same.
#   The authoritative machine-readable values are the *_neg_log10_* columns.
#   To keep the text intact:
#     read_csv(f, col_types = cols(.default = col_guess(),
#                                  VE_p_exact = col_character(),
#                                  VE_p_adj_bonf_exact = col_character(),
#                                  VE_p_adj_holm_exact = col_character()))
# OUTPUT (batch level)
#   MASTER_ALL_GENES_EDFshift_VanElteren_Wilcoxon_GenomeWide.csv   [NEW]
#        all per-gene MASTER files concatenated.
#
# ==============================================================================

rm(list = ls())

# ------------------------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------------------------
required_pkgs <- c(
  "ggplot2", "dplyr", "readr", "readxl",
  "purrr", "scales", "RColorBrewer", "coin", "patchwork"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ==============================================================================
# 1. CONFIGURATION  (unchanged)
# ==============================================================================

MIN_CELLS                <- 10
MIN_TOTAL_CELLTYPE_CELLS <- 20
TIME_LEVELS  <- NULL   # NULL = auto numeric order
TIME_COLOURS <- NULL   # NULL = fixed grey/green/red/blue scheme

# -- Genome-wide correction parameters ----------------------------------------
GENOME_WIDE_N <- 45675L   # total distinguishable genes/proteins in the panel
ALPHA         <- 0.05     # family-wise error rate target

# Two-sided genome-wide Z critical value, derived (not hardcoded):
Z_CRIT <- qnorm(1 - ALPHA / GENOME_WIDE_N / 2)
message(sprintf(
  "[Genome-wide threshold] N=%s  alpha=%.3g  alpha/N=%.4g  Z_crit=%.3f",
  scales::comma(GENOME_WIDE_N), ALPHA, ALPHA / GENOME_WIDE_N, Z_CRIT))

# Page size - A4 landscape
PDF_W <- 11.69
PDF_H <-  8.27

# Canonical cell-type order - only these are analysed
CT_ORDER <- c(
  "Tcm/Naive helper T cells",
  "Tem/Temra cytotoxic T cells",
  "Tem/Trm cytotoxic T cells",
  "Regulatory T cells",
  "Naive B cells",
  "Memory B cells",
  "Age-associated B cells",
  "Plasma cells",
  "Plasmablasts",
  "NK cells",
  "CD16+ NK cells",
  "CD16- NK cells",
  "DC1",
  "DC2",
  "pDC",
  "Classical monocytes",
  "Non-classical monocytes",
  "ILC3",
  "MAIT cells"
)


# ==============================================================================
# 1b. CONFIGURATION - EDF-SHIFT / WILCOXON EXTENSION            [NEW]
# ==============================================================================
# Nothing above this point has been altered. This block only ADDS settings used
# by the new EDF-shift / Wilcoxon section; the Van Elteren pipeline itself is
# untouched.

# Minimum number of patients contributing BOTH timepoints for the
# patient-level (paired) test to be regarded as interpretable.
MIN_PAIRED_PATIENTS <- 5L

# Optional cap on the number of cells per group fed into the POOLED
# (unstratified) Wilcoxon rank computation. NULL = no cap (exact).
# Set to e.g. 2000000L only if memory becomes a problem; rank-based
# statistics are unbiased under random subsampling.
MAX_POOLED_N <- NULL

# Quantiles of the empirical distribution function (EDF) reported per
# timepoint, so that "curve shift" can be read off directly.
EDF_QUANTILES <- c(0.50, 0.75, 0.90, 0.95)

# ------------------------------------------------------------------------------
# SIGNIFICANCE DEFINITION (applies to every corrected p-value in this script)
# ------------------------------------------------------------------------------
#   Symbol   Condition on the GENOME-WIDE CORRECTED p-value (p_adj)
#   ------   ------------------------------------------------------
#   ns       p_adj >= 0.05        (not significant)
#   *        p_adj <  0.05
#   **       p_adj <  0.01
#   ***      p_adj <  0.001
#   ****     p_adj <  0.0001      (4-tier variant only; the 3-tier column
#                                  reports these as ***)
#   NA       test not evaluable (too few strata / degenerate variance)
#
#   Stars are ALWAYS assigned on the CORRECTED p-value, never on the raw one.
#   Two corrected values are reported side by side, both with family size
#   N = GENOME_WIDE_N:
#       Bonferroni : p_adj = min(1, p_raw * N)
#       Holm       : practitioner genome-wide form (see section 5d header)
#
#   Equivalent two-sided |Z| thresholds for the asymptotic-normal tests
#   (Van Elteren, pooled Wilcoxon) at N = 45,675 are printed at start-up.
#
#   Because p_raw can be smaller than the smallest representable double
#   (~4.94e-324), every p-value in the new outputs is ALSO carried on the
#   -log10 scale, where no underflow occurs. -log10(p) thresholds are:
#       *    : -log10(p_adj) > 1.30103   (= log10(20))
#       **   : -log10(p_adj) > 2
#       ***  : -log10(p_adj) > 3
#       **** : -log10(p_adj) > 4
# ------------------------------------------------------------------------------

# Genome-wide two-sided |Z| thresholds, derived (not hardcoded)
GW_ALPHAS  <- c(0.05, 0.01, 0.001, 0.0001)
GW_Z_TABLE <- data.frame(
  alpha      = GW_ALPHAS,
  alpha_gw   = GW_ALPHAS / GENOME_WIDE_N,
  Z_critical = qnorm(1 - GW_ALPHAS / GENOME_WIDE_N / 2),
  symbol     = c("*", "**", "***", "****")
)
message("[Genome-wide |Z| thresholds, two-sided, N = ",
        format(GENOME_WIDE_N, big.mark = ","), "]")
for (i in seq_len(nrow(GW_Z_TABLE)))
  message(sprintf("   %-4s alpha=%-8.4g  alpha/N=%-10.4g  |Z| > %.3f",
                  GW_Z_TABLE$symbol[i], GW_Z_TABLE$alpha[i],
                  GW_Z_TABLE$alpha_gw[i], GW_Z_TABLE$Z_critical[i]))

# Double-precision underflow reference points (why raw p can print as 0):
#   |Z| > 37.538  -> p below the smallest NORMAL double (2.225e-308)
#   |Z| > 38.485  -> p below the smallest DENORMAL double (4.941e-324)
#                    => R stores it as exactly 0
Z_UNDERFLOW_NORMAL   <- 37.5378
Z_UNDERFLOW_DENORMAL <- 38.4854


# ------------------------------------------------------------------------------
# 2. Batch folder selection
# ------------------------------------------------------------------------------
# Select the BATCH folder: it must contain one subfolder per gene, and each
# gene subfolder holds that gene's patient XLSX files, named exactly as
# before (SampleID_Timepoint_Protein.xlsx).
select_folder <- function() {
  if (interactive()) {
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
      f <- rstudioapi::selectDirectory(
        caption = "Select the BATCH folder (contains one subfolder per gene)")
      if (!is.null(f)) return(f)
    }
    if (requireNamespace("tcltk", quietly = TRUE)) {
      f <- tcltk::tk_choose.dir(caption = "Select batch folder")
      if (!is.na(f)) return(f)
    }
  }
  trimws(readline("Enter full path to the batch folder (one subfolder per gene): "))
}

batch_dir <- select_folder()
stopifnot(dir.exists(batch_dir))
message("Batch folder: ", batch_dir)

# -- Discover gene subfolders --------------------------------------------------
# Uses list.files() + file.info()$isdir rather than list.dirs(), to avoid any
# ambiguity about whether the root path itself gets included.
list_gene_subfolders <- function(root) {
  entries <- list.files(root, full.names = TRUE, no.. = TRUE)
  if (length(entries) == 0) return(character(0))
  info    <- file.info(entries)
  dirs    <- entries[!is.na(info$isdir) & info$isdir]
  dirs[!grepl("^\\.", basename(dirs)) &
       !grepl("^results$", basename(dirs), ignore.case = TRUE)]
}

gene_dirs <- list_gene_subfolders(batch_dir)
if (length(gene_dirs) == 0)
  stop("No gene subfolders found in: ", batch_dir,
       "\nExpected one subfolder per gene, each containing patient XLSX files.")

gene_names <- basename(gene_dirs)
message(sprintf("Found %d gene folders: %s%s",
                length(gene_dirs),
                paste(utils::head(gene_names, 8), collapse = ", "),
                if (length(gene_names) > 8) ", ..." else ""))

# -- Output root: {batch_dir}/Results/{gene_folder_name}/ ---------------------
results_root <- file.path(batch_dir, "Results")
dir.create(results_root, showWarnings = FALSE, recursive = TRUE)
message("Output root: ", results_root)


# ------------------------------------------------------------------------------
# 3. File discovery helper - patient files only (UNCHANGED from original)
# ------------------------------------------------------------------------------
# Filenames must be SampleID_Timepoint_Protein.xlsx (>= 3 underscore parts);
# the protein name is parsed from the filename, exactly as in the original
# single-folder script. This function is unchanged; it is simply called once
# per gene subfolder inside the batch loop instead of once globally.
parse_patient_file <- function(fpath) {
  base  <- tools::file_path_sans_ext(basename(fpath))
  parts <- strsplit(base, "_", fixed = TRUE)[[1]]
  if (length(parts) < 3) { warning("Skipping (unexpected filename): ", basename(fpath)); return(NULL) }
  tibble(filepath  = fpath,
         sample_id = parts[1],
         timepoint = parts[2],
         protein   = paste(parts[3:length(parts)], collapse = "_"))
}


# ------------------------------------------------------------------------------
# 4. Load XLSX - patient files only (UNCHANGED from original)
# ------------------------------------------------------------------------------
load_xlsx <- function(fpath, sample_id, timepoint, protein) {
  dat     <- readxl::read_xlsx(fpath)
  missing <- setdiff(c("Expression", "Cell_Name"), names(dat))
  if (length(missing) > 0)
    stop("Missing columns in ", basename(fpath), ": ", paste(missing, collapse = ", "))
  has_color <- "Color_Cell" %in% names(dat)
  dat %>%
    transmute(Expression = suppressWarnings(as.numeric(Expression)),
              Cell_Name  = as.character(Cell_Name),
              Color_Cell = if (has_color) as.character(Color_Cell) else NA_character_) %>%
    dplyr::filter(!is.na(Expression), !is.na(Cell_Name)) %>%
    dplyr::mutate(sample_id = sample_id, timepoint = timepoint, protein = protein)
}


# ------------------------------------------------------------------------------
# 5. Helpers (UNCHANGED)
# ------------------------------------------------------------------------------

# -- 5a. Van Elteren stratified Wilcoxon (strata = sample_id) -----------------
# Unchanged logic from the publication script: falls back to unstratified
# Wilcoxon when there is no within-patient overlap between the two timepoints.
safe_van_elteren <- function(df, tp_a, tp_b) {
  df_pair <- df %>%
    filter(timepoint %in% c(tp_a, tp_b)) %>%
    mutate(timepoint = factor(as.character(timepoint), levels = c(tp_a, tp_b)),
           sample_id = factor(sample_id)) %>%
    filter(is.finite(Expression))

  counts <- table(df_pair$timepoint)
  if (any(counts < 2) || nrow(df_pair) < 4)
    return(tibble(statistic = NA_real_, p = NA_real_, direction = NA_character_))

  strata_ok <- df_pair %>%
    group_by(sample_id) %>%
    summarise(n_levels = n_distinct(timepoint), .groups = "drop") %>%
    filter(n_levels == 2) %>% nrow()

  if (strata_ok == 0) {
    x <- df_pair$Expression[df_pair$timepoint == tp_a]
    y <- df_pair$Expression[df_pair$timepoint == tp_b]
    out <- tryCatch(wilcox.test(x, y, exact = FALSE), error = function(e) NULL)
    if (is.null(out)) return(tibble(statistic = NA_real_, p = NA_real_, direction = NA_character_))
    return(tibble(statistic = as.numeric(out$statistic), p = out$p.value,
                  direction = "unstratified"))
  }

  out <- tryCatch(
    coin::wilcox_test(Expression ~ timepoint | sample_id, data = df_pair,
                      distribution = "asymptotic", alternative = "two.sided"),
    error = function(e) NULL)

  if (is.null(out))
    return(tibble(statistic = NA_real_, p = NA_real_, direction = NA_character_))

  Z <- as.numeric(coin::statistic(out))
  p <- coin::pvalue(out)
  tibble(statistic = Z, p = as.numeric(p),
         direction = ifelse(Z < 0, paste0(tp_a, " < ", tp_b), paste0(tp_a, " > ", tp_b)))
}

# -- 5b. Significance label from a corrected p-value ---------------------------
sig_label <- function(p)
  dplyr::case_when(is.na(p) ~ "NA", p < 0.001 ~ "***",
                   p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

# -- 5c. Bonferroni genome-wide correction -------------------------------------
# p_adj = min(1, p_raw * N). Valid for any subset of an N-test family,
# regardless of the other N-1 tests' values.
bonferroni_correct <- function(p, N) {
  ifelse(is.na(p), NA_real_, pmin(1, p * N))
}

# -- 5d. Holm genome-wide correction (practitioner form) -----------------------
# Ranks the LOCAL m p-values ascending and applies denominator (N-rank+1),
# then step-down (cummax) to enforce monotonicity. See header caveat: this is
# the common practical shortcut, not a fully rigorous assumption-free
# extension of Holm (which would reduce to plain local Holm).
holm_genomewide_correct <- function(p, N) {
  out <- rep(NA_real_, length(p))
  valid <- which(!is.na(p))
  if (length(valid) == 0) return(out)
  pv  <- p[valid]
  m   <- length(pv)
  ord <- order(pv)
  denom <- N - seq_len(m) + 1
  adj_sorted <- pmin(1, pv[ord] * denom)
  adj_sorted <- cummax(adj_sorted)
  adj <- numeric(m)
  adj[ord] <- adj_sorted
  out[valid] <- adj
  out
}

# ==============================================================================
# 5e - 5l. EDF-SHIFT / WILCOXON HELPERS                          [NEW]
# ------------------------------------------------------------------------------
# All functions below are ADDITIONS. None of 5a-5d has been modified, so the
# existing Van Elteren outputs are bit-for-bit identical to previous runs.
# ==============================================================================

# -- 5e. Two-sided normal-tail p-value on the -log10 scale ---------------------
# WHY THIS EXISTS
#   coin::pvalue() and wilcox.test() return p on the ordinary double scale.
#   A double cannot represent anything below ~4.94e-324, so any test with
#   |Z| > 38.49 is silently rounded to EXACTLY 0. Working in logs removes the
#   floor completely: pnorm(..., log.p = TRUE) is computed by an asymptotic
#   expansion that stays accurate out to |Z| in the thousands.
neglog10_p_from_Z <- function(Z) {
  out <- rep(NA_real_, length(Z))
  ok  <- is.finite(Z)
  out[ok] <- -(log(2) + pnorm(-abs(Z[ok]), log.p = TRUE)) / log(10)
  out
}

# -- 5f. Render a p-value as text from its -log10 value (never underflows) -----
p_string_from_neglog10 <- function(nl) {
  vapply(nl, function(v) {
    if (!is.finite(v))  return(NA_character_)
    if (v <= 0)         return("1")
    if (v < 300)        return(formatC(10^(-v), format = "e", digits = 3))
    k    <- floor(v) + 1
    mant <- 10^(k - v)
    if (mant >= 10) { mant <- mant / 10; k <- k - 1 }
    paste0(formatC(mant, format = "f", digits = 3), "e-",
           format(k, scientific = FALSE))
  }, character(1))
}

# -- 5g. Bonferroni on the -log10 scale ----------------------------------------
# p_adj = min(1, p * N)   <=>   -log10(p_adj) = max(0, -log10(p) - log10(N))
bonferroni_neglog10 <- function(nl, N) {
  out <- rep(NA_real_, length(nl))
  ok  <- is.finite(nl)
  out[ok] <- pmax(0, nl[ok] - log10(N))
  out
}

# -- 5h. Holm genome-wide (practitioner form) on the -log10 scale --------------
# Identical arithmetic to holm_genomewide_correct(), carried in logs:
# ascending p == descending -log10(p); the cummax() step-down on p becomes a
# cummin() on -log10(p).
holm_gw_neglog10 <- function(nl, N) {
  out <- rep(NA_real_, length(nl))
  v   <- which(is.finite(nl))
  if (length(v) == 0) return(out)
  x   <- nl[v]
  m   <- length(x)
  ord <- order(x, decreasing = TRUE)          # ascending raw p
  adj <- pmax(0, x[ord] - log10(N - seq_len(m) + 1))
  adj <- cummin(adj)                          # step-down monotonicity
  res <- numeric(m)
  res[ord] <- adj
  out[v]   <- res
  out
}

# -- 5i. Significance labels from a corrected -log10 p-value -------------------
# 3-tier: matches the existing sig_label() convention exactly.
sig_label_neglog10 <- function(nl)
  dplyr::case_when(!is.finite(nl)   ~ "NA",
                   nl > 3           ~ "***",     # p_adj < 0.001
                   nl > 2           ~ "**",      # p_adj < 0.01
                   nl > log10(20)   ~ "*",       # p_adj < 0.05
                   TRUE             ~ "ns")      # p_adj >= 0.05

# 4-tier: adds **** for p_adj < 0.0001
sig_label4_neglog10 <- function(nl)
  dplyr::case_when(!is.finite(nl)   ~ "NA",
                   nl > 4           ~ "****",    # p_adj < 0.0001
                   nl > 3           ~ "***",     # p_adj < 0.001
                   nl > 2           ~ "**",      # p_adj < 0.01
                   nl > log10(20)   ~ "*",       # p_adj < 0.05
                   TRUE             ~ "ns")

# -- 5j. Mann-Whitney rank statistic with tie correction ----------------------
# Returns the EDF-shift functional
#     AUC = P(Y > X) + 0.5 * P(Y = X) = integral of F_X dF_Y
# which is EXACTLY the quantity a shift between two empirical distribution
# functions expresses, plus the tie-corrected normal-approximation Z.
# AUC = 0.5 means the two EDFs coincide in the stochastic-ordering sense.
mw_rank_stats <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- length(x); ny <- length(y)
  if (nx < 2L || ny < 2L)
    return(list(Z = NA_real_, AUC = NA_real_, U = NA_real_, n_x = nx, n_y = ny))

  if (!is.null(MAX_POOLED_N)) {
    if (nx > MAX_POOLED_N) { x <- sample(x, MAX_POOLED_N); nx <- MAX_POOLED_N }
    if (ny > MAX_POOLED_N) { y <- sample(y, MAX_POOLED_N); ny <- MAX_POOLED_N }
  }

  r   <- rank(c(x, y))
  R_y <- sum(r[(nx + 1L):(nx + ny)])
  U   <- R_y - ny * (ny + 1) / 2               # # of (x,y) pairs with y > x
  Ntot <- nx + ny
  tl  <- rle(sort.int(r, method = "quick"))$lengths
  tie <- sum(tl^3 - tl)
  var_U <- (nx * ny / 12) * ((Ntot + 1) - tie / (Ntot * (Ntot - 1)))
  Z <- if (is.finite(var_U) && var_U > 0) (U - nx * ny / 2) / sqrt(var_U) else NA_real_
  list(Z = Z, AUC = U / (nx * ny), U = U, n_x = nx, n_y = ny)
}

# -- 5k. AUC only (cheap; used inside the per-patient loop) -------------------
mw_auc <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- length(x); ny <- length(y)
  if (nx < 1L || ny < 1L) return(NA_real_)
  r <- rank(c(x, y))
  (sum(r[(nx + 1L):(nx + ny)]) - ny * (ny + 1) / 2) / (nx * ny)
}

# -- 5l. Full EDF-shift suite for one group and one timepoint pair ------------
# Computes, for a single data frame (one cell type, or all cells pooled) and
# one pair of timepoints:
#
#   DESCRIPTIVE  - EDF quantiles at each timepoint and their shifts
#   TEST 1       - pooled (unstratified) Wilcoxon rank-sum on the cells.
#                  Cell-level. Sensitive but PSEUDOREPLICATED: it treats every
#                  cell as independent, so its N is the cell count, not the
#                  patient count. Reported for completeness / comparability
#                  with the classic single-cell literature, NOT as the primary
#                  inference.
#   TEST 2       - patient-level paired Wilcoxon signed-rank on the per-patient
#                  AUC. For each patient present at BOTH timepoints, AUC_i is
#                  that patient's own EDF shift; the signed-rank test asks
#                  whether those shifts are consistently on one side of 0.5.
#                  The independent unit here is the PATIENT, so this is the
#                  conservative, publication-defensible statement about
#                  "does the curve shift".
edf_shift_suite <- function(df, tp_a, tp_b) {

  d <- df %>%
    dplyr::filter(as.character(timepoint) %in% c(tp_a, tp_b),
                  is.finite(Expression))

  is_a <- as.character(d$timepoint) == tp_a
  x    <- d$Expression[is_a]
  y    <- d$Expression[!is_a]

  qa <- if (length(x)) stats::quantile(x, EDF_QUANTILES, names = FALSE, na.rm = TRUE)
        else rep(NA_real_, length(EDF_QUANTILES))
  qb <- if (length(y)) stats::quantile(y, EDF_QUANTILES, names = FALSE, na.rm = TRUE)
        else rep(NA_real_, length(EDF_QUANTILES))

  # -- TEST 1: pooled (unstratified) Wilcoxon rank-sum ------------------------
  mw <- mw_rank_stats(x, y)

  # -- TEST 2: patient-level paired signed-rank on per-patient AUC -----------
  ids <- unique(as.character(d$sample_id))
  auc_i  <- rep(NA_real_, length(ids))
  dmed_i <- rep(NA_real_, length(ids))
  for (k in seq_along(ids)) {
    di  <- d[as.character(d$sample_id) == ids[k], ]
    ia  <- as.character(di$timepoint) == tp_a
    xi  <- di$Expression[ia]; yi <- di$Expression[!ia]
    if (length(xi) >= MIN_CELLS && length(yi) >= MIN_CELLS) {
      auc_i[k]  <- mw_auc(xi, yi)
      dmed_i[k] <- stats::median(yi) - stats::median(xi)
    }
  }
  keep   <- is.finite(auc_i)
  auc_i  <- auc_i[keep]; dmed_i <- dmed_i[keep]
  n_pair <- length(auc_i)

  pt_V <- NA_real_; pt_p <- NA_real_; pt_Z <- NA_real_
  if (n_pair >= 3L) {
    dev <- auc_i - 0.5
    ex  <- (n_pair < 50L) && !any(dev == 0) && !any(duplicated(abs(dev)))
    w   <- suppressWarnings(tryCatch(
      stats::wilcox.test(dev, alternative = "two.sided", exact = ex),
      error = function(e) NULL))
    if (!is.null(w)) {
      pt_V <- as.numeric(w$statistic)
      pt_p <- as.numeric(w$p.value)
      # Signed normal-equivalent Z, on the SAME axis/sign convention as VE:
      # negative <=> tp_a < tp_b <=> per-patient AUC above 0.5.
      pt_Z <- if (is.finite(pt_p) && pt_p > 0)
                -sign(stats::median(dev)) * stats::qnorm(1 - pt_p / 2)
              else NA_real_
    }
  }

  out <- tibble::tibble(
    n_cells_a = length(x),
    n_cells_b = length(y),
    # descriptive EDF shift
    AUC_pooled          = mw$AUC,
    rank_biserial_pooled = if (is.finite(mw$AUC)) 2 * mw$AUC - 1 else NA_real_,
    # pooled Wilcoxon (cell-level, pseudoreplicated).
    # SIGN CONVENTION: negated so that it matches coin's Van Elteren output,
    # i.e. Z < 0 <=> tp_a < tp_b <=> AUC > 0.5. All three tests then share one
    # axis and one reading of `direction`.
    WX_Z                = if (is.finite(mw$Z)) -mw$Z else NA_real_,
    # patient-level paired test
    n_patients_paired   = n_pair,
    AUC_patient_median  = if (n_pair > 0) stats::median(auc_i) else NA_real_,
    AUC_patient_q25     = if (n_pair > 0) stats::quantile(auc_i, .25, names = FALSE) else NA_real_,
    AUC_patient_q75     = if (n_pair > 0) stats::quantile(auc_i, .75, names = FALSE) else NA_real_,
    n_patients_shift_up = sum(auc_i > 0.5),
    delta_median_patient = if (n_pair > 0) stats::median(dmed_i) else NA_real_,
    PT_V                = pt_V,
    PT_p                = pt_p,
    PT_Z_equiv          = pt_Z
  )

  # attach EDF quantiles / shifts as explicit columns
  for (j in seq_along(EDF_QUANTILES)) {
    tag <- paste0("q", round(EDF_QUANTILES[j] * 100))
    out[[paste0(tag, "_", "a")]]     <- qa[j]
    out[[paste0(tag, "_", "b")]]     <- qb[j]
    out[[paste0("delta_", tag)]]     <- qb[j] - qa[j]
  }
  out
}


# ==============================================================================
# 6. Main Analysis Function (UNCHANGED from the last working version)
# ==============================================================================
run_ve_genomewide <- function(protein_name, df_regular_prot) {

  message("\n", strrep("=", 70))
  message("Van Elteren genome-wide correction: ", protein_name)
  message(strrep("=", 70))

  out_root <- file.path(data_dir, paste0("results_", protein_name))
  dir.create(out_root, showWarnings = FALSE)

  df_protein <- df_regular_prot

  # -- Timepoint factors (patients only) ----------------------------------
  tp_raw  <- unique(df_protein$timepoint)
  tp_lvls <- if (!is.null(TIME_LEVELS)) TIME_LEVELS
             else tp_raw[order(readr::parse_number(tp_raw))]

  if (length(tp_lvls) < 2) {
    message("  Skipping ", protein_name, " - fewer than 2 patient timepoints.")
    return(invisible(NULL))
  }

  # -- Cell-type filter and canonical order --------------------------------
  present_cts <- unique(as.character(df_protein$Cell_Name))
  ct_lvls     <- CT_ORDER[CT_ORDER %in% present_cts]

  df_protein <- df_protein %>%
    filter(Cell_Name %in% ct_lvls) %>%
    mutate(timepoint = factor(timepoint, levels = tp_lvls),
           Cell_Name = factor(Cell_Name, levels = ct_lvls))

  keep_ct <- df_protein %>%
    count(Cell_Name, name = "total_cells") %>%
    filter(total_cells >= MIN_TOTAL_CELLTYPE_CELLS) %>%
    pull(Cell_Name)

  df_protein <- df_protein %>% filter(Cell_Name %in% keep_ct)
  ct_lvls    <- CT_ORDER[CT_ORDER %in% as.character(keep_ct)]
  df_protein <- df_protein %>% mutate(Cell_Name = factor(Cell_Name, levels = ct_lvls))

  df_protein <- df_protein %>%
    group_by(Cell_Name, sample_id, timepoint) %>%
    filter(n() >= MIN_CELLS) %>%
    ungroup()

  if (length(ct_lvls) == 0) {
    message("  Skipping ", protein_name, " - no cell types pass filters.")
    return(invisible(NULL))
  }

  # NOTE: Van Elteren is inherently pairwise (each comparison stands alone,
  # e.g. "1 vs 2", "1 vs 3", "2 vs 3") -- unlike LME/QR there is no single
  # reference timepoint needed here.

  # -- Timepoint colours (fixed grey/green/red/blue scheme; patients only) --
  n_col <- length(tp_lvls)
  FIXED_TP <- c("#4daf4a", "#e41a1c", "#377eb8",
                 "#984ea3", "#ff7f00", "#a65628", "#f781bf", "#999999")
  ramp <- FIXED_TP[seq_len(min(n_col, length(FIXED_TP)))]
  if (n_col > length(FIXED_TP))
    ramp <- c(ramp, colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(
                      n_col - length(FIXED_TP)))
  tp_colours <- if (!is.null(TIME_COLOURS)) TIME_COLOURS else setNames(ramp, tp_lvls)

  # -- Cell-type colours ----------------------------------------------------
  ct_color_map <- df_protein %>%
    filter(!is.na(Color_Cell)) %>%
    distinct(Cell_Name, Color_Cell) %>%
    group_by(Cell_Name) %>% slice(1) %>% ungroup()

  if (nrow(ct_color_map) > 0 && all(ct_lvls %in% ct_color_map$Cell_Name)) {
    ct_colours <- setNames(ct_color_map$Color_Cell, ct_color_map$Cell_Name)[ct_lvls]
  } else {
    ct_colours <- setNames(
      colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(ct_lvls)), ct_lvls)
    if (nrow(ct_color_map) > 0) {
      known <- setNames(ct_color_map$Color_Cell, ct_color_map$Cell_Name)
      ct_colours[names(known)] <- known
    }
  }
  # (per-row axis-label colouring removed - ggplot2's vectorized element_text()
  # colour is unsupported and triggered warnings; cell-type identity is
  # already conveyed via point/tile colour and plot titles)

  # ==========================================================================
  # A. VAN ELTEREN - per cell type, all pairwise timepoint comparisons
  # ==========================================================================
  tp_pairs <- combn(tp_lvls, 2, simplify = FALSE)
  df_by_ct <- split(df_protein, df_protein$Cell_Name)

  n_jobs <- length(ct_lvls) * length(tp_pairs)
  message(sprintf("[VE] %d cell types x %d comparisons = %d tests...",
                  length(ct_lvls), length(tp_pairs), n_jobs))
  t0 <- proc.time()[["elapsed"]]
  done <- 0L

  results <- vector("list", n_jobs)
  idx <- 0L
  for (ct in ct_lvls) {
    df_ct <- df_by_ct[[ct]]
    for (pair in tp_pairs) {
      idx <- idx + 1L
      tp_a <- pair[1]; tp_b <- pair[2]
      ve <- safe_van_elteren(df_ct, tp_a, tp_b)
      n_a <- length(unique(df_ct$sample_id[df_ct$timepoint == tp_a]))
      n_b <- length(unique(df_ct$sample_id[df_ct$timepoint == tp_b]))
      results[[idx]] <- tibble(
        Cell_Name  = ct, comparison = paste0(tp_a, " vs ", tp_b),
        VE_Z = ve$statistic, VE_p = ve$p, direction = ve$direction,
        n_patients_a = n_a, n_patients_b = n_b)

      done <- done + 1L
      if (done %% 5L == 0L || done == n_jobs) {
        secs <- round(proc.time()[["elapsed"]] - t0, 1)
        cat(sprintf("\r  [VE] %d/%d tests  (%.1fs)          ", done, n_jobs, secs))
        flush.console()
      }
    }
  }
  cat("\n")
  ve_percelltype <- dplyr::bind_rows(results)

  # -- Genome-wide correction - per-cell-type file, own local ranking -------
  ve_percelltype <- ve_percelltype %>%
    mutate(
      VE_p_adj_bonf = bonferroni_correct(VE_p, GENOME_WIDE_N),
      VE_sig_bonf   = sig_label(VE_p_adj_bonf),
      VE_p_adj_holm = holm_genomewide_correct(VE_p, GENOME_WIDE_N),
      VE_sig_holm   = sig_label(VE_p_adj_holm)
    ) %>%
    select(Cell_Name, comparison, VE_Z, VE_p,
           VE_p_adj_bonf, VE_sig_bonf, VE_p_adj_holm, VE_sig_holm,
           direction, n_patients_a, n_patients_b)

  readr::write_csv(ve_percelltype,
    file.path(out_root, "VanElteren_stratifiedWilcoxon_perCellType.csv"))
  message("[VE] Per-cell-type CSV written: ",
          sum(ve_percelltype$VE_sig_bonf != "ns" & ve_percelltype$VE_sig_bonf != "NA"),
          "/", nrow(ve_percelltype), " significant under Bonferroni.")

  # ==========================================================================
  # B. VAN ELTEREN - ALL cell types pooled
  # ==========================================================================
  message("[VE] ALL pooled...")
  df_all_pool <- df_protein %>% mutate(Cell_Name = "ALL")

  ve_all_results <- purrr::map_dfr(tp_pairs, function(pair) {
    tp_a <- pair[1]; tp_b <- pair[2]
    ve <- safe_van_elteren(df_all_pool, tp_a, tp_b)
    n_a <- length(unique(df_all_pool$sample_id[df_all_pool$timepoint == tp_a]))
    n_b <- length(unique(df_all_pool$sample_id[df_all_pool$timepoint == tp_b]))
    tibble(Cell_Name = "ALL", comparison = paste0(tp_a, " vs ", tp_b),
           VE_Z = ve$statistic, VE_p = ve$p, direction = ve$direction,
           n_patients_a = n_a, n_patients_b = n_b)
  })

  ve_combined <- ve_all_results %>%
    mutate(
      VE_p_adj_bonf = bonferroni_correct(VE_p, GENOME_WIDE_N),
      VE_sig_bonf   = sig_label(VE_p_adj_bonf),
      VE_p_adj_holm = holm_genomewide_correct(VE_p, GENOME_WIDE_N),
      VE_sig_holm   = sig_label(VE_p_adj_holm)
    ) %>%
    select(Cell_Name, comparison, VE_Z, VE_p,
           VE_p_adj_bonf, VE_sig_bonf, VE_p_adj_holm, VE_sig_holm,
           direction, n_patients_a, n_patients_b)

  readr::write_csv(ve_combined, file.path(out_root, "VanElteren_ALL_combined.csv"))
  message("[VE] ALL-combined CSV written: ",
          sum(ve_combined$VE_sig_bonf != "ns" & ve_combined$VE_sig_bonf != "NA"),
          "/", nrow(ve_combined), " significant under Bonferroni.")


  # ==========================================================================
  # D. EDF-SHIFT / WILCOXON SUITE + SINGLE COMBINED OUTPUT FILE      [NEW]
  # --------------------------------------------------------------------------
  # Runs alongside (not instead of) the Van Elteren blocks above. Sections A
  # and B and their two CSVs are untouched. This block adds, for the SAME
  # rows (ALL pooled + every retained immune cell type x every timepoint
  # pair):
  #
  #   * descriptive EDF quantiles per timepoint and their shifts
  #   * TEST 1  pooled Wilcoxon rank-sum on cells   (cell-level, sensitive,
  #             pseudoreplicated - reported, not primary)
  #   * TEST 2  patient-level paired Wilcoxon signed-rank on per-patient AUC
  #             (patient-level, conservative - the defensible statement)
  #   * TEST 0  Van Elteren, carried over from block A/B but with its p-value
  #             recovered on the -log10 scale so it never underflows to 0
  #
  # Every one of the three test families is corrected to the SAME genome-wide
  # family size GENOME_WIDE_N, in parallel, by Bonferroni and by the
  # practitioner Holm form - both computed in logs.
  # ==========================================================================
  message("[EDF] Wilcoxon / EDF-shift suite...")
  t_edf <- proc.time()[["elapsed"]]

  df_all_pool_edf <- df_protein %>% mutate(Cell_Name = "ALL")

  edf_jobs <- c(
    list(list(level = "ALL_cells_pooled", ct = "ALL", data = df_all_pool_edf)),
    lapply(ct_lvls, function(ct)
      list(level = "individual_cell_type", ct = ct, data = df_by_ct[[ct]]))
  )

  n_edf <- length(edf_jobs) * length(tp_pairs)
  edf_res <- vector("list", n_edf)
  ii <- 0L
  for (job in edf_jobs) {
    for (pair in tp_pairs) {
      ii <- ii + 1L
      tp_a <- pair[1]; tp_b <- pair[2]
      dsub <- job$data
      suite <- if (is.null(dsub) || nrow(dsub) == 0)
                 edf_shift_suite(df_protein[0, ], tp_a, tp_b)
               else edf_shift_suite(dsub, tp_a, tp_b)
      edf_res[[ii]] <- dplyr::bind_cols(
        tibble(level      = job$level,
               Cell_Name  = job$ct,
               comparison = paste0(tp_a, " vs ", tp_b),
               tp_a       = tp_a,
               tp_b       = tp_b),
        suite)
      if (ii %% 5L == 0L || ii == n_edf) {
        cat(sprintf("\r  [EDF] %d/%d  (%.1fs)          ", ii, n_edf,
                    round(proc.time()[["elapsed"]] - t_edf, 1)))
        flush.console()
      }
    }
  }
  cat("\n")
  edf_tbl <- dplyr::bind_rows(edf_res)

  # -- Van Elteren rows, log-scale p recovered from Z ------------------------
  ve_master <- bind_rows(
    ve_combined    %>% mutate(level = "ALL_cells_pooled"),
    ve_percelltype %>% mutate(level = "individual_cell_type")
  ) %>%
    mutate(Cell_Name = as.character(Cell_Name)) %>%
    select(level, Cell_Name, comparison, direction,
           n_patients_a, n_patients_b,
           VE_Z, VE_p_raw_as_stored = VE_p)

  master <- ve_master %>%
    dplyr::left_join(edf_tbl, by = c("level", "Cell_Name", "comparison"))

  # ---- TEST 0: Van Elteren, log scale + genome-wide correction ------------
  master <- master %>%
    mutate(
      VE_neg_log10_p       = neglog10_p_from_Z(VE_Z),
      VE_p_exact           = p_string_from_neglog10(VE_neg_log10_p),
      VE_underflowed       = ifelse(is.finite(VE_Z) &
                                      abs(VE_Z) > Z_UNDERFLOW_DENORMAL,
                                    "YES", "no"),
      VE_neg_log10_p_bonf  = bonferroni_neglog10(VE_neg_log10_p, GENOME_WIDE_N),
      VE_p_adj_bonf_exact  = p_string_from_neglog10(VE_neg_log10_p_bonf),
      VE_sig_bonf          = sig_label_neglog10(VE_neg_log10_p_bonf),
      VE_sig_bonf_4tier    = sig_label4_neglog10(VE_neg_log10_p_bonf),
      VE_neg_log10_p_holm  = holm_gw_neglog10(VE_neg_log10_p, GENOME_WIDE_N),
      VE_p_adj_holm_exact  = p_string_from_neglog10(VE_neg_log10_p_holm),
      VE_sig_holm          = sig_label_neglog10(VE_neg_log10_p_holm),
      VE_sig_holm_4tier    = sig_label4_neglog10(VE_neg_log10_p_holm)
    )

  # ---- TEST 1: pooled Wilcoxon, log scale + genome-wide correction --------
  master <- master %>%
    mutate(
      WX_neg_log10_p       = neglog10_p_from_Z(WX_Z),
      WX_p_exact           = p_string_from_neglog10(WX_neg_log10_p),
      WX_underflowed       = ifelse(is.finite(WX_Z) &
                                      abs(WX_Z) > Z_UNDERFLOW_DENORMAL,
                                    "YES", "no"),
      WX_neg_log10_p_bonf  = bonferroni_neglog10(WX_neg_log10_p, GENOME_WIDE_N),
      WX_p_adj_bonf_exact  = p_string_from_neglog10(WX_neg_log10_p_bonf),
      WX_sig_bonf          = sig_label_neglog10(WX_neg_log10_p_bonf),
      WX_neg_log10_p_holm  = holm_gw_neglog10(WX_neg_log10_p, GENOME_WIDE_N),
      WX_p_adj_holm_exact  = p_string_from_neglog10(WX_neg_log10_p_holm),
      WX_sig_holm          = sig_label_neglog10(WX_neg_log10_p_holm),
      WX_direction         = dplyr::case_when(
        !is.finite(AUC_pooled) ~ NA_character_,
        AUC_pooled > 0.5       ~ paste0(tp_a, " < ", tp_b),
        AUC_pooled < 0.5       ~ paste0(tp_a, " > ", tp_b),
        TRUE                   ~ "no shift")
    )

  # ---- TEST 2: patient-level signed-rank + genome-wide correction ---------
  master <- master %>%
    mutate(
      PT_neg_log10_p       = ifelse(is.finite(PT_p) & PT_p > 0,
                                    -log10(PT_p), NA_real_),
      PT_p_exact           = p_string_from_neglog10(PT_neg_log10_p),
      PT_neg_log10_p_bonf  = bonferroni_neglog10(PT_neg_log10_p, GENOME_WIDE_N),
      PT_p_adj_bonf_exact  = p_string_from_neglog10(PT_neg_log10_p_bonf),
      PT_sig_bonf          = sig_label_neglog10(PT_neg_log10_p_bonf),
      PT_neg_log10_p_holm  = holm_gw_neglog10(PT_neg_log10_p, GENOME_WIDE_N),
      PT_p_adj_holm_exact  = p_string_from_neglog10(PT_neg_log10_p_holm),
      PT_sig_holm          = sig_label_neglog10(PT_neg_log10_p_holm),
      PT_direction         = dplyr::case_when(
        !is.finite(AUC_patient_median) ~ NA_character_,
        AUC_patient_median > 0.5       ~ paste0(tp_a, " < ", tp_b),
        AUC_patient_median < 0.5       ~ paste0(tp_a, " > ", tp_b),
        TRUE                           ~ "no shift"),
      # POWER FLOOR: with n paired patients the smallest two-sided p the exact
      # signed-rank test can EVER produce is 2 / 2^n. If that floor, multiplied
      # by GENOME_WIDE_N, still exceeds ALPHA, the patient-level test cannot
      # reach genome-wide significance for that row no matter how large the
      # biological effect is. Reporting it prevents reading such an "ns" as
      # evidence of no shift.
      PT_p_floor_exact     = ifelse(n_patients_paired >= 3L,
                                    2 / 2^n_patients_paired, NA_real_),
      PT_min_p_adj_bonf    = pmin(1, PT_p_floor_exact * GENOME_WIDE_N),
      PT_can_reach_gw_sig  = ifelse(is.na(PT_min_p_adj_bonf), "NA",
                                    ifelse(PT_min_p_adj_bonf < ALPHA,
                                           "yes", "no"))
    )

  # Minimum number of paired patients needed for the patient-level test to be
  # able to clear the genome-wide bar at all (exact signed-rank, two-sided).
  PT_N_REQUIRED <- ceiling(log2(2 * GENOME_WIDE_N / ALPHA))

  # ---- QC flags -----------------------------------------------------------
  master <- master %>%
    mutate(QC_flag = {
      f <- rep("OK", dplyr::n())
      add <- function(f, cond, msg)
        ifelse(cond & !is.na(cond),
               ifelse(f == "OK", msg, paste(f, msg, sep = "; ")), f)
      f <- add(f, is.na(VE_Z),            "VE not evaluable (insufficient strata)")
      f <- add(f, !is.na(VE_Z) & is.infinite(VE_Z),
               "VE degenerate: |Z| = Inf, zero conditional variance - DO NOT interpret")
      f <- add(f, VE_underflowed == "YES",
               "VE raw p underflows double (stored 0) - use -log10 columns")
      f <- add(f, WX_underflowed == "YES",
               "pooled-Wilcoxon raw p underflows double - use -log10 columns")
      f <- add(f, n_patients_paired < MIN_PAIRED_PATIENTS,
               "patient-level test underpowered (< MIN_PAIRED_PATIENTS pairs)")
      f <- add(f, PT_can_reach_gw_sig == "no",
               paste0("patient-level test CANNOT reach genome-wide significance ",
                      "with this many pairs (needs >= ", PT_N_REQUIRED,
                      ") - its 'ns' is uninformative"))
      f
    })

  # ---- Assemble the single combined file ----------------------------------
  q_cols <- unlist(lapply(EDF_QUANTILES, function(q) {
    tag <- paste0("q", round(q * 100)); c(paste0(tag, "_a"), paste0(tag, "_b"),
                                          paste0("delta_", tag))
  }))

  master_out <- master %>%
    mutate(gene_folder = basename(dirname(out_root)),
           protein     = protein_name,
           genome_wide_N = GENOME_WIDE_N,
           alpha         = ALPHA,
           Z_crit_genomewide = Z_CRIT) %>%
    select(
      gene_folder, protein, level, Cell_Name, comparison, tp_a, tp_b,
      n_patients_a, n_patients_b, n_patients_paired, n_cells_a, n_cells_b,
      dplyr::all_of(q_cols),
      AUC_pooled, rank_biserial_pooled,
      AUC_patient_median, AUC_patient_q25, AUC_patient_q75,
      n_patients_shift_up, delta_median_patient,
      # --- TEST 0: Van Elteren (PRIMARY) ---
      direction,
      VE_Z, VE_p_raw_as_stored, VE_underflowed, VE_p_exact, VE_neg_log10_p,
      VE_p_adj_bonf_exact, VE_neg_log10_p_bonf, VE_sig_bonf, VE_sig_bonf_4tier,
      VE_p_adj_holm_exact, VE_neg_log10_p_holm, VE_sig_holm, VE_sig_holm_4tier,
      # --- TEST 1: pooled Wilcoxon (cell-level) ---
      WX_direction, WX_Z, WX_underflowed, WX_p_exact, WX_neg_log10_p,
      WX_p_adj_bonf_exact, WX_neg_log10_p_bonf, WX_sig_bonf,
      WX_p_adj_holm_exact, WX_neg_log10_p_holm, WX_sig_holm,
      # --- TEST 2: patient-level signed-rank ---
      PT_direction, PT_V, PT_Z_equiv, PT_p, PT_p_exact, PT_neg_log10_p,
      PT_p_adj_bonf_exact, PT_neg_log10_p_bonf, PT_sig_bonf,
      PT_p_adj_holm_exact, PT_neg_log10_p_holm, PT_sig_holm,
      PT_p_floor_exact, PT_min_p_adj_bonf, PT_can_reach_gw_sig,
      genome_wide_N, alpha, Z_crit_genomewide,
      QC_flag
    ) %>%
    mutate(Cell_Name = factor(Cell_Name, levels = c("ALL", ct_lvls))) %>%
    arrange(Cell_Name, comparison) %>%
    mutate(Cell_Name = as.character(Cell_Name))

  master_path <- file.path(
    out_root, paste0(protein_name,
                     "_MASTER_EDFshift_VanElteren_Wilcoxon_GenomeWide.csv"))
  readr::write_csv(master_out, master_path)
  message(sprintf(
    "[EDF] MASTER CSV written (%.1fs): %s\n      genome-wide significant rows - VE: %d | pooled Wilcoxon: %d | patient-level: %d  (of %d)",
    round(proc.time()[["elapsed"]] - t_edf, 1), basename(master_path),
    sum(master_out$VE_sig_bonf %in% c("*", "**", "***")),
    sum(master_out$WX_sig_bonf %in% c("*", "**", "***")),
    sum(master_out$PT_sig_bonf %in% c("*", "**", "***")),
    nrow(master_out)))

  # ---- Significance legend, written next to the master file ---------------
  sig_legend <- tibble::tibble(
    symbol = c("ns", "*", "**", "***", "****", "NA_not_evaluable"),
    condition_on_corrected_p = c("p_adj >= 0.05", "p_adj < 0.05",
                                 "p_adj < 0.01", "p_adj < 0.001",
                                 "p_adj < 0.0001 (4-tier columns only)",
                                 "test not evaluable"),
    condition_on_neg_log10_p_adj = c("<= 1.30103", "> 1.30103", "> 2", "> 3",
                                     "> 4", "non-finite"),
    equivalent_two_sided_Z_before_correction = c(
      "-", sprintf("%.3f", qnorm(1 - 0.05   / GENOME_WIDE_N / 2)),
           sprintf("%.3f", qnorm(1 - 0.01   / GENOME_WIDE_N / 2)),
           sprintf("%.3f", qnorm(1 - 0.001  / GENOME_WIDE_N / 2)),
           sprintf("%.3f", qnorm(1 - 0.0001 / GENOME_WIDE_N / 2)), "-"),
    note = c(
      "Stars are always assigned on the genome-wide CORRECTED p-value.",
      paste0("Correction family size N = ", GENOME_WIDE_N,
             "; Bonferroni p_adj = min(1, p*N)."),
      "Holm columns use the practitioner genome-wide denominator (N - rank + 1).",
      "All p-values are additionally carried as -log10(p) so they never underflow.",
      paste0("A raw two-sided normal p underflows a double at |Z| > ",
             round(Z_UNDERFLOW_DENORMAL, 3),
             " and is then stored as exactly 0."),
      "VE = Van Elteren (primary); WX = pooled Wilcoxon (cell-level); PT = patient-level signed-rank.")
  )
  readr::write_csv(sig_legend, file.path(out_root, "Significance_definitions.csv"))
  # ==========================================================================
  # C. PLOTS
  # ==========================================================================
  pdf_path <- file.path(out_root, paste0(protein_name, "_VanElteren_GenomeWide_Analysis.pdf"))
  message("[PDF] Generating: ", basename(pdf_path))
  t_pdf <- proc.time()[["elapsed"]]
  grDevices::cairo_pdf(pdf_path, width = PDF_W, height = PDF_H, onefile = TRUE)
  on.exit({
    dev.off()
    message(sprintf("[PDF] Closed: %.1fs -> %s",
                    round(proc.time()[["elapsed"]] - t_pdf, 1), basename(pdf_path)))
  }, add = TRUE)

  plot_all <- bind_rows(ve_combined, ve_percelltype) %>%
    mutate(
      Cell_Name = factor(Cell_Name, levels = rev(c("ALL", ct_lvls))),
      sig_cat = case_when(
        is.na(VE_Z) ~ "NA",
        VE_sig_bonf != "ns" ~ "Significant (Bonferroni + Holm)",
        VE_sig_holm != "ns" ~ "Significant (Holm only)",
        TRUE ~ "Not significant"
      ),
      sig_cat = factor(sig_cat, levels = c("Significant (Bonferroni + Holm)",
                                           "Significant (Holm only)",
                                           "Not significant", "NA"))
    )

  n_sig_bonf <- sum(plot_all$VE_sig_bonf != "ns" & plot_all$VE_sig_bonf != "NA", na.rm = TRUE)
  n_sig_holm <- sum(plot_all$VE_sig_holm != "ns" & plot_all$VE_sig_holm != "NA", na.rm = TRUE)
  n_total    <- sum(!is.na(plot_all$VE_Z))

  # -- Plot 1: Forest plot of Z-scores, faceted by comparison ----------------
  p_forest <- ggplot(plot_all %>% filter(!is.na(VE_Z)),
                     aes(x = VE_Z, y = Cell_Name, colour = sig_cat)) +
    geom_vline(xintercept = c(-Z_CRIT, Z_CRIT), linetype = "dashed",
               colour = "firebrick", linewidth = 0.7) +
    geom_vline(xintercept = 0, linetype = "solid", colour = "grey70", linewidth = 0.4) +
    geom_point(size = 2.6) +
    scale_colour_manual(
      values = c("Significant (Bonferroni + Holm)" = "firebrick",
                "Significant (Holm only)"          = "#e6a817",
                "Not significant"                  = "grey55"),
      name = "Genome-wide significance") +
    facet_wrap(~ comparison, nrow = 1) +
    labs(
      title    = paste0(protein_name, "  |  Van Elteren Z-scores - Genome-Wide Threshold"),
      subtitle = sprintf(
        paste0("Dashed red lines: |Z| = %.2f  (Bonferroni, N = %s, alpha = %.2g)\n",
              "%d/%d tests significant (Bonferroni)  |  %d/%d significant (Holm, genome-wide form)"),
        Z_CRIT, scales::comma(GENOME_WIDE_N), ALPHA, n_sig_bonf, n_total, n_sig_holm, n_total),
      x = "Van Elteren Z statistic",
      y = "Cell type",
      caption = paste0("Strata = patient (sample_id); ALL = all cell types pooled. ",
                       "Holm uses the practitioner denominator (N - rank + 1); ",
                       "with N >> local test count it sits very close to Bonferroni.")
    ) +
    theme_classic(base_size = 11) +
    theme(axis.text.y   = element_text(size = 8, face = "bold", colour = "grey20"),
          axis.title    = element_text(face = "bold"),
          plot.title    = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(colour = "grey30", size = 8.5, lineheight = 1.3),
          plot.caption  = element_text(colour = "grey45", size = 7, hjust = 0),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text    = element_text(face = "bold"),
          legend.position = "bottom")
  print(p_forest)

  # -- Plot 2: Heatmaps - Bonferroni vs Holm, side by side --------------------
  make_sig_heat <- function(df, sig_col, padj_col, label) {
    d <- df %>%
      filter(!is.na(VE_Z)) %>%
      mutate(neg_log_p = pmin(-log10(.data[[padj_col]] + 1e-300), 10),
             is_sig    = .data[[sig_col]] != "ns")
    ggplot(d, aes(x = comparison, y = Cell_Name, fill = neg_log_p)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_tile(data = filter(d, is_sig), fill = NA, colour = "gold", linewidth = 1.1) +
      geom_text(aes(label = paste0(.data[[sig_col]], "\nZ=", signif(VE_Z, 3))),
                size = 2.4, colour = "white", fontface = "bold", lineheight = 0.9) +
      scale_fill_gradientn(
        colours = c("steelblue", "#6baed6", "#fdae6b", "tomato", "#a50f15"),
        values  = scales::rescale(c(0, 1.3, 2, 5, 10)),
        limits  = c(0, 10), na.value = "grey85",
        name    = expression(-log[10](p[adj]))) +
      scale_x_discrete(expand = expansion(add = 0.5)) +
      labs(title = label, x = "Comparison", y = "Cell type") +
      theme_classic(base_size = 10) +
      theme(axis.text.y = element_text(size = 7.5, face = "bold", colour = "grey20"),
            axis.text.x = element_text(face = "bold", angle = 20, hjust = 1, size = 8),
            axis.title  = element_text(face = "bold"),
            plot.title  = element_text(face = "bold", size = 11),
            panel.grid  = element_blank(),
            legend.position = "right")
  }

  ph_bonf <- make_sig_heat(plot_all, "VE_sig_bonf", "VE_p_adj_bonf",
                           paste0("Bonferroni (N=", scales::comma(GENOME_WIDE_N), ")"))
  ph_holm <- make_sig_heat(plot_all, "VE_sig_holm", "VE_p_adj_holm",
                           paste0("Holm, genome-wide form (N=", scales::comma(GENOME_WIDE_N), ")"))

  print((ph_bonf + ph_holm) +
    patchwork::plot_layout(ncol = 2, guides = "collect") +
    patchwork::plot_annotation(
      title    = paste0(protein_name, "  |  Genome-Wide Significance - Bonferroni vs Holm"),
      subtitle = paste0("Gold border = significant at alpha = ", ALPHA,
                        " under genome-wide correction  |  Z_crit = ", round(Z_CRIT, 2)),
      theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                       plot.subtitle = element_text(colour = "grey40", size = 9))) &
    theme(legend.position = "bottom"))


  # ==========================================================================
  # C2. EDF-SHIFT / WILCOXON PLOT PAGES                              [NEW]
  # Appended to the SAME PDF device opened in section C. Nothing in section C
  # above has been modified.
  # ==========================================================================
  mo <- master_out %>%
    mutate(Cell_Name = factor(Cell_Name, levels = rev(c("ALL", ct_lvls))))

  # -- Page 3: three tests side by side, genome-wide corrected --------------
  heat_long <- bind_rows(
    mo %>% transmute(Cell_Name, comparison,
                     test = "Van Elteren\n(stratified, primary)",
                     nl   = VE_neg_log10_p_bonf, sig = VE_sig_bonf,
                     stat = VE_Z),
    mo %>% transmute(Cell_Name, comparison,
                     test = "Pooled Wilcoxon\n(cell-level)",
                     nl   = WX_neg_log10_p_bonf, sig = WX_sig_bonf,
                     stat = WX_Z),
    mo %>% transmute(Cell_Name, comparison,
                     test = "Patient-level\nsigned-rank",
                     nl   = PT_neg_log10_p_bonf, sig = PT_sig_bonf,
                     stat = PT_Z_equiv)
  ) %>%
    mutate(test = factor(test, levels = c("Van Elteren\n(stratified, primary)",
                                          "Pooled Wilcoxon\n(cell-level)",
                                          "Patient-level\nsigned-rank")),
           nl_cap = pmin(nl, 10))

  p_heat3 <- ggplot(heat_long, aes(x = comparison, y = Cell_Name, fill = nl_cap)) +
    # width/height are set EXPLICITLY on both layers: geom_tile infers width
    # from resolution(x), and the "significant only" subset can be missing an
    # x level, which would otherwise stretch its outline across two columns.
    geom_tile(width = 1, height = 1, colour = "white", linewidth = 0.5) +
    geom_tile(data = filter(heat_long, sig %in% c("*", "**", "***")),
              width = 1, height = 1,
              fill = NA, colour = "gold", linewidth = 1.0) +
    geom_text(aes(label = ifelse(is.na(sig), "NA", sig)),
              size = 2.6, colour = "white", fontface = "bold") +
    facet_wrap(~ test, nrow = 1) +
    scale_fill_gradientn(
      colours  = c("steelblue", "#6baed6", "#fdae6b", "tomato", "#a50f15"),
      values   = scales::rescale(c(0, 1.3, 2, 5, 10)),
      limits   = c(0, 10), na.value = "grey85",
      name     = expression(-log[10](p[adj]))) +
    labs(
      title    = paste0(protein_name,
                        "  |  EDF-shift significance - three tests, genome-wide corrected"),
      subtitle = paste0(
        "Bonferroni, N = ", format(GENOME_WIDE_N, big.mark = ","),
        ".  ns: p_adj >= 0.05   *: < 0.05   **: < 0.01   ***: < 0.001.  ",
        "Gold border = genome-wide significant."),
      x = "Timepoint comparison", y = "Cell type",
      caption = paste0(
        "VE and pooled Wilcoxon treat each CELL as a unit, so their Z is inflated by cell count.\n",
        "The patient-level signed-rank treats each PATIENT as a unit: the conservative claim.")) +
    theme_classic(base_size = 10) +
    theme(axis.text.y = element_text(size = 7.5, face = "bold", colour = "grey20"),
          axis.text.x = element_text(face = "bold", angle = 20, hjust = 1, size = 8),
          axis.title  = element_text(face = "bold"),
          plot.title  = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(colour = "grey30", size = 8.5),
          plot.caption  = element_text(colour = "grey45", size = 7, hjust = 0),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text  = element_text(face = "bold", size = 8.5),
          panel.grid  = element_blank(),
          legend.position = "right")
  print(p_heat3)

  # -- Page 4: per-patient EDF shift (AUC) forest ---------------------------
  p_auc <- ggplot(mo %>% filter(is.finite(AUC_patient_median)),
                  aes(x = AUC_patient_median, y = Cell_Name,
                      colour = PT_sig_bonf)) +
    geom_vline(xintercept = 0.5, linetype = "solid", colour = "grey60",
               linewidth = 0.5) +
    geom_errorbarh(aes(xmin = AUC_patient_q25, xmax = AUC_patient_q75),
                   height = 0, linewidth = 0.7, alpha = 0.75) +
    geom_point(size = 2.6, stroke = 0.8) +
    geom_text(aes(label = paste0(PT_sig_bonf, "  (", n_patients_paired, "p)")),
              nudge_y = 0.32, size = 2.2, colour = "grey25", show.legend = FALSE) +
    facet_wrap(~ comparison, nrow = 1) +
    scale_colour_manual(
      values = c("***" = "firebrick", "**" = "#e6550d", "*" = "#e6a817",
                 "ns" = "grey55", "NA" = "grey80"),
      name = "Patient-level, genome-wide corrected") +
    labs(
      title    = paste0(protein_name,
                        "  |  Per-patient EDF shift  (AUC = P(cell at later TP > cell at earlier TP))"),
      subtitle = paste0(
        "Point = median across patients, bar = IQR. AUC = 0.5 means the two EDFs coincide. ",
        "Stars from Wilcoxon signed-rank on the per-patient AUC, Bonferroni N = ",
        format(GENOME_WIDE_N, big.mark = ","), "."),
      x = "Per-patient AUC (EDF shift)", y = "Cell type",
      caption = paste0(
        "Label: genome-wide star and number of patients with both timepoints.\n",
        "Exact signed-rank floor is 2/2^n, so at least ",
        ceiling(log2(2 * GENOME_WIDE_N / ALPHA)),
        " paired patients are needed to clear the genome-wide bar at all.")) +
    theme_classic(base_size = 10) +
    theme(axis.text.y = element_text(size = 7.5, face = "bold", colour = "grey20"),
          axis.title  = element_text(face = "bold"),
          plot.title  = element_text(face = "bold", size = 11.5),
          plot.subtitle = element_text(colour = "grey30", size = 8.5),
          plot.caption  = element_text(colour = "grey45", size = 7, hjust = 0),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text  = element_text(face = "bold"),
          legend.position = "bottom")
  print(p_auc)

  # -- Page 5: methods / significance definition page -----------------------
  legend_txt <- paste(
    "SIGNIFICANCE DEFINITION AND MULTIPLE-TESTING CORRECTION",
    "",
    paste0("Genome-wide family size N = ", format(GENOME_WIDE_N, big.mark = ","),
           "     alpha = ", ALPHA,
           "     two-sided |Z| threshold = ", sprintf("%.3f", Z_CRIT)),
    "",
    "Stars are assigned on the CORRECTED p-value, never on the raw p-value:",
    "     ns    p_adj >= 0.05",
    "     *     p_adj <  0.05        (|Z| > 4.874 before correction)",
    "     **    p_adj <  0.01        (|Z| > 5.182)",
    "     ***   p_adj <  0.001       (|Z| > 5.596)",
    "     ****  p_adj <  0.0001      (|Z| > 5.983)  - 4-tier columns only",
    "     NA    test not evaluable",
    "",
    "Two corrections are reported in parallel, both with family size N:",
    "     Bonferroni   p_adj = min(1, p_raw * N)",
    "     Holm         practitioner genome-wide form, denominator (N - rank + 1)",
    "",
    "THREE TESTS OF THE SAME EDF SHIFT",
    "     VE   Van Elteren stratified Wilcoxon, strata = patient. PRIMARY.",
    "     WX   Pooled Wilcoxon rank-sum on cells, unstratified. Cell-level;",
    "          pseudoreplicated, reported for comparability only.",
    "     PT   Wilcoxon signed-rank on the per-patient AUC. Patient-level;",
    "          the conservative, reproducibility-based statement.",
    "",
    "WHY RAW p CAN PRINT AS 0",
    paste0("     A double cannot hold a value below ~4.94e-324. The two-sided",
           " normal tail"),
    paste0("     reaches that floor at |Z| > ",
           sprintf("%.3f", Z_UNDERFLOW_DENORMAL),
           ", so any larger |Z| is stored as exactly 0."),
    "     Every p-value in the MASTER csv is therefore also carried as",
    "     -log10(p), computed from Z with pnorm(log.p = TRUE), which does not",
    "     underflow. The columns *_p_exact give the same value as text.",
    "",
    "POWER FLOOR OF THE PATIENT-LEVEL TEST",
    "     With n paired patients the exact two-sided signed-rank test cannot",
    "     produce a p below 2 / 2^n. Genome-wide significance therefore needs",
    paste0("     at least n = ", ceiling(log2(2 * GENOME_WIDE_N / ALPHA)),
           " paired patients. Below that, 'ns' means 'cannot be"),
    "     shown', not 'no shift' - see column PT_can_reach_gw_sig.",
    sep = "\n")

  p_txt <- ggplot() +
    annotate("text", x = 0, y = 1, label = legend_txt, hjust = 0, vjust = 1,
             size = 3.1, family = "mono", lineheight = 1.25) +
    xlim(0, 1) + ylim(0, 1) +
    labs(title = paste0(protein_name, "  |  Methods & significance definitions")) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 13,
                                    margin = margin(b = 8)),
          plot.margin = margin(18, 18, 18, 18))
  print(p_txt)
  message("[VE] Analysis complete for: ", protein_name)
}


# ==============================================================================
# 7. Batch driver - runs the ORIGINAL single-folder pipeline once per gene
# ==============================================================================
# For each gene subfolder: discover files, parse filenames, load XLSX, split
# by protein, and call run_ve_genomewide() -- exactly the same sequence as
# the original single-folder script's sections 3, 4, and 7 combined. The only
# change is that `data_dir` (which run_ve_genomewide uses to build its output
# path) is pointed at Results/{gene_folder_name}/ for each iteration.
t_batch <- proc.time()[["elapsed"]]
n_genes     <- length(gene_dirs)
n_processed <- 0L
n_skipped   <- 0L

for (gi in seq_along(gene_dirs)) {
  gene_dir  <- gene_dirs[gi]
  gene_name <- gene_names[gi]

  cat(sprintf("\n[%d/%d] Gene folder: %s\n", gi, n_genes, gene_name))

  # -- File discovery (identical logic to the original script) --------------
  all_files <- list.files(gene_dir, pattern = "\\.xlsx$",
                          full.names = TRUE, ignore.case = TRUE)
  if (length(all_files) == 0) {
    message("  No XLSX files found -- skipping.")
    n_skipped <- n_skipped + 1L
    next
  }

  patient_files <- all_files[!grepl("[\\/]ctrl[_-]", all_files, ignore.case = TRUE) &
                               !grepl("^ctrl[_-]",  basename(all_files), ignore.case = TRUE)]
  if (length(patient_files) == 0) {
    message("  No patient XLSX files found after excluding ctrl_* -- skipping.")
    n_skipped <- n_skipped + 1L
    next
  }
  message(sprintf("  Found %d patient files  (%d ctrl files excluded).",
                  length(patient_files), length(all_files) - length(patient_files)))

  regular_meta <- purrr::map_dfr(patient_files, parse_patient_file)
  if (nrow(regular_meta) == 0) {
    message("  No valid files after filename parsing -- skipping.")
    n_skipped <- n_skipped + 1L
    next
  }
  message("  Proteins detected: ", paste(unique(regular_meta$protein), collapse = ", "))

  # -- Load XLSX (identical logic to the original script) --------------------
  message("  Loading patient files...")
  df_regular <- purrr::pmap_dfr(
    regular_meta,
    function(filepath, sample_id, timepoint, protein) {
      message("    ", basename(filepath))
      load_xlsx(filepath, sample_id, timepoint, protein)
    })
  message(sprintf("  Loaded %s cells from %d files.",
                  scales::comma(nrow(df_regular)), nrow(regular_meta)))

  # -- Output location for this gene: Results/{gene_folder_name}/ -----------
  # run_ve_genomewide() reads this `data_dir` global to build its out_root
  # (file.path(data_dir, paste0("results_", protein_name))), unchanged.
  data_dir <- file.path(results_root, gene_name)
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

  # -- Run for each protein found in this gene's folder (identical logic) ---
  proteins_list <- split(df_regular, df_regular$protein)
  tryCatch({
    purrr::walk(names(proteins_list),
                function(prot) run_ve_genomewide(prot, proteins_list[[prot]]))
    n_processed <- n_processed + 1L
  }, error = function(e) {
    message("  ERROR processing ", gene_name, ": ", conditionMessage(e))
  })
}

elapsed_batch <- round(proc.time()[["elapsed"]] - t_batch, 1)
message(sprintf(
  "\n=== BATCH COMPLETE: %d/%d gene folders processed (%d skipped)  %.1fs total  (%.1fs/gene avg) ===",
  n_processed, n_genes, n_skipped, elapsed_batch, elapsed_batch / max(n_genes, 1)))


# ------------------------------------------------------------------------------
# 7b. BATCH-LEVEL MASTER FILE                                          [NEW]
# ------------------------------------------------------------------------------
# Pure outer-loop addition: concatenates every per-gene MASTER csv produced
# above into a single table covering all genes, all cell types and ALL-pooled.
# No analysis is repeated and no core function is involved.
master_files <- list.files(results_root,
                           pattern = "_MASTER_EDFshift_VanElteren_Wilcoxon_GenomeWide\\.csv$",
                           full.names = TRUE, recursive = TRUE)

if (length(master_files) > 0) {
  message(sprintf("[MASTER] Concatenating %d per-gene master files...",
                  length(master_files)))
  all_master <- purrr::map_dfr(master_files, function(f)
    suppressMessages(readr::read_csv(f, show_col_types = FALSE,
                                     progress = FALSE)))
  out_all <- file.path(results_root,
                       "MASTER_ALL_GENES_EDFshift_VanElteren_Wilcoxon_GenomeWide.csv")
  readr::write_csv(all_master, out_all)
  message(sprintf("[MASTER] %s rows -> %s", nrow(all_master), basename(out_all)))
} else {
  message("[MASTER] No per-gene master files found to concatenate.")
}

sink(file.path(results_root, "session_info_VE_GenomeWide.txt"))
sessionInfo()
sink()
message("Results written to: ", results_root)
message("=== VAN ELTEREN GENOME-WIDE CORRECTION COMPLETE ===")

