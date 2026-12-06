# ==============================================================================
# Quantile Regression Analysis — Q90, Q95 and Q98 (patient samples only)
# Single-cell protein expression — patient samples only (controls excluded)
# ==============================================================================
#
# DATA SELECTION & PROCESSING
#   Identical to expression_analysis_publication_v2.R:
#   same file parsing, CT_ORDER filter, MIN_CELLS / MIN_TOTAL_CELLTYPE_CELLS,
#   canonical cell-type order, colour scheme.
#   Control samples (ctrl_*.xlsx) are EXCLUDED from all calculations.
#
# QUANTILE STRATEGY
#   Q90, Q95 and Q98 are ALWAYS computed independently for every cell type
#   and for ALL cells pooled.  No cascade, no fallback.
#   Every plot label, axis title, subtitle, and caption explicitly names
#   Q90, Q95 or Q98.
#
# OUTPUT (per protein, in results_{protein}/)
#   {protein}_QR_Q90_Coefficients.csv
#   {protein}_QR_Q95_Coefficients.csv
#   {protein}_QR_Q98_Coefficients.csv
#   {protein}_QR_Q90_Q95_Q98_QuantileValues.csv
#   {protein}_QR_PatientLevel_QuantileShift.csv          [NEW]
#   {protein}_QR_Q90_Analysis.pdf
#   {protein}_QR_Q95_Q98_Analysis.pdf
#
# UNDERFLOW-SAFE p-VALUES (new; no other statistical change)             [NEW]
#   p_value = 2*pnorm(-|estimate/std_error|) is stored as EXACTLY 0 once
#   |z| > 38.485, because that is where the two-sided normal tail drops below
#   the smallest representable double (~4.94e-324). With se = "iid" on
#   millions of pooled cells the ALL-pooled fits reach that routinely, and the
#   BH-adjusted value then also printed as 0.
#   Every p-value is now ALSO carried as -log10(p), recovered from the z
#   statistic via pnorm(log.p = TRUE), and the BH step-up is performed in logs.
#   New columns: z_stat, neg_log10_p, p_value_exact, underflowed,
#   neg_log10_p_adj, p_adj_exact, neg_log10_p_adj_terms_only,
#   p_adj_terms_only_exact. The original p_value / p_adj / sig columns keep
#   their previous meaning and family definition. BH stays LOCAL - no
#   genome-wide correction is applied anywhere in this script.
#
#
# READING THE OUTPUT BACK IN
#   The *_exact columns are TEXT (e.g. "1.893e-13407"). If they are re-parsed
#   as numeric they underflow to 0 again, and Excel does the same. The
#   authoritative machine-readable values are the neg_log10_* columns.
#     read_csv(f, col_types = cols(.default = col_guess(),
#                                  p_value_exact = col_character(),
#                                  p_adj_exact   = col_character(),
#                                  p_adj_terms_only_exact = col_character()))
# PATIENT-LEVEL QUANTILE SHIFT (new)                                    [NEW]
#   rq() pools all cells with no random effect and no cluster-robust SE, so
#   its n is the cell count and its p-values are pseudoreplicated. Added
#   alongside: for each patient with both timepoints, the paired difference
#   of that patient's own empirical Qtau, tested with a Wilcoxon signed-rank
#   test (independent unit = patient). One new page per PDF.
#
# PLOTS
#   {protein}_QR_Q90_Analysis.pdf
#     p1  : Q90 trajectory — ALL cells pooled
#     p2  : Q90 regression coefficients — ALL cells pooled
#     p3  : Q90 spaghetti overlay — all cell types
#     p4  : Q90 Q-value heatmap — cell type x timepoint
#     p5  : Q90 coefficient significance heatmap
#     p6+ : Per cell type: Q90 trajectory + forest (side-by-side)
#
#   {protein}_QR_Q95_Q98_Analysis.pdf
#     p1  : Q95 + Q98 trajectories — ALL cells pooled (side-by-side)
#     p2  : Q95 + Q98 coefficients — ALL cells pooled (side-by-side)
#     p3  : Q95 + Q98 spaghetti (side-by-side)
#     p4  : Q95 + Q98 Q-value heatmaps (side-by-side)
#     p5  : Q95 + Q98 significance heatmaps (side-by-side)
#     p6+ : Per cell type: Q95+Q98 traj (side-by-side), Q95+Q98 forest (side-by-side)
#
# BATCH PROCESSING (added as an outer wrapper only -- nothing above changed)
#   The script now asks for a BATCH folder that contains one SUBFOLDER per
#   gene. For each subfolder, the ORIGINAL file-discovery / loading / QR /
#   plotting pipeline described above runs completely unchanged, exactly as
#   it did for a single folder before. The only difference is where results
#   are written: each gene's output goes to
#     {batch_dir}/Results/{gene_folder_name}/results_{protein_name}/
#   where {protein_name} is still the protein parsed from the XLSX filenames
#   (unchanged logic). If your files are named consistently with their gene
#   folder, results_{protein_name} and {gene_folder_name} will normally
#   match or closely correspond.
#
# ==============================================================================

rm(list = ls())

# ------------------------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------------------------
required_pkgs <- c(
  "ggplot2", "dplyr", "readr", "readxl",
  "purrr", "scales", "RColorBrewer", "quantreg", "ggrepel", "patchwork",
  "future", "furrr"   # parallel execution
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

LOG_TRANSFORM            <- FALSE
MIN_CELLS                <- 10
MIN_TOTAL_CELLTYPE_CELLS <- 20
TIME_LEVELS  <- NULL
TIME_COLOURS <- NULL

# All three quantile levels always computed independently — no cascade
TAU_Q90 <- 0.90
TAU_Q95 <- 0.95
TAU_Q98 <- 0.98

# Subsampling for individual cell-type fits (per-cell-type groups are smaller).
# Set high — only triggers if a single cell-type group exceeds this many cells.
# ALL-pooled fits always use ALL rows with no subsampling.
MAX_QR_N <- 5000000L

# Parallelism — number of CPU cores to use for the QR fitting loop.
# NULL = auto-detect (uses all available cores minus 1).
# Set to 1 to disable parallelism (serial fallback).
N_CORES <- NULL

# Page size — A4 landscape
PDF_W <- 11.69
PDF_H <-  8.27

# Canonical cell-type order — only these are analysed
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
# 3. File discovery helper — patient files only (UNCHANGED logic)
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
# 4. Load XLSX — patient files only (UNCHANGED)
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
# 5. Helpers
# ------------------------------------------------------------------------------

# Fit a single quantile regression at the specified tau.
# allow_subsample = FALSE forces use of ALL rows (used for ALL-pooled fits).
safe_qr_single <- function(df_ct, tau, allow_subsample = TRUE) {
  df_ct <- df_ct %>%
    filter(is.finite(Expression)) %>%
    mutate(timepoint = factor(as.character(timepoint)))

  if (nrow(df_ct) < 10 || n_distinct(df_ct$timepoint) < 2)
    return(list(fit = NULL, tau = tau, subsampled = FALSE))

  subsampled <- allow_subsample && (nrow(df_ct) > MAX_QR_N)
  if (subsampled) {
    set.seed(42L)
    prop  <- MAX_QR_N / nrow(df_ct)
    df_ct <- df_ct[
      unlist(lapply(split(seq_len(nrow(df_ct)), df_ct$timepoint),
                    function(idx) sample(idx, max(1L, round(length(idx) * prop))))), ]
    message(sprintf("    [QR Q%d] subsampled to %d rows", round(tau * 100), nrow(df_ct)))
  }

  fit <- tryCatch(
    suppressWarnings(quantreg::rq(Expression ~ timepoint, tau = tau,
                                   data = df_ct, method = "fn")),
    error = function(e)
      tryCatch(
        suppressWarnings(quantreg::rq(Expression ~ timepoint, tau = tau,
                                       data = df_ct, method = "br")),
        error = function(e2) NULL))

  list(fit = fit, tau = tau, subsampled = subsampled)
}



# ------------------------------------------------------------------------------
# 5-bis. UNDERFLOW-SAFE p-VALUE HELPERS                              [NEW]
# ------------------------------------------------------------------------------
# WHY THIS EXISTS
#   p_value is computed as 2 * pnorm(-|estimate / std_error|). A double cannot
#   represent anything below ~4.94e-324, so the two-sided normal tail is stored
#   as EXACTLY 0 once |z| > 38.485. With se = "iid" on millions of pooled cells
#   the ALL-pooled fits reach that routinely, and the BH adjustment then also
#   returns 0 - which prints as "0", not as a real value.
#
#   Fix: carry every p-value on the -log10 scale, where no underflow occurs.
#   pnorm(..., log.p = TRUE) uses an asymptotic expansion that stays accurate
#   for |z| in the thousands. The BH step-up is done in logs too, so the
#   adjusted values are exact. The original p_value / p_adj columns are kept
#   unchanged for backward compatibility; the *_exact and neg_log10_* columns
#   carry the real numbers.
#
#   NOTE: no genome-wide correction is applied in this script. BH stays local,
#   exactly as before - only its arithmetic is made underflow-safe.
# ------------------------------------------------------------------------------

# Two-sided normal tail on the -log10 scale, from a z statistic
neglog10_p_from_Z <- function(Z) {
  out <- rep(NA_real_, length(Z))
  ok  <- is.finite(Z)
  out[ok] <- -(log(2) + pnorm(-abs(Z[ok]), log.p = TRUE)) / log(10)
  out
}

# Render a p-value as text from its -log10 value (never underflows)
p_string_from_neglog10 <- function(nl) {
  vapply(nl, function(v) {
    if (!is.finite(v)) return(NA_character_)
    if (v <= 0)        return("1")
    if (v < 300)       return(formatC(10^(-v), format = "e", digits = 3))
    k <- floor(v) + 1; mant <- 10^(k - v)
    if (mant >= 10) { mant <- mant / 10; k <- k - 1 }
    paste0(formatC(mant, format = "f", digits = 3), "e-",
           format(k, scientific = FALSE))
  }, character(1))
}

# Benjamini-Hochberg step-up carried on the -log10 scale.
#   Ordinary BH:  p_adj_(i) = min over k >= i of ( m/k * p_(k) ), capped at 1.
#   In logs:      nl_adj_(i) = max over k >= i of ( nl_(k) + log10(k/m) ),
#                 floored at 0.  Identical result, no underflow.
bh_neglog10 <- function(nl) {
  out <- rep(NA_real_, length(nl))
  v   <- which(is.finite(nl))
  if (length(v) == 0) return(out)
  x   <- nl[v]
  m   <- length(x)
  ord <- order(x, decreasing = TRUE)          # ascending raw p
  adj <- x[ord] + log10(seq_len(m) / m)
  adj <- rev(cummax(rev(adj)))                # min over k >= i on the p scale
  adj <- pmax(0, adj)
  res <- numeric(m); res[ord] <- adj
  out[v] <- res
  out
}

# Significance label from an adjusted p on the -log10 scale.
# Thresholds are identical to the original case_when():
#   ns  p_adj >= 0.05 | *  < 0.05 | **  < 0.01 | *** < 0.001
sig_label_neglog10 <- function(nl)
  dplyr::case_when(!is.finite(nl) ~ "NA",
                   nl > 3         ~ "***",
                   nl > 2         ~ "**",
                   nl > log10(20) ~ "*",
                   TRUE           ~ "ns")


# Extract coefficients, SE, 95% CI, p-value, BH-adjusted p, significance.
# se_method: "nid" (Huber sandwich, default, good for small n per cell type)
#            "iid" (i.i.d. assumption, O(n), used for ALL-pooled large fits)
extract_qr_coefs <- function(qr, cell_name, tau_label, se_method = "nid") {
  if (is.null(qr$fit)) return(NULL)

  s <- tryCatch(
    suppressWarnings(summary(qr$fit, se = se_method)),
    error = function(e)
      tryCatch(suppressWarnings(summary(qr$fit, se = "rank")),
               error = function(e2) NULL))
  if (is.null(s)) return(NULL)

  cd <- as.data.frame(s$coefficients)
  names(cd) <- make.names(names(cd))
  cd$term <- rownames(cd)

  est_col <- if ("Value"     %in% names(cd)) "Value"
             else if ("Estimate" %in% names(cd)) "Estimate"
             else names(cd)[1]
  se_col  <- if ("Std..Error" %in% names(cd)) "Std..Error"
             else if ("Std.Error"  %in% names(cd)) "Std.Error"
             else NA_character_

  out <- tibble(
    Cell_Name  = cell_name,
    quantile   = tau_label,          # explicit: "Q95" or "Q98"
    tau        = qr$tau,
    subsampled = isTRUE(qr$subsampled),
    term       = cd$term,
    estimate   = cd[[est_col]]
  )

  if (!is.na(se_col)) {
    out$std_error <- cd[[se_col]]
    out$lower     <- out$estimate - 1.96 * out$std_error
    out$upper     <- out$estimate + 1.96 * out$std_error
    out$z_stat    <- out$estimate / out$std_error

    # -- raw p, on the double scale (kept for backward compatibility; may be 0)
    out$p_value   <- 2 * pnorm(-abs(out$z_stat))
    # -- raw p, underflow-safe
    out$neg_log10_p   <- neglog10_p_from_Z(out$z_stat)
    out$p_value_exact <- p_string_from_neglog10(out$neg_log10_p)
    out$underflowed   <- ifelse(is.finite(out$z_stat) &
                                  abs(out$z_stat) > 38.4854, "YES", "no")

    # -- BH over the SAME local family as before (this fit's coefficient
    #    table, intercept included) - unchanged definition, exact arithmetic
    out$p_adj             <- p.adjust(out$p_value, method = "BH")
    out$neg_log10_p_adj   <- bh_neglog10(out$neg_log10_p)
    out$p_adj_exact       <- p_string_from_neglog10(out$neg_log10_p_adj)

    # -- BH over the timepoint terms only, excluding (Intercept).
    #    The intercept is never a hypothesis of interest and only inflates the
    #    family; supplied as an extra column so the original p_adj is untouched.
    is_int <- grepl("Intercept", out$term, ignore.case = TRUE)
    nl_ti  <- out$neg_log10_p
    nl_ti[is_int] <- NA_real_
    out$neg_log10_p_adj_terms_only <- bh_neglog10(nl_ti)
    out$p_adj_terms_only_exact <-
      p_string_from_neglog10(out$neg_log10_p_adj_terms_only)

    # -- stars now read off the underflow-safe adjusted value
    out$sig <- sig_label_neglog10(out$neg_log10_p_adj)
  } else {
    out$std_error <- NA_real_; out$lower <- NA_real_; out$upper <- NA_real_
    out$z_stat    <- NA_real_
    out$p_value   <- NA_real_; out$p_adj <- NA_real_; out$sig   <- NA_character_
    out$neg_log10_p <- NA_real_; out$p_value_exact <- NA_character_
    out$underflowed <- NA_character_
    out$neg_log10_p_adj <- NA_real_; out$p_adj_exact <- NA_character_
    out$neg_log10_p_adj_terms_only <- NA_real_
    out$p_adj_terms_only_exact <- NA_character_
  }
  out
}


# Empirical quantile value per timepoint
compute_q_trajectory <- function(df, tau, cell_name, tau_label) {
  df %>%
    filter(is.finite(Expression)) %>%
    group_by(timepoint) %>%
    summarise(n       = n(),
              q_value = quantile(Expression, tau, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(Cell_Name = cell_name, quantile = tau_label, tau = tau)
}


# Publication theme
pub_theme <- function(base_size = 12)
  theme_classic(base_size = base_size) +
  theme(plot.title      = element_text(face = "bold", size = base_size + 1),
        plot.subtitle   = element_text(colour = "grey40", size = base_size - 2,
                                       lineheight = 1.35),
        axis.title      = element_text(face = "bold"),
        axis.line       = element_line(linewidth = 0.5),
        axis.ticks      = element_line(linewidth = 0.4),
        legend.title    = element_text(face = "bold", size = base_size - 2),
        plot.caption    = element_text(colour = "grey45", size = 7.5,
                                       hjust = 0, lineheight = 1.3),
        plot.margin     = margin(8, 12, 4, 8))


# ==============================================================================
# 6. Plot helpers — each explicitly named Q95 or Q98 in every label
# ==============================================================================

# Q-value trajectory (ALL pooled or single cell type)
plot_q_trajectory <- function(traj_df, tau_label, title_str, subtitle_str,
                               tp_colours, ct_col = "grey25", expr_label,
                               base_size = 12) {
  ggplot(traj_df, aes(x = timepoint, y = q_value, group = 1)) +
    geom_area(fill = ct_col, alpha = 0.13) +
    geom_line(colour = ct_col, linewidth = 1.3) +
    geom_point(aes(fill = timepoint), shape = 21, size = 5.5,
               colour = "white", stroke = 0.8) +
    geom_label(aes(label = signif(q_value, 4)),
               vjust = -1.05, size = 3.6, label.size = 0.25,
               fontface = "bold", colour = ct_col) +
    scale_fill_manual(values = tp_colours, name = "Timepoint") +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.30))) +
    labs(title    = title_str,
         subtitle = subtitle_str,
         x        = "Timepoint",
         y        = paste0(tau_label, " of ", expr_label),   # explicit Q95 / Q98
         caption  = paste0(tau_label,
                           " quantile regression: Expression ~ timepoint  |  ",
                           "Frisch-Newton solver (method = fn)")) +
    pub_theme(base_size = base_size)
}


# Forest plot of QR coefficients
plot_q_forest <- function(coef_df, tau_label, ref_tp, title_str, subtitle_str,
                           tp_colours, ct_col = "#e41a1c", expr_label,
                           subsampled = FALSE, traj_df = NULL, base_size = 12) {

  df <- coef_df %>%
    filter(!grepl("Intercept", term, ignore.case = TRUE), !is.na(lower)) %>%
    mutate(tp_cmp    = sub("^timepoint", "", term),
           ci_excl_0 = lower > 0 | upper < 0,
           lbl       = paste0(signif(estimate, 3), "  ", sig))

  n_cap <- if (!is.null(traj_df))
    paste0("n per timepoint: ",
           paste(traj_df %>%
                   mutate(s = paste0(timepoint, "=", scales::comma(n))) %>%
                   pull(s), collapse = ", "))
  else ""
  sub_cap <- if (subsampled) paste0("  |  subsampled ≤", MAX_QR_N) else ""

  ggplot(df, aes(x = tp_cmp, y = estimate, colour = ci_excl_0)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey55", linewidth = 0.8) +
    geom_errorbar(aes(ymin = lower, ymax = upper),
                  width = 0.15, linewidth = 0.9) +
    geom_point(aes(fill = tp_cmp), shape = 21, size = 5.5,
               colour = "white", stroke = 0.8, show.legend = FALSE) +
    geom_text(aes(label = lbl, y = upper),
              vjust = -0.8, size = 3.4, fontface = "bold", colour = "grey20") +
    scale_colour_manual(
      values = c("TRUE" = ct_col, "FALSE" = "grey55"),
      labels = c("TRUE" = paste0(tau_label, " CI excludes 0  (significant)"),
                 "FALSE" = paste0(tau_label, " CI includes 0  (not significant)")),
      name = paste0(tau_label, " coefficient")) +
    scale_fill_manual(values = tp_colours) +
    scale_y_continuous(expand = expansion(mult = c(0.22, 0.30))) +
    labs(title    = title_str,
         subtitle = subtitle_str,
         x        = paste0("Timepoint  (reference = ", ref_tp, ")"),
         y        = paste0(tau_label, " regression coefficient  (", expr_label, ")"),
         caption  = paste0("se = 'nid' Huber sandwich estimator  |  ",
                           n_cap, sub_cap)) +
    pub_theme(base_size = base_size) +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = base_size - 3))
}


# Spaghetti overlay — all cell types on one axis
plot_q_spaghetti <- function(traj_df, tau_label, protein_name, ct_colours,
                              tp_colours, expr_label) {
  ggplot(traj_df, aes(x = timepoint, y = q_value,
                      group = Cell_Name, colour = Cell_Name)) +
    geom_line(linewidth = 0.9, alpha = 0.85) +
    geom_point(size = 2.5) +
    ggrepel::geom_text_repel(
      data = traj_df %>% group_by(Cell_Name) %>% slice_tail(n = 1),
      aes(label = Cell_Name), size = 2.6, hjust = -0.05, direction = "y",
      segment.colour = "grey70", segment.size = 0.3, show.legend = FALSE,
      max.overlaps = 30) +
    scale_colour_manual(values = ct_colours, guide = "none") +
    scale_x_discrete(expand = expansion(add = c(0.3, 2.2))) +
    labs(title    = paste0(protein_name,
                           "  |  ", tau_label,
                           " Trajectories — All Cell Types"),
         subtitle = paste0("Empirical ", tau_label,
                           " across timepoints; each line = one cell type"),
         x        = "Timepoint",
         y        = paste0("Empirical ", tau_label, " of ", expr_label),
         caption  = paste0("Cell type labels at last timepoint  |  ",
                           tau_label, " = tau ",
                           if (tau_label == "Q95") "0.95" else "0.98",
                           "  |  quantile regression: Expression ~ timepoint")) +
    pub_theme()
}


# Heatmap of Q-values
plot_q_heatmap <- function(traj_df, tau_label, protein_name, ct_colours,
                            ct_lvls, expr_label) {
  df <- traj_df %>%
    mutate(Cell_Name = factor(Cell_Name, levels = rev(ct_lvls)),
           q_lbl     = signif(q_value, 3))

  ggplot(df, aes(x = timepoint, y = Cell_Name, fill = q_value)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = q_lbl),
              size = 2.8, colour = "white", fontface = "bold") +
    scale_fill_gradientn(
      colours  = c("#f0f9e8", "#7bccc4", "#2b8cbe", "#084081"),
      na.value = "grey85",
      name     = paste0(tau_label, " value")) +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    labs(title    = paste0(protein_name,
                           "  |  ", tau_label,
                           " Values — Cell Type \u00d7 Timepoint"),
         subtitle = paste0("Empirical ", tau_label,
                           " of ", expr_label,
                           " per cell type per timepoint  |  ",
                           "colour intensity = ", tau_label, " value"),
         x        = "Timepoint",
         y        = "Cell type",
         caption  = paste0(tau_label, " = ",
                           if (tau_label == "Q95") "95th" else "98th",
                           " percentile of Expression per group")) +
    theme_classic(base_size = 11) +
    theme(axis.text.y     = element_text(size = 9, face = "bold",
                                          colour = ct_colours[rev(ct_lvls)]),
          axis.text.x     = element_text(face = "bold"),
          axis.title      = element_text(face = "bold"),
          plot.title      = element_text(face = "bold", size = 12),
          plot.subtitle   = element_text(colour = "grey40", size = 9),
          plot.caption    = element_text(colour = "grey45", size = 7,
                                          hjust = 0),
          panel.grid      = element_blank(),
          legend.position = "right",
          plot.margin     = margin(8, 12, 4, 8))
}


# Heatmap of coefficient significance
plot_sig_heatmap <- function(coef_df, tau_label, protein_name, ct_colours,
                              ct_lvls, ref_tp) {
  df <- coef_df %>%
    filter(!grepl("Intercept", term, ignore.case = TRUE),
           !is.na(lower), !is.na(upper),
           Cell_Name != "ALL") %>%
    mutate(
      tp_cmp    = sub("^timepoint", "", term),
      Cell_Name = factor(Cell_Name, levels = rev(ct_lvls)),
      ci_excl_0 = lower > 0 | upper < 0,
      # was: pmin(-log10(p_adj + 1e-10), 8) - the +1e-10 floored every value
      # at 10 and any underflowed p_adj == 0 rendered as a flat capped 8.
      # neg_log10_p_adj is the exact BH value, so real magnitudes now show;
      # the pmin(, 8) is only a colour-scale cap.
      neg_log_p = pmin(neg_log10_p_adj, 8),
      fill_val  = if_else(ci_excl_0, neg_log_p, 0)
    )

  if (nrow(df) == 0) return(NULL)
  n_sig <- sum(df$ci_excl_0, na.rm = TRUE)

  ggplot(df, aes(x = tp_cmp, y = Cell_Name, fill = fill_val)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = paste0(sig, "\n", signif(estimate, 2))),
              size = 2.5, colour = "white", fontface = "bold", lineheight = 0.9) +
    scale_fill_gradientn(
      colours = c("grey88", "#fdae6b", "tomato", "#a50f15"),
      values  = scales::rescale(c(0, 1, 3, 8)),
      limits  = c(0, 8), na.value = "grey85",
      name    = expression(-log[10](p[adj]))) +
    scale_y_discrete() +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    labs(title    = paste0(protein_name,
                           "  |  ", tau_label,
                           " Coefficient Significance — All Cell Types"),
         subtitle = paste0(tau_label,
                           " quantile regression vs reference timepoint ", ref_tp,
                           "\nColour: \u2212log\u2081\u2080(BH-adj. p)  |  ",
                           "white text: significance (*/**/***)  and  ",
                           tau_label, " coefficient estimate\n",
                           n_sig, " significant cell-type \u00d7 comparison pairs ",
                           "(", tau_label, " 95% CI excludes 0)"),
         x        = paste0("Timepoint comparison  (reference = ", ref_tp, ")"),
         y        = "Cell type",
         caption  = paste0(tau_label, " = tau ",
                           if (tau_label == "Q95") "0.95" else "0.98",
                           "  |  se = 'nid' Huber sandwich  |  ",
                           "grey tiles = ", tau_label, " CI includes 0",
                           "  |  colour capped at 8 for display; exact values in the CSV")) +
    theme_classic(base_size = 11) +
    theme(axis.text.y     = element_text(size = 9, face = "bold",
                                          colour = ct_colours[rev(ct_lvls)]),
          axis.text.x     = element_text(face = "bold", angle = 30, hjust = 1),
          axis.title      = element_text(face = "bold"),
          plot.title      = element_text(face = "bold", size = 12),
          plot.subtitle   = element_text(colour = "grey40", size = 8.5,
                                          lineheight = 1.35),
          plot.caption    = element_text(colour = "grey45", size = 7, hjust = 0),
          panel.grid      = element_blank(),
          legend.position = "right",
          plot.margin     = margin(8, 12, 4, 8))
}


# ==============================================================================
# 6-bis. PATIENT-LEVEL QUANTILE SHIFT                                 [NEW]
# ------------------------------------------------------------------------------
# WHY THIS EXISTS
#   rq(Expression ~ timepoint) pools every cell from every patient into one
#   fit. It has no random effect and no cluster-robust standard error, so its
#   n is the CELL count, not the patient count, and repeated measurements from
#   the same patient are treated as independent. That is pseudoreplication:
#   the resulting |z| (and hence the tiny p-values above) is driven mostly by
#   how many cells were sequenced, not by how reproducible the shift is.
#
#   The test below is the patient-level analogue. For every patient present at
#   BOTH timepoints it computes that patient's own empirical Qtau at each
#   timepoint and the paired difference
#        delta_i = Qtau(patient i, tp_b) - Qtau(patient i, tp_a)
#   then applies a Wilcoxon signed-rank test to the deltas. The independent
#   unit is the PATIENT, so this is the conservative, reproducibility-based
#   statement about whether the quantile really moves. It is reported
#   alongside the regression coefficients, not instead of them.
#
#   Multiple testing: BH within each quantile level, across all cell types x
#   timepoint comparisons - the same local-BH philosophy used for the
#   coefficients. No genome-wide correction is applied in this script.
# ==============================================================================
patient_quantile_shift <- function(df, tau, tau_label, cell_name, tp_pairs) {

  purrr::map_dfr(tp_pairs, function(pair) {

    tp_a <- pair[1]; tp_b <- pair[2]

    d <- df %>%
      dplyr::filter(as.character(timepoint) %in% c(tp_a, tp_b),
                    is.finite(Expression))

    ids <- unique(as.character(d$sample_id))
    qa <- rep(NA_real_, length(ids))
    qb <- rep(NA_real_, length(ids))

    for (k in seq_along(ids)) {
      di <- d[as.character(d$sample_id) == ids[k], ]
      xi <- di$Expression[as.character(di$timepoint) == tp_a]
      yi <- di$Expression[as.character(di$timepoint) == tp_b]
      # same MIN_CELLS floor as everywhere else in the pipeline
      if (length(xi) >= MIN_CELLS && length(yi) >= MIN_CELLS) {
        qa[k] <- stats::quantile(xi, tau, names = FALSE, na.rm = TRUE)
        qb[k] <- stats::quantile(yi, tau, names = FALSE, na.rm = TRUE)
      }
    }

    keep <- is.finite(qa) & is.finite(qb)
    qa <- qa[keep]; qb <- qb[keep]
    del <- qb - qa
    n   <- length(del)

    V <- NA_real_; pv <- NA_real_
    if (n >= 3L) {
      ex <- (n < 50L) && !any(del == 0) && !any(duplicated(abs(del)))
      w  <- suppressWarnings(tryCatch(
        stats::wilcox.test(del, alternative = "two.sided", exact = ex),
        error = function(e) NULL))
      if (!is.null(w)) { V <- as.numeric(w$statistic); pv <- as.numeric(w$p.value) }
    }

    tibble(
      Cell_Name         = cell_name,
      quantile          = tau_label,
      tau               = tau,
      comparison        = paste0(tp_a, " vs ", tp_b),
      tp_a              = tp_a,
      tp_b              = tp_b,
      n_patients_paired = n,
      median_q_a        = if (n > 0) stats::median(qa)  else NA_real_,
      median_q_b        = if (n > 0) stats::median(qb)  else NA_real_,
      median_delta_q    = if (n > 0) stats::median(del) else NA_real_,
      q25_delta         = if (n > 0) stats::quantile(del, .25, names = FALSE) else NA_real_,
      q75_delta         = if (n > 0) stats::quantile(del, .75, names = FALSE) else NA_real_,
      n_patients_up     = sum(del > 0),
      n_patients_down   = sum(del < 0),
      PT_V              = V,
      PT_p              = pv
    )
  })
}


# -- Forest plot of the patient-level quantile shift --------------------------
plot_patient_shift <- function(pt_df, tau_label, protein_name, ct_lvls,
                               expr_label) {

  d <- pt_df %>%
    dplyr::filter(quantile == tau_label, is.finite(median_delta_q)) %>%
    mutate(Cell_Name = factor(Cell_Name, levels = rev(c("ALL", ct_lvls))))

  if (nrow(d) == 0) return(NULL)

  n_sig <- sum(d$PT_sig %in% c("*", "**", "***"), na.rm = TRUE)

  ggplot(d, aes(x = median_delta_q, y = Cell_Name, colour = PT_sig)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = q25_delta, xmax = q75_delta),
                   height = 0, linewidth = 0.7, alpha = 0.75) +
    geom_point(size = 2.6, stroke = 0.8) +
    geom_text(aes(label = paste0(PT_sig, "  (", n_patients_paired, "p)")),
              nudge_y = 0.34, size = 2.2, colour = "grey25",
              show.legend = FALSE) +
    facet_wrap(~ comparison, nrow = 1) +
    scale_colour_manual(
      values = c("***" = "firebrick", "**" = "#e6550d", "*" = "#e6a817",
                 "ns" = "grey55", "NA" = "grey80"),
      name   = paste0(tau_label, " patient-level, BH-adjusted")) +
    labs(
      title    = paste0(protein_name, "  |  ", tau_label,
                        " patient-level shift  -  paired per-patient ",
                        tau_label),
      subtitle = paste0(
        "Point = median across patients of delta", tau_label,
        " = ", tau_label, "(patient, later TP) - ", tau_label,
        "(patient, earlier TP); bar = IQR.\n",
        "Wilcoxon signed-rank on the paired per-patient differences. ",
        n_sig, " significant cell-type x comparison pairs (BH within ",
        tau_label, ")."),
      x = paste0("delta ", tau_label, "  (", expr_label, ")"),
      y = "Cell type",
      caption = paste0(
        "Independent unit = PATIENT, not cell. Unlike the regression ",
        "coefficients, this test is not inflated by cell count.\n",
        "Label: BH star and number of patients contributing both timepoints ",
        "(>= ", MIN_CELLS, " cells at each). Exact signed-rank floor is ",
        "2/2^n, so small n cannot reach significance.")) +
    theme_classic(base_size = 10) +
    theme(axis.text.y      = element_text(size = 7.5, face = "bold",
                                          colour = "grey20"),
          axis.title       = element_text(face = "bold"),
          plot.title       = element_text(face = "bold", size = 11.5),
          plot.subtitle    = element_text(colour = "grey40", size = 8,
                                          lineheight = 1.3),
          plot.caption     = element_text(colour = "grey45", size = 6.5,
                                          hjust = 0, lineheight = 1.3),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text       = element_text(face = "bold"),
          legend.position  = "bottom")
}


# ==============================================================================
# 7. Main Analysis Function
# ==============================================================================
run_qr_analysis <- function(protein_name, df_regular_prot) {

  message("\n", strrep("=", 70))
  message("QR Analysis (Q90 + Q95 + Q98, patients only): ", protein_name)
  message(strrep("=", 70))

  out_root <- file.path(data_dir, paste0("results_", protein_name))
  dir.create(out_root, showWarnings = FALSE)

  # ── Patient samples only — controls are excluded entirely ────────────────────
  # ctrl_*.xlsx files are not loaded into this analysis.
  # Only the regular {SampleID}_{Timepoint}_{Protein}.xlsx files are used.
  df_protein <- df_regular_prot

  # ── Timepoint factors ───────────────────────────────────────────────────────
  tp_raw  <- unique(df_protein$timepoint)
  tp_lvls <- if (!is.null(TIME_LEVELS)) TIME_LEVELS
             else tp_raw[order(readr::parse_number(tp_raw))]

  # ── Cell-type filter and canonical order ────────────────────────────────────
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
  df_protein <- df_protein %>%
    mutate(Cell_Name = factor(Cell_Name, levels = ct_lvls))

  df_protein <- df_protein %>%
    group_by(Cell_Name, sample_id, timepoint) %>%
    filter(n() >= MIN_CELLS) %>%
    ungroup()

  # ── Expression transform ────────────────────────────────────────────────────
  if (LOG_TRANSFORM) {
    df_protein <- df_protein %>%
      mutate(Expr_plot = ifelse(Expression > 0, log10(Expression), NA))
    expr_label <- paste0("log10(", protein_name, ")")
  } else {
    df_protein <- df_protein %>% mutate(Expr_plot = Expression)
    expr_label <- paste0(protein_name, " Expression")
  }

  df_all <- df_protein
  # Reference timepoint: first patient timepoint (controls excluded)
  ref_tp <- tp_lvls[1]

  # ── Timepoint colours — all timepoints are patient timepoints ────────────────
  n_col    <- length(tp_lvls)
  FIXED_TP <- c("#4daf4a", "#e41a1c", "#377eb8",
                 "#984ea3", "#ff7f00", "#a65628", "#f781bf", "#999999")
  ramp <- FIXED_TP[seq_len(min(n_col, length(FIXED_TP)))]
  if (n_col > length(FIXED_TP))
    ramp <- c(ramp, colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(
                      n_col - length(FIXED_TP)))
  tp_colours <- if (!is.null(TIME_COLOURS)) TIME_COLOURS
                else setNames(ramp, tp_lvls)

  # ── Cell-type colours ───────────────────────────────────────────────────────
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

  # ==========================================================================
  # A. COMPUTE Q90, Q95, Q98 — per cell type + ALL pooled
  #
  # Parallelism strategy:
  #   Per-cell-type fits (57 jobs = 19 ct × 3 taus) run in parallel using
  #   future/furrr.  Each job is a plain rq() call with no shared state.
  #   ALL-pooled fits run sequentially on the main process using ALL rows
  #   (no subsampling) — they are large single fits that benefit from
  #   BLAS-level threading rather than process-level parallelism.
  # ==========================================================================

  # ── Set up parallel backend ────────────────────────────────────────────────
  n_cores_avail <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
  n_workers     <- if (is.null(N_CORES)) n_cores_avail else max(1L, as.integer(N_CORES))

  if (n_workers > 1L) {
    future::plan(future::multisession, workers = n_workers)
    message(sprintf("[QR] Parallel mode: %d workers on %d physical cores",
                    n_workers, parallel::detectCores(logical = FALSE)))
  } else {
    future::plan(future::sequential)
    message("[QR] Serial mode (n_workers = 1)")
  }

  # ── Build job table — one row per (cell_type, tau) ────────────────────────
  df_by_ct <- split(df_all, df_all$Cell_Name)
  valid_cts <- ct_lvls[ct_lvls %in% names(df_by_ct) &
                        sapply(df_by_ct[ct_lvls], function(d) !is.null(d) && nrow(d) > 0)]

  jobs <- expand.grid(ct = valid_cts,
                      tau_val   = c(TAU_Q90, TAU_Q95, TAU_Q98),
                      stringsAsFactors = FALSE) %>%
    dplyr::mutate(tau_label = dplyr::case_when(
      tau_val == TAU_Q90 ~ "Q90",
      tau_val == TAU_Q95 ~ "Q95",
      TRUE               ~ "Q98"))

  n_jobs  <- nrow(jobs)
  message(sprintf("[QR] %d jobs dispatched (%d cell types x 3 taus) on %d worker(s)...",
                  n_jobs, length(valid_cts), n_workers))
  t_start <- proc.time()[["elapsed"]]

  # ── Progress counter (updates in-place via carriage return) ───────────────
  # In parallel mode the counter fires when each future resolves.
  # In serial mode it fires immediately after each job.
  counter_env <- new.env(parent = emptyenv())
  counter_env$done <- 0L

  tick <- function(ct, tau_label) {
    counter_env$done <- counter_env$done + 1L
    i   <- counter_env$done
    n   <- n_jobs
    pct <- round(100 * i / n)
    secs <- round(proc.time()[["elapsed"]] - t_start, 1)
    eta  <- if (i > 0 && i < n) {
      s <- round(secs / i * (n - i))
      if (s < 60) sprintf("ETA %ds", s) else sprintf("ETA %dm%02ds", s %/% 60L, s %% 60L)
    } else if (i == n) "done" else "ETA --"
    bar_w  <- 30L; filled <- round(bar_w * i / n)
    bar    <- paste0("[",
                     paste(rep("=", filled), collapse = ""),
                     if (filled < bar_w) ">" else "",
                     paste(rep(" ", max(0L, bar_w - filled - 1L)), collapse = ""),
                     "]")
    cat(sprintf("
  %s %3d%% (%d/%d)  %-26s  %5.1fs  %s   ",
                bar, pct, i, n, paste0(ct, " ", tau_label), secs, eta))
    if (i == n) cat("
")
    flush.console()
  }

  # ── Parallel execution ────────────────────────────────────────────────────
  results_list <- furrr::future_map(
    seq_len(n_jobs),
    function(i) {
      ct        <- jobs$ct[i]
      tau_val   <- jobs$tau_val[i]
      tau_label <- jobs$tau_label[i]
      df_ct     <- df_by_ct[[ct]]

      qr    <- safe_qr_single(df_ct, tau_val, allow_subsample = TRUE)
      coefs <- extract_qr_coefs(qr, ct, tau_label)
      traj  <- compute_q_trajectory(df_ct, tau_val, ct, tau_label)

      list(ct = ct, tau_label = tau_label, qr = qr, coefs = coefs, traj = traj)
    },
    .options = furrr::furrr_options(seed = 42L)
  )

  # Tick through completed jobs to show final progress bar
  for (res in results_list) tick(res$ct, res$tau_label)

  elapsed <- round(proc.time()[["elapsed"]] - t_start, 1)
  message(sprintf("[QR] Per-cell-type fits complete: %.1fs total  (%.2fs/job avg)",
                  elapsed, elapsed / max(n_jobs, 1L)))

  # Reset to sequential after parallel block
  future::plan(future::sequential)

  # ── Unpack results into named lists ──────────────────────────────────────
  fits_q90 <- list(); fits_q95 <- list(); fits_q98 <- list()
  coef_q90 <- list(); coef_q95 <- list(); coef_q98 <- list()
  traj_q90 <- list(); traj_q95 <- list(); traj_q98 <- list()

  for (res in results_list) {
    ct  <- res$ct
    lbl <- res$tau_label
    if      (lbl == "Q90") { fits_q90[[ct]] <- res$qr; coef_q90[[ct]] <- res$coefs; traj_q90[[ct]] <- res$traj }
    else if (lbl == "Q95") { fits_q95[[ct]] <- res$qr; coef_q95[[ct]] <- res$coefs; traj_q95[[ct]] <- res$traj }
    else                   { fits_q98[[ct]] <- res$qr; coef_q98[[ct]] <- res$coefs; traj_q98[[ct]] <- res$traj }
  }

  # ── ALL pooled — sequential, NO subsampling, all rows ────────────────────
  df_all_mut <- df_all %>% mutate(Cell_Name = "ALL")
  n_all      <- nrow(df_all_mut)
  message(sprintf("[QR] ALL pooled — %s cells, 3 taus sequentially (no subsampling)...",
                  scales::comma(n_all)))
  t_all <- proc.time()[["elapsed"]]

  # Each tau: fit -> extract coefs (se="iid": O(n), no bandwidth computation) -> trajectory
  # "iid" is appropriate here: we are estimating the POPULATION quantile shift;
  # the iid assumption is reasonable when n is large (law of large numbers).
  # "nid" (Huber sandwich) would require O(n) kernel density estimation which
  # takes 10+ minutes at this scale — iid is both faster and sufficient.

  cat("  [1/3] Q90 (tau = 0.90) — fitting..."); flush.console()
  qr90_all     <- safe_qr_single(df_all_mut, TAU_Q90, allow_subsample = FALSE)
  cat(sprintf(" %.1fs — extracting coefs (se=iid)...", round(proc.time()[["elapsed"]] - t_all, 1))); flush.console()
  coef_q90_all <- extract_qr_coefs(qr90_all, "ALL", "Q90", se_method = "iid")
  traj_q90_all <- compute_q_trajectory(df_all, TAU_Q90, "ALL", "Q90")
  cat(sprintf(" done (%.1fs total)\n", round(proc.time()[["elapsed"]] - t_all, 1))); flush.console()

  t1 <- proc.time()[["elapsed"]]
  cat("  [2/3] Q95 (tau = 0.95) — fitting..."); flush.console()
  qr95_all     <- safe_qr_single(df_all_mut, TAU_Q95, allow_subsample = FALSE)
  cat(sprintf(" %.1fs — extracting coefs (se=iid)...", round(proc.time()[["elapsed"]] - t1, 1))); flush.console()
  coef_q95_all <- extract_qr_coefs(qr95_all, "ALL", "Q95", se_method = "iid")
  traj_q95_all <- compute_q_trajectory(df_all, TAU_Q95, "ALL", "Q95")
  cat(sprintf(" done (%.1fs total)\n", round(proc.time()[["elapsed"]] - t1, 1))); flush.console()

  t2 <- proc.time()[["elapsed"]]
  cat("  [3/3] Q98 (tau = 0.98) — fitting..."); flush.console()
  qr98_all     <- safe_qr_single(df_all_mut, TAU_Q98, allow_subsample = FALSE)
  cat(sprintf(" %.1fs — extracting coefs (se=iid)...", round(proc.time()[["elapsed"]] - t2, 1))); flush.console()
  coef_q98_all <- extract_qr_coefs(qr98_all, "ALL", "Q98", se_method = "iid")
  traj_q98_all <- compute_q_trajectory(df_all, TAU_Q98, "ALL", "Q98")
  cat(sprintf(" done (%.1fs total)\n", round(proc.time()[["elapsed"]] - t2, 1))); flush.console()

  message(sprintf("[QR] ALL pooled complete: %.1fs total",
                  round(proc.time()[["elapsed"]] - t_all, 1)))
  # Combine
  coef_df_q90 <- bind_rows(coef_q90)
  coef_df_q95 <- bind_rows(coef_q95)
  coef_df_q98 <- bind_rows(coef_q98)
  traj_df_q90 <- bind_rows(traj_q90)
  traj_df_q95 <- bind_rows(traj_q95)
  traj_df_q98 <- bind_rows(traj_q98)

  full_q90 <- bind_rows(coef_df_q90, coef_q90_all)
  full_q95 <- bind_rows(coef_df_q95, coef_q95_all)
  full_q98 <- bind_rows(coef_df_q98, coef_q98_all)

  # ── Write CSVs ──────────────────────────────────────────────────────────────
  readr::write_csv(full_q90,
    file.path(out_root, paste0(protein_name, "_QR_Q90_Coefficients.csv")))
  readr::write_csv(full_q95,
    file.path(out_root, paste0(protein_name, "_QR_Q95_Coefficients.csv")))
  readr::write_csv(full_q98,
    file.path(out_root, paste0(protein_name, "_QR_Q98_Coefficients.csv")))
  readr::write_csv(
    bind_rows(traj_df_q90, traj_q90_all,
              traj_df_q95, traj_q95_all,
              traj_df_q98, traj_q98_all),
    file.path(out_root, paste0(protein_name, "_QR_Q90_Q95_Q98_QuantileValues.csv")))

  # ==========================================================================
  # A2. PATIENT-LEVEL QUANTILE SHIFT (Q90 / Q95 / Q98)               [NEW]
  # Runs alongside the regression above; nothing in section A is changed.
  # ==========================================================================
  message("[QR] Patient-level quantile shift (signed-rank on paired per-patient Qtau)...")
  t_pt <- proc.time()[["elapsed"]]

  tp_pairs_pt <- if (length(tp_lvls) >= 2)
                   combn(as.character(tp_lvls), 2, simplify = FALSE) else list()

  pt_shift <- tibble()
  if (length(tp_pairs_pt) > 0) {

    df_by_ct_pt <- split(df_protein, as.character(df_protein$Cell_Name))

    pt_jobs <- c(
      list(list(ct = "ALL", data = df_all)),
      lapply(ct_lvls, function(ct) list(ct = ct, data = df_by_ct_pt[[ct]]))
    )

    tau_specs <- list(list(TAU_Q90, "Q90"), list(TAU_Q95, "Q95"),
                      list(TAU_Q98, "Q98"))

    pt_shift <- purrr::map_dfr(pt_jobs, function(job) {
      if (is.null(job$data) || nrow(job$data) == 0) return(tibble())
      purrr::map_dfr(tau_specs, function(ts)
        patient_quantile_shift(job$data, ts[[1]], ts[[2]], job$ct, tp_pairs_pt))
    })

    # BH within each quantile level, across cell types x comparisons.
    # Carried on the -log10 scale for consistency with the coefficient tables.
    pt_shift <- pt_shift %>%
      group_by(quantile) %>%
      mutate(
        PT_neg_log10_p     = ifelse(is.finite(PT_p) & PT_p > 0,
                                    -log10(PT_p), NA_real_),
        PT_p_exact         = p_string_from_neglog10(PT_neg_log10_p),
        PT_p_adj           = p.adjust(PT_p, method = "BH"),
        PT_neg_log10_p_adj = bh_neglog10(PT_neg_log10_p),
        PT_p_adj_exact     = p_string_from_neglog10(PT_neg_log10_p_adj),
        PT_sig             = sig_label_neglog10(PT_neg_log10_p_adj),
        # exact signed-rank floor: the smallest two-sided p reachable with n
        # paired patients. If BH cannot get below 0.05 from there, an "ns" on
        # that row means "cannot be shown", not "no shift".
        PT_p_floor_exact   = ifelse(n_patients_paired >= 3L,
                                    2 / 2^n_patients_paired, NA_real_),
        PT_can_reach_sig   = ifelse(is.na(PT_p_floor_exact), "NA",
                                    ifelse(PT_p_floor_exact < 0.05, "yes", "no"))
      ) %>%
      ungroup() %>%
      mutate(Cell_Name = factor(Cell_Name, levels = c("ALL", ct_lvls))) %>%
      arrange(quantile, Cell_Name, comparison) %>%
      mutate(Cell_Name = as.character(Cell_Name))

    readr::write_csv(
      pt_shift,
      file.path(out_root,
                paste0(protein_name, "_QR_PatientLevel_QuantileShift.csv")))

    message(sprintf(
      "  Patient-level: %d rows (%.1fs). BH-significant - Q90: %d | Q95: %d | Q98: %d",
      nrow(pt_shift), round(proc.time()[["elapsed"]] - t_pt, 1),
      sum(pt_shift$quantile == "Q90" & pt_shift$PT_sig %in% c("*", "**", "***")),
      sum(pt_shift$quantile == "Q95" & pt_shift$PT_sig %in% c("*", "**", "***")),
      sum(pt_shift$quantile == "Q98" & pt_shift$PT_sig %in% c("*", "**", "***"))))
  } else {
    message("  Patient-level: skipped (fewer than 2 timepoints).")
  }

  message("  CSVs written.")


  # ==========================================================================
  # B. PLOTS — two separate PDFs
  #   {protein}_QR_Q90_Analysis.pdf       Q90 pages
  #   {protein}_QR_Q95_Q98_Analysis.pdf   Q95 and Q98 pages (side-by-side)
  # ==========================================================================

  # ── Shared safe-print factory — creates a pp() bound to its own page_env ──
  make_pdf <- function(path) {
    env <- new.env(parent = emptyenv())
    env$n      <- 0L
    env$errors <- character(0)
    env$t      <- proc.time()[["elapsed"]]
    env$path   <- path
    pdf(path, width = PDF_W, height = PDF_H, onefile = TRUE)
    message("[PDF] Generating: ", basename(path))

    pp <- function(p, label = "") {
      if (is.null(p)) return(invisible(NULL))
      tryCatch({
        print(p)
        env$n <- env$n + 1L
        cat(sprintf("\r  [PDF] page %d  %s                    ",
                    env$n,
                    if (nchar(label) > 0) paste0("(", label, ")") else ""))
        flush.console()
      }, error = function(e) {
        env$errors <- c(env$errors,
                        sprintf("p%d (%s): %s", env$n + 1L, label, conditionMessage(e)))
        message("\n  [PDF] ERROR p", env$n + 1L, " (", label, "): ", conditionMessage(e))
        tryCatch({
          plot.new()
          text(0.5, 0.5, paste0("Plot error\n", label, "\n", conditionMessage(e)),
               cex = 0.9, col = "firebrick", adj = 0.5)
          env$n <- env$n + 1L
        }, error = function(e2) NULL)
      })
    }

    close_pdf <- function() {
      dev.off()
      cat("\n")
      message(sprintf("[PDF] Closed: %d pages  %.1fs  -> %s",
                      env$n,
                      round(proc.time()[["elapsed"]] - env$t, 1),
                      basename(env$path)))
      if (length(env$errors) > 0)
        message("  Errors:\n    ", paste(env$errors, collapse = "\n    "))
    }

    list(pp = pp, close = close_pdf)
  }

  # ==========================================================================
  # PDF 1 — Q90
  # Pages: ALL traj, ALL forest, spaghetti, heatmap, sig heatmap,
  #        per-cell-type (traj + forest side-by-side)
  # ==========================================================================
  pdf90 <- make_pdf(file.path(out_root, paste0(protein_name, "_QR_Q90_Analysis.pdf")))
  pp90  <- pdf90$pp

  message("[PDF Q90] Summary pages...")

  # ALL pooled — Q90 trajectory
  if (nrow(traj_q90_all) > 0)
    pp90(plot_q_trajectory(traj_q90_all, "Q90",
      paste0(protein_name, "  |  ALL Cell Types — Q90 (90th Percentile) Trajectory"),
      paste0("Empirical Q90 of ", expr_label, " across timepoints; all cell types pooled\n",
             "Q90 = 90th percentile; tau = 0.90; patients only"),
      tp_colours, "grey25", expr_label),
      label = "ALL Q90 traj")

  # ALL pooled — Q90 forest
  if (!is.null(coef_q90_all) && nrow(coef_q90_all) > 0)
    pp90(plot_q_forest(coef_q90_all, "Q90", ref_tp,
      paste0(protein_name, "  |  ALL Cell Types — Q90 Regression Coefficients"),
      paste0("Change in Q90 (90th percentile) vs reference timepoint ", ref_tp,
             "  \u2022  \u00b11.96 SE (iid)\nColoured = Q90 CI excludes 0; grey = CI includes 0"),
      tp_colours, "#4daf4a", expr_label,
      isTRUE(qr90_all$subsampled), traj_q90_all),
      label = "ALL Q90 forest")

  # Q90 spaghetti
  if (nrow(traj_df_q90) > 0)
    pp90(plot_q_spaghetti(traj_df_q90, "Q90", protein_name,
                          ct_colours, tp_colours, expr_label),
         label = "Q90 spaghetti")

  # Q90 Q-value heatmap
  if (nrow(traj_df_q90) > 0)
    pp90(plot_q_heatmap(traj_df_q90, "Q90", protein_name,
                        ct_colours, ct_lvls, expr_label),
         label = "Q90 heatmap")

  # Q90 significance heatmap
  pp90(plot_sig_heatmap(full_q90, "Q90", protein_name, ct_colours, ct_lvls, ref_tp),
       label = "Q90 sig heatmap")

  message("[PDF Q90] Per-cell-type pages (", length(ct_lvls), " cell types)...")

  for (ct in ct_lvls) {
    ct_c  <- ct_colours[[ct]]
    traj90 <- traj_q90[[ct]]; coef90 <- coef_q90[[ct]]; qr90 <- fits_q90[[ct]]
    if (is.null(traj90) || nrow(traj90) == 0) next

    pt90 <- plot_q_trajectory(traj90, "Q90",
      paste0(ct, "  \u2014  Q90 (90th Percentile)"),
      paste0("Empirical Q90 of ", expr_label, " across timepoints\ntau = 0.90; patients only"),
      tp_colours, ct_c, expr_label, base_size = 10) +
      theme(plot.title = element_text(colour = ct_c, size = 11))

    pf90 <- if (!is.null(coef90) && nrow(coef90) > 0)
      plot_q_forest(coef90, "Q90", ref_tp,
        "Q90 Regression Coefficients",
        paste0("Change in Q90 vs ref ", ref_tp,
               "  \u2022  \u00b11.96 SE  \u2022  tau = 0.90\nColoured = Q90 CI excludes 0"),
        tp_colours, ct_c, expr_label,
        if (!is.null(qr90)) isTRUE(qr90$subsampled) else FALSE, traj90, base_size = 10)

    if (!is.null(pf90)) {
      pp90((pt90 + pf90) +
        patchwork::plot_layout(ncol = 2, widths = c(1, 1.4)) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  ", ct, "  \u2014  Q90 Quantile Regression"),
          subtitle = "Q90 = 90th percentile (tau = 0.90)  |  patients only",
          theme    = theme(plot.title    = element_text(face = "bold", colour = ct_c, size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = paste0(ct, " Q90"))
    } else {
      pp90(pt90, label = paste0(ct, " Q90 traj"))
    }
  }

  # -- Patient-level Q90 shift ------------------------------------------- [NEW]
  if (nrow(pt_shift) > 0)
    pp90(plot_patient_shift(pt_shift, "Q90", protein_name, ct_lvls, expr_label),
         label = "Q90 patient-level shift")

  pdf90$close()

  # ==========================================================================
  # PDF 2 — Q95 and Q98 (side-by-side throughout)
  # Pages: ALL traj, ALL forest, spaghetti, heatmaps, sig heatmaps,
  #        per-cell-type (Q95+Q98 traj side-by-side, Q95+Q98 forest side-by-side)
  # ==========================================================================
  pdf9598 <- make_pdf(file.path(out_root, paste0(protein_name, "_QR_Q95_Q98_Analysis.pdf")))
  pp9598   <- pdf9598$pp

  message("[PDF Q95/Q98] Summary pages...")

  # ALL pooled — Q95 + Q98 trajectories side-by-side
  {
    p95t <- if (nrow(traj_q95_all) > 0)
      plot_q_trajectory(traj_q95_all, "Q95",
        paste0(protein_name, "  |  ALL — Q95 Trajectory"),
        paste0("Empirical Q95 (95th percentile) of ", expr_label,
               " across timepoints\nAll cell types pooled; patients only"),
        tp_colours, "grey25", expr_label, base_size = 10)
    p98t <- if (nrow(traj_q98_all) > 0)
      plot_q_trajectory(traj_q98_all, "Q98",
        paste0(protein_name, "  |  ALL — Q98 Trajectory"),
        paste0("Empirical Q98 (98th percentile) of ", expr_label,
               " across timepoints\nAll cell types pooled; patients only"),
        tp_colours, "grey25", expr_label, base_size = 10)
    if (!is.null(p95t) && !is.null(p98t))
      pp9598((p95t + p98t) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  ALL Cell Types — Q95 and Q98 Trajectories"),
          subtitle = "Left: Q95 (95th percentile, tau = 0.95)  |  Right: Q98 (98th percentile, tau = 0.98)  |  patients only",
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = "ALL Q95+Q98 traj")
  }

  # ALL pooled — Q95 + Q98 forests side-by-side
  {
    p95f <- if (!is.null(coef_q95_all) && nrow(coef_q95_all) > 0)
      plot_q_forest(coef_q95_all, "Q95", ref_tp,
        paste0(protein_name, "  |  ALL — Q95 Coefficients"),
        paste0("Change in Q95 vs ref ", ref_tp,
               "  \u2022  \u00b11.96 SE (iid)  \u2022  tau = 0.95\nColoured = Q95 CI excludes 0"),
        tp_colours, "#2b8cbe", expr_label,
        isTRUE(qr95_all$subsampled), traj_q95_all, base_size = 10)
    p98f <- if (!is.null(coef_q98_all) && nrow(coef_q98_all) > 0)
      plot_q_forest(coef_q98_all, "Q98", ref_tp,
        paste0(protein_name, "  |  ALL — Q98 Coefficients"),
        paste0("Change in Q98 vs ref ", ref_tp,
               "  \u2022  \u00b11.96 SE (iid)  \u2022  tau = 0.98\nColoured = Q98 CI excludes 0"),
        tp_colours, "#e41a1c", expr_label,
        isTRUE(qr98_all$subsampled), traj_q98_all, base_size = 10)
    if (!is.null(p95f) && !is.null(p98f))
      pp9598((p95f + p98f) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  ALL Cell Types — Q95 and Q98 Regression Coefficients"),
          subtitle = "Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)  |  ref = tp1; patients only",
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = "ALL Q95+Q98 forest")
  }

  # Q95 + Q98 spaghetti side-by-side
  {
    ps95 <- if (nrow(traj_df_q95) > 0)
      plot_q_spaghetti(traj_df_q95, "Q95", protein_name, ct_colours, tp_colours, expr_label)
    ps98 <- if (nrow(traj_df_q98) > 0)
      plot_q_spaghetti(traj_df_q98, "Q98", protein_name, ct_colours, tp_colours, expr_label)
    if (!is.null(ps95) && !is.null(ps98))
      pp9598((ps95 + ps98) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  Q95 and Q98 Trajectories — All Cell Types"),
          subtitle = "Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)  |  patients only",
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = "Q95+Q98 spaghetti")
  }

  # Q95 + Q98 Q-value heatmaps side-by-side
  {
    ph95 <- if (nrow(traj_df_q95) > 0)
      plot_q_heatmap(traj_df_q95, "Q95", protein_name, ct_colours, ct_lvls, expr_label)
    ph98 <- if (nrow(traj_df_q98) > 0)
      plot_q_heatmap(traj_df_q98, "Q98", protein_name, ct_colours, ct_lvls, expr_label)
    if (!is.null(ph95) && !is.null(ph98))
      pp9598((ph95 + ph98) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  Q95 and Q98 Values — Cell Type \u00d7 Timepoint"),
          subtitle = "Left: Q95 (95th percentile)  |  Right: Q98 (98th percentile)  |  patients only",
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = "Q95+Q98 heatmap")
  }

  # Q95 + Q98 significance heatmaps side-by-side
  {
    psh95 <- plot_sig_heatmap(full_q95, "Q95", protein_name, ct_colours, ct_lvls, ref_tp)
    psh98 <- plot_sig_heatmap(full_q98, "Q98", protein_name, ct_colours, ct_lvls, ref_tp)
    if (!is.null(psh95) && !is.null(psh98))
      pp9598((psh95 + psh98) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name, "  |  Q95 and Q98 Coefficient Significance"),
          subtitle = "Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)  |  colour: \u2212log\u2081\u2080(BH-adj. p)",
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9))),
        label = "Q95+Q98 sig heatmap")
  }

  message("[PDF Q95/Q98] Per-cell-type pages (", length(ct_lvls), " cell types)...")

  for (ct in ct_lvls) {
    ct_c  <- ct_colours[[ct]]
    traj95 <- traj_q95[[ct]]; coef95 <- coef_q95[[ct]]; qr95 <- fits_q95[[ct]]
    traj98 <- traj_q98[[ct]]; coef98 <- coef_q98[[ct]]; qr98 <- fits_q98[[ct]]

    # Q95 + Q98 trajectories side-by-side
    {
      pt95 <- if (!is.null(traj95) && nrow(traj95) > 0)
        plot_q_trajectory(traj95, "Q95",
          paste0(ct, "  \u2014  Q95 (95th Percentile)"),
          paste0("Empirical Q95 of ", expr_label, " across timepoints\ntau = 0.95; patients only"),
          tp_colours, ct_c, expr_label, base_size = 10) +
          theme(plot.title = element_text(colour = ct_c, size = 11))
      pt98 <- if (!is.null(traj98) && nrow(traj98) > 0)
        plot_q_trajectory(traj98, "Q98",
          paste0(ct, "  \u2014  Q98 (98th Percentile)"),
          paste0("Empirical Q98 of ", expr_label, " across timepoints\ntau = 0.98; patients only"),
          tp_colours, ct_c, expr_label, base_size = 10) +
          theme(plot.title = element_text(colour = ct_c, size = 11))
      if (!is.null(pt95) && !is.null(pt98))
        pp9598((pt95 + pt98) +
          patchwork::plot_layout(ncol = 2) +
          patchwork::plot_annotation(
            title    = paste0(protein_name, "  |  ", ct, "  \u2014  Q95 and Q98 Trajectories"),
            subtitle = "Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)  |  patients only",
            theme    = theme(plot.title    = element_text(face = "bold", colour = ct_c, size = 13),
                             plot.subtitle = element_text(colour = "grey40", size = 9))),
          label = paste0(ct, " Q95+Q98 traj"))
    }

    # Q95 + Q98 forests side-by-side
    {
      pf95 <- if (!is.null(coef95) && nrow(coef95) > 0)
        plot_q_forest(coef95, "Q95", ref_tp,
          paste0(ct, "  \u2014  Q95 Regression Coefficients"),
          paste0("Change in Q95 vs ref ", ref_tp,
                 "  \u2022  \u00b11.96 SE  \u2022  tau = 0.95\nColoured = Q95 CI excludes 0"),
          tp_colours, ct_c, expr_label,
          if (!is.null(qr95)) isTRUE(qr95$subsampled) else FALSE, traj95, base_size = 10)
      pf98 <- if (!is.null(coef98) && nrow(coef98) > 0)
        plot_q_forest(coef98, "Q98", ref_tp,
          paste0(ct, "  \u2014  Q98 Regression Coefficients"),
          paste0("Change in Q98 vs ref ", ref_tp,
                 "  \u2022  \u00b11.96 SE  \u2022  tau = 0.98\nColoured = Q98 CI excludes 0"),
          tp_colours, ct_c, expr_label,
          if (!is.null(qr98)) isTRUE(qr98$subsampled) else FALSE, traj98, base_size = 10)
      if (!is.null(pf95) && !is.null(pf98))
        pp9598((pf95 + pf98) +
          patchwork::plot_layout(ncol = 2) +
          patchwork::plot_annotation(
            title    = paste0(protein_name, "  |  ", ct, "  \u2014  Q95 and Q98 Regression Coefficients"),
            subtitle = "Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)  |  patients only",
            theme    = theme(plot.title    = element_text(face = "bold", colour = ct_c, size = 13),
                             plot.subtitle = element_text(colour = "grey40", size = 9))),
          label = paste0(ct, " Q95+Q98 forest"))
    }
  }

  # -- Patient-level Q95 + Q98 shift, side by side ------------------------ [NEW]
  if (nrow(pt_shift) > 0) {
    # On the side-by-side page the panel-level title/subtitle/caption are
    # dropped - patchwork's annotation carries them, and keeping both clips
    # the text at half width.
    strip_labs <- function(p)
      if (is.null(p)) NULL else p + labs(title = NULL, subtitle = NULL,
                                         caption = NULL)
    pps95 <- strip_labs(plot_patient_shift(pt_shift, "Q95", protein_name,
                                           ct_lvls, expr_label))
    pps98 <- strip_labs(plot_patient_shift(pt_shift, "Q98", protein_name,
                                           ct_lvls, expr_label))
    if (!is.null(pps95) && !is.null(pps98)) {
      pp9598((pps95 + pps98) +
        patchwork::plot_layout(ncol = 2) +
        patchwork::plot_annotation(
          title    = paste0(protein_name,
                            "  |  Patient-level quantile shift - Q95 and Q98"),
          subtitle = paste0("Left: Q95 (tau = 0.95)  |  Right: Q98 (tau = 0.98)",
                            "  |  Wilcoxon signed-rank on paired per-patient ",
                            "quantiles  |  BH within each quantile"),
          caption  = paste0("Point = median across patients of the paired ",
                            "per-patient quantile difference; bar = IQR. ",
                            "Independent unit = PATIENT, not cell, so unlike ",
                            "the regression coefficients this test is not ",
                            "inflated by cell count."),
          theme    = theme(plot.title    = element_text(face = "bold", size = 13),
                           plot.subtitle = element_text(colour = "grey40", size = 9),
                           plot.caption  = element_text(colour = "grey45", size = 7,
                                                        hjust = 0))),
        label = "Q95+Q98 patient-level shift")
    } else {
      pp9598(pps95, label = "Q95 patient-level shift")
      pp9598(pps98, label = "Q98 patient-level shift")
    }
  }

  pdf9598$close()
  message("[QR] Analysis complete for: ", protein_name)
}


# ==============================================================================
# 8. Batch driver — runs the ORIGINAL single-folder pipeline once per gene
# ==============================================================================
# For each gene subfolder: discover files, parse filenames, load XLSX, split
# by protein, and call run_qr_analysis() — exactly the same sequence the
# original single-folder script ran once at global scope. The only change is
# that `data_dir` (which run_qr_analysis uses to build its output path) is
# pointed at Results/{gene_folder_name}/ for each iteration.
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
  # run_qr_analysis() reads this `data_dir` global to build its out_root
  # (file.path(data_dir, paste0("results_", protein_name))), unchanged.
  data_dir <- file.path(results_root, gene_name)
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

  # -- Run for each protein found in this gene's folder (identical logic) ---
  proteins_list <- split(df_regular, df_regular$protein)
  tryCatch({
    purrr::walk(names(proteins_list),
                function(prot) run_qr_analysis(prot, proteins_list[[prot]]))
    n_processed <- n_processed + 1L
  }, error = function(e) {
    message("  ERROR processing ", gene_name, ": ", conditionMessage(e))
  })
}

elapsed_batch <- round(proc.time()[["elapsed"]] - t_batch, 1)
message(sprintf(
  "\n=== BATCH COMPLETE: %d/%d gene folders processed (%d skipped)  %.1fs total  (%.1fs/gene avg) ===",
  n_processed, n_genes, n_skipped, elapsed_batch, elapsed_batch / max(n_genes, 1)))

sink(file.path(results_root, "session_info_QR.txt"))
sessionInfo()
sink()
message("Results written to: ", results_root)
message("=== QR ANALYSIS COMPLETE ===")
