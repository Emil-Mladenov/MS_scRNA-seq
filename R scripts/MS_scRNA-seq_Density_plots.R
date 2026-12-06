# ============================================================
# Gene Expression Density Scatter Plot Analysis
# ============================================================
#
# INPUT STRUCTURE: Files in separate subfolders named as a GENEs
# OUTPUT STRUCTURE:
#   output_dir/
#     {gene_name}/
#       {gene_name}_P01-P15.pdf   <- 3 pages: D0 | D21 | LongTerm
#       {gene_name}_P16-P30.pdf   <- 3 pages: D0 | D21 | LongTerm
#
# DENSITY PLOT (Builder D):
#   Shape  : 2-D KDE per cell type, computed on expressing cells
#             (Expression > 0). Zero cells shown as grey background.
#   Colour : DENSITY_GRAD_LOW → DENSITY_GRAD_HIGH based on each
#             cell type's mean expression (ALL cells incl. zeros).
#             Unified across all cell types, timepoints, and
#             both patient groups for a given gene.
#   Within each cell type: white (sparse) → expression colour (dense).
#
# Patient number parsing:
#   Standard  : P{n}_{tp}_  e.g. P3_1_BTG2.xlsx  -> patient 3
#   P17 hyphen: P17-{tp}_   e.g. P17-1_BTG2.xlsx -> patient 17
#   P1–P15  -> Group 1 PDF
#   P16–P30 -> Group 2 PDF
#
# ============================================================

# ============================================================
# PACKAGES
# ============================================================

required_packages <- c("tidyverse", "readxl", "scales", "MASS")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(tidyverse)
library(readxl)
library(scales)
library(MASS)

# ============================================================
# SHARED EXPRESSION PLOT CONSTANTS  (unused in density; kept
# for reference so the file is self-contained)
# ============================================================

ZERO_COLOUR       <- "grey80"
ZERO_ALPHA        <- 0.50
EXPR_ALPHA        <- 0.80
CELL_TYPE_ALPHA   <- 0.70
GRAD_LOW          <- "#87CEEB"
GRAD_HIGH         <- "#DC143C"
EXPR_CAP_QUANTILE <- 0.80

# ============================================================
# DENSITY PLOT CONSTANTS  (edit these to tune density plots)
# ============================================================

DENSITY_ZERO_COLOUR       <- "grey90"
DENSITY_ZERO_ALPHA        <- 0.50
DENSITY_EXPR_ALPHA        <- 1

DENSITY_GRAD_LOW          <- "#87CEEB"   # sky blue  – low mean expression
DENSITY_GRAD_HIGH         <- "#DC143C"   # crimson   – high mean expression

DENSITY_EXPR_CAP_QUANTILE <- 1
# ^ Quantile of per-cell-type means used as the upper colour cap.
#   1 = no cap (use raw maximum).
#   e.g. 0.8 → top 20% of cell-type means all receive DENSITY_GRAD_HIGH.

# ============================================================
# GROUP / TIMEPOINT DEFINITIONS
# ============================================================

timepoint_table <- data.frame(
  Pattern = c("_1_|17-1_", "_3_|17-3_", "_5_|17-5_"),
  Label   = c("D0",        "D21",        "LongTerm"),
  stringsAsFactors = FALSE
)

ALL_PT_PATTERN <- "_1_|_3_|_5_|17-1_|17-3_|17-5_"

PT_LOW_MIN  <- 1L;  PT_LOW_MAX  <- 15L
PT_HIGH_MIN <- 16L; PT_HIGH_MAX <- 30L

patient_groups <- list(
  list(label = "P01-P15", min = PT_LOW_MIN,  max = PT_LOW_MAX),
  list(label = "P16-P30", min = PT_HIGH_MIN, max = PT_HIGH_MAX)
)

# ============================================================
# HELPER: extract patient number — handles P{n}_ and P17-{tp}_
# ============================================================

extract_patient_number <- function(filename) {
  m <- regmatches(filename,
                  regexpr("^P([0-9]+)[_-]", filename, ignore.case = TRUE))
  if (length(m) == 0 || m == "") return(NA_integer_)
  as.integer(sub("^P([0-9]+)[_-].*", "\\1", m, ignore.case = TRUE))
}

# ============================================================
# HELPER: bilinear interpolation on a kde2d grid
# ============================================================

bilerp <- function(kde, x, y) {
  nx <- length(kde$x);  ny <- length(kde$y)
  xi <- pmax(1L, pmin(findInterval(x, kde$x), nx - 1L))
  yi <- pmax(1L, pmin(findInterval(y, kde$y), ny - 1L))
  tx <- pmax(0, pmin(1, (x - kde$x[xi]) / (kde$x[xi + 1L] - kde$x[xi])))
  ty <- pmax(0, pmin(1, (y - kde$y[yi]) / (kde$y[yi + 1L] - kde$y[yi])))
  (1-tx)*(1-ty)*kde$z[cbind(xi,      yi     )] +
      tx*(1-ty)*kde$z[cbind(xi + 1L, yi     )] +
  (1-tx)*    ty*kde$z[cbind(xi,      yi + 1L)] +
      tx*    ty*kde$z[cbind(xi + 1L, yi + 1L)]
}

# ============================================================
# HELPER: map a scalar to a two-stop gradient
# ============================================================

map_to_gradient <- function(value, range_min, range_max, low, high) {
  t  <- max(0, min(1, (value - range_min) / max(range_max - range_min, 1e-9)))
  lo <- col2rgb(low);  hi <- col2rgb(high)
  rgb(round(lo[1] + (hi[1] - lo[1]) * t),
      round(lo[2] + (hi[2] - lo[2]) * t),
      round(lo[3] + (hi[3] - lo[3]) * t),
      maxColorValue = 255)
}

# ============================================================
# SHARED THEME
# ============================================================

scatter_theme <- theme_bw(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle    = element_text(hjust = 0.5, size = 10, color = "grey40"),
    axis.title       = element_text(size = 12),
    axis.text        = element_text(size = 10),
    legend.title     = element_text(size = 11),
    legend.text      = element_text(size = 9),
    panel.grid.minor = element_blank()
  )

# ============================================================
# PLOT BUILDER D — density scatter
# ============================================================

build_density_scatter <- function(df, title_txt, subtitle_txt,
                                  global_xlim, global_ylim,
                                  ct_mean_min, ct_mean_max) {

  if (!"Color_Cell" %in% colnames(df) || !"Cell_Name" %in% colnames(df)) {
    cat("    WARNING: Color_Cell or Cell_Name column not found.\n")
    return(NULL)
  }

  df_zero    <- dplyr::filter(df, Expression == 0)
  df_nonzero <- dplyr::filter(df, Expression >  0)

  cell_types <- unique(df$Cell_Name)

  # Apply DENSITY_EXPR_CAP_QUANTILE to the mapping range
  all_ct_means <- vapply(cell_types, function(ct)
    mean(df$Expression[df$Cell_Name == ct], na.rm = TRUE), numeric(1L))

  ct_mean_cap <- if (DENSITY_EXPR_CAP_QUANTILE < 1)
    as.numeric(quantile(all_ct_means, DENSITY_EXPR_CAP_QUANTILE, na.rm = TRUE))
  else
    ct_mean_max

  # Build per-cell colours for expressing layer
  df_list <- lapply(cell_types, function(ct) {

    sub_nz <- df_nonzero[df_nonzero$Cell_Name == ct, ]
    if (nrow(sub_nz) == 0L) return(NULL)

    mean_expr_ct <- mean(df$Expression[df$Cell_Name == ct], na.rm = TRUE)

    expr_color <- map_to_gradient(mean_expr_ct,
                                  ct_mean_min, ct_mean_cap,
                                  DENSITY_GRAD_LOW, DENSITY_GRAD_HIGH)

    if (nrow(sub_nz) < 5L) {
      sub_nz$pt_colour <- expr_color
      sub_nz$density   <- 1
      return(sub_nz)
    }

    kde  <- MASS::kde2d(sub_nz$X, sub_nz$Y, n = 128L,
                        lims = c(global_xlim, global_ylim))
    dens <- bilerp(kde, sub_nz$X, sub_nz$Y)
    dens[is.na(dens)] <- 0

    d_range <- range(dens)
    t <- (dens - d_range[1]) / max(d_range[2] - d_range[1], 1e-12)

    cc    <- col2rgb(expr_color) / 255
    sub_nz$pt_colour <- rgb(1-(1-cc[1])*t, 1-(1-cc[2])*t, 1-(1-cc[3])*t)
    sub_nz$density   <- dens
    sub_nz
  })

  df_colored <- do.call(rbind, Filter(Negate(is.null), df_list))
  if (!is.null(df_colored) && nrow(df_colored) > 0)
    df_colored <- df_colored[order(df_colored$density), ]

  ghost_df <- data.frame(X = 0, Y = 0,
                         ghost_val = (ct_mean_min + ct_mean_cap) / 2)

  ggplot() +

    { if (nrow(df_zero) > 0)
        geom_point(data = df_zero, aes(x = X, y = Y),
                   color = DENSITY_ZERO_COLOUR, alpha = DENSITY_ZERO_ALPHA,
                   size = 0.7, shape = 16) } +

    { if (!is.null(df_colored) && nrow(df_colored) > 0)
        geom_point(data  = df_colored, aes(x = X, y = Y),
                   color = df_colored$pt_colour,
                   alpha = DENSITY_EXPR_ALPHA, size = 0.8, shape = 16) } +

    geom_point(data = ghost_df, aes(x = X, y = Y, colour = ghost_val),
               alpha = 0, size = 0) +

    scale_colour_gradient(
      low    = DENSITY_GRAD_LOW,
      high   = DENSITY_GRAD_HIGH,
      limits = c(ct_mean_min, ct_mean_cap),
      name   = "Mean expr\n(incl. zeros)",
      guide  = guide_colorbar(barwidth = 0.8, barheight = 6,
                              ticks = TRUE, ticks.colour = "grey40")
    ) +

    coord_cartesian(xlim = global_xlim, ylim = global_ylim) +

    labs(title = title_txt, subtitle = subtitle_txt,
         x = "UMAP 1", y = "UMAP 2") +

    scatter_theme
}

# ============================================================
# SELECT DIRECTORIES
# ============================================================

cat("Select MAIN folder containing gene subfolders...\n")
main_dir <- choose.dir(caption = "Select Main Folder")

cat("Select OUTPUT folder...\n")
output_dir <- choose.dir(caption = "Select Output Folder")

if (is.na(main_dir) || is.na(output_dir)) stop("Folder selection cancelled.")

# ============================================================
# FIND GENE SUBFOLDERS
# ============================================================

gene_folders <- list.dirs(main_dir, recursive = FALSE, full.names = TRUE)
if (length(gene_folders) == 0) stop("No gene subfolders found.")

# ============================================================
# PRE-COMPUTATION PASS
# Read ALL timepoint files per gene to compute unified stats:
#   • Global XY limits (for matched axes across all plots)
#   • ct_mean_min / ct_mean_max (unified colour scale for density)
# Both patient groups share the same unified stats per gene.
# ============================================================

cat("\n=================================================\n")
cat("PRE-COMPUTING unified expression ranges...\n")
cat("=================================================\n")

global_expr_stats <- list()   # gene_name -> list(xlim, ylim, ct_mean_min, ct_mean_max)

for (gene_folder in gene_folders) {

  gene_name <- basename(gene_folder)

  all_files <- list.files(gene_folder, pattern = ALL_PT_PATTERN,
                          full.names = TRUE, ignore.case = TRUE)
  all_files <- all_files[grepl("\\.xlsx$", all_files, ignore.case = TRUE)]
  if (length(all_files) == 0) next

  all_data <- purrr::map_dfr(all_files, function(f) {
    df <- tryCatch(read_excel(f), error = function(e) NULL)
    if (is.null(df)) return(NULL)
    required <- c("X", "Y", "Expression", "Cell_Name")
    if (!all(required %in% colnames(df))) return(NULL)
    df %>%
      transmute(
        X          = as.numeric(X),
        Y          = as.numeric(Y),
        Expression = as.numeric(Expression),
        Cell_Name  = as.character(Cell_Name),
        Filename   = basename(f)
      ) %>%
      filter(!is.na(X), !is.na(Y), !is.na(Expression))
  })

  if (is.null(all_data) || nrow(all_data) == 0) next

  # Global XY limits across all timepoints + both patient groups
  x_range <- range(all_data$X, na.rm = TRUE)
  y_range <- range(all_data$Y, na.rm = TRUE)
  x_pad   <- diff(x_range) * 0.02
  y_pad   <- diff(y_range) * 0.02
  xlim    <- x_range + c(-x_pad, x_pad)
  ylim    <- y_range + c(-y_pad, y_pad)

  # Cell-type mean expression (incl. zeros) across all data for this gene
  ct_means <- all_data %>%
    group_by(Cell_Name) %>%
    summarise(m = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
    pull(m)

  ct_mean_min <- if (length(ct_means) > 0) min(ct_means) else 0
  ct_mean_max <- if (length(ct_means) > 0) max(ct_means) else 1

  global_expr_stats[[gene_name]] <- list(
    xlim        = xlim,
    ylim        = ylim,
    ct_mean_min = ct_mean_min,
    ct_mean_max = ct_mean_max
  )

  cat(sprintf("  %-20s  ct-mean [%.3f, %.3f]  XY: [%.1f,%.1f] [%.1f,%.1f]\n",
              gene_name, ct_mean_min, ct_mean_max,
              xlim[1], xlim[2], ylim[1], ylim[2]))
}

cat("Pre-computation complete.\n")

# ============================================================
# MAIN LOOP
#   Outer : gene
#   Middle: patient group (produces one PDF each)
#   Inner : timepoint    (produces one page each)
# ============================================================

for (gene_folder in gene_folders) {

  gene_name <- basename(gene_folder)

  cat("\n#################################################\n")
  cat("GENE:", gene_name, "\n")
  cat("#################################################\n")

  gs <- global_expr_stats[[gene_name]]
  if (is.null(gs)) {
    cat("  -> No pre-computed stats. Skipping.\n"); next
  }

  # Create per-gene output subfolder
  gene_out_dir <- file.path(output_dir, gene_name)
  if (!dir.exists(gene_out_dir)) dir.create(gene_out_dir, recursive = TRUE)

  # ----------------------------------------------------------
  # Loop over patient groups → one PDF per group
  # ----------------------------------------------------------

  for (pg in patient_groups) {

    pg_label <- pg$label
    pg_min   <- pg$min
    pg_max   <- pg$max

    cat("\n  Patient group:", pg_label, "\n")

    pdf_pages <- list()

    # --------------------------------------------------------
    # Loop over timepoints → one page per timepoint
    # --------------------------------------------------------

    for (tp_i in seq_len(nrow(timepoint_table))) {

      tp_pattern <- timepoint_table$Pattern[tp_i]
      tp_label   <- timepoint_table$Label[tp_i]

      # Find xlsx files for this timepoint
      files <- list.files(gene_folder, pattern = tp_pattern,
                          full.names = TRUE, ignore.case = TRUE)
      files <- files[grepl("\\.xlsx$", files, ignore.case = TRUE)]

      if (length(files) == 0) {
        cat("    [", tp_label, "] No files found — skipping.\n")
        next
      }

      # Read and filter to this patient group
      tp_data <- purrr::map_dfr(files, function(f) {
        df <- tryCatch(read_excel(f), error = function(e) {
          cat("    ERROR reading:", basename(f), "\n"); NULL
        })
        if (is.null(df)) return(NULL)
        required <- c("X", "Y", "Expression", "Cell_Name", "Color_Cell")
        if (!all(required %in% colnames(df))) {
          cat("    Missing columns in:", basename(f), "\n"); return(NULL)
        }
        df %>%
          transmute(
            X          = as.numeric(X),
            Y          = as.numeric(Y),
            Expression = as.numeric(Expression),
            Cell_Name  = as.character(Cell_Name),
            Color_Cell = as.character(Color_Cell),
            Filename   = basename(f),
            PatientNum = extract_patient_number(basename(f))
          ) %>%
          filter(!is.na(X), !is.na(Y), !is.na(Expression),
                 !is.na(PatientNum),
                 PatientNum >= pg_min, PatientNum <= pg_max)
      })

      if (is.null(tp_data) || nrow(tp_data) == 0) {
        cat("    [", tp_label, "] No data for group", pg_label, "— skipping.\n")
        next
      }

      n_pts  <- length(unique(tp_data$PatientNum))
      n_cells <- nrow(tp_data)

      subtitle <- sprintf("%s — %s   (%d patients, %s cells)",
                          tp_label, pg_label,
                          n_pts, format(n_cells, big.mark = ","))

      cat(sprintf("    [%s] %d patients, %s cells\n",
                  tp_label, n_pts, format(n_cells, big.mark = ",")))

      p <- build_density_scatter(
        df          = tp_data,
        title_txt   = paste(gene_name, "\u2013 density"),
        subtitle_txt = subtitle,
        global_xlim = gs$xlim,
        global_ylim = gs$ylim,
        ct_mean_min = gs$ct_mean_min,
        ct_mean_max = gs$ct_mean_max
      )

      if (!is.null(p)) {
        page_key <- paste0(tp_label, "_", pg_label)
        pdf_pages[[page_key]] <- p
      }
    }  # end timepoint loop

    # --------------------------------------------------------
    # Save PDF for this gene × patient group
    # --------------------------------------------------------

    if (length(pdf_pages) == 0) {
      cat("  -> No plots for", pg_label, "— PDF not written.\n"); next
    }

    pdf_path <- file.path(gene_out_dir,
                          paste0(gene_name, "_", pg_label, ".pdf"))

    pdf(pdf_path, width = 8, height = 7, useDingbats = FALSE)
    for (plt in pdf_pages) print(plt)
    dev.off()

    cat(sprintf("  -> PDF saved: %s  (%d pages)\n",
                pdf_path, length(pdf_pages)))

  }  # end patient group loop

}  # end gene loop

cat("\n#################################################\n")
cat("ALL ANALYSES COMPLETE!\n")
cat("#################################################\n")
