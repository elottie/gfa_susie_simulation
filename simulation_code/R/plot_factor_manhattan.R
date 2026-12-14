library(data.table)
library(dplyr)
library(tidyr)
library(GFA)

# --- read in snakemake inputs ---
snp_loadings_file <- snakemake@input[["snp_loadings"]]
gb_inp_direc <- readRDS(snakemake@input[["eff_direc"]])
gb_inp_fac <- readRDS(snakemake@input[["eff_fac"]])
gfa_fit <- readRDS(snakemake@input[["gfa_fit"]])
true_F_mat <- readRDS(snakemake@input[["true_F_mat"]])$F_mat

out_file_manhatts <- snakemake@output[["fac_manhatts"]]

# --- read in data ---
# Read factor results; change the filename/separator as needed
snp_loadings <- read.table(snp_loadings_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

p_cols <- grep("^factor[0-9]+\\.log10p$", names(snp_loadings), value = TRUE)
stopifnot(length(p_cols) > 0L)

# Match factor causal SNPs to the same row-index axis used in your plots.
# This assumes gb_inp_direc$snp_ids is in the same order as dat$beta_hat.
stopifnot(identical(gb_inp_direc$snp_ids, gb_inp_fac$snp_ids))
stopifnot(length(gb_inp_direc$snp_ids) == nrow(snp_loadings))

# read in true F_mat and compare to fitted factors
comp_facs <- min_norm(true_F_mat,gfa_fit$F_hat,single_trait_thresh=1)
print('comparing true to input GFA fit:')
print(comp_facs$solution)

# create output pdf
pdf(out_file_manhatts, width = 8, height = 10)
# take everything after the first underscore and before .pdf
output_prefix <- sub("^[^_]*_(.*)\\.pdf$","\\1",out_file_manhatts)

# --- mark close-peaks structure ---
# somewhat unneccessarily, this code finds the upper and lower position of each pair and draws lines there (a range for each close-peak)
# we probably will just see one line on the facet plot because things are so small
# I just wanted to do this in case the close peaks somehow had high LD but were actually far apart (we would see both lines)

# One color per close-peak source, separate from factor-line colors
close_peak_colors <- c(
  direc = "#D55E00",
  fac   = "#0072B2"
)

# Parse the SNP list used for the plotting row-index axis
snp_parts <- strsplit(gb_inp_direc$snp_ids, ":", fixed = TRUE)
snp_chr <- vapply(snp_parts, `[`, character(1), 1L)
snp_pos <- as.numeric(vapply(snp_parts, `[`, character(1), 2))

# Collect both sides of each pair, retaining trait/factor assignment and the source of the pair.
collect_close_peaks <- function(pairs, source) {
  pairs <- as.data.frame(pairs)

  if (nrow(pairs) == 0L) {
    return(data.frame(
      trait_number = integer(),
      cs = character(),
      source = character()
    ))
  }

  cs <- unique(rbind(
    data.frame(trait_number = pairs$col_a, cs = pairs$cs_a),
    data.frame(trait_number = pairs$col_b, cs = pairs$cs_b)
  ))

  cs$source <- source
  cs
}

close_peak_info <- rbind(
  collect_close_peaks(gb_inp_direc$pairs, "direc"),
  collect_close_peaks(gb_inp_fac$pairs,   "fac")
)

# Parse credible-set intervals
close_peak_parts <- strsplit(close_peak_info$cs, "|", fixed = TRUE)
close_peak_info$chr <- vapply(close_peak_parts, `[`, character(1), 2)
close_peak_info$lower <- as.numeric(vapply(close_peak_parts, `[`, character(1), 3))
close_peak_info$upper <- as.numeric(vapply(close_peak_parts, `[`, character(1), 4))

# Assign a color according to source
close_peak_info$color <- unname(close_peak_colors[close_peak_info$source])

# Map each interval to the first and last matching SNP row
close_peak_info$x_bounds <- lapply(seq_len(nrow(close_peak_info)), function(j) {
  rows <- which(
    snp_chr == close_peak_info$chr[j] &
      snp_pos >= close_peak_info$lower[j] &
      snp_pos <= close_peak_info$upper[j]
  )
  if (length(rows)) range(rows) else numeric(0)
})

print(close_peak_info)

# --- factor Manhattan plots ---

# Reshape factor log10-p values for plotting
plot_dat <- snp_loadings %>%
  mutate(row_id = row_number()) %>%
  pivot_longer(
    cols = all_of(p_cols),
    names_to = "factor_number",
    names_pattern = "factor(\\d+)\\.log10p",
    values_to = "log10p"
  ) %>%
  mutate(
    factor_number = as.integer(factor_number),
    plot_position = row_id,
    logp = log10p  # Assume log10p is already -log10(p)
  )

# match order of factors to true factors ---
# the columns of the loadings file are in the order of the gfa fit, but we want the order of the true factors
# Plot in true-factor order
#plot_order <- comp_facs$solution[order(comp_facs$solution$true_ix), , drop = FALSE]
# plot in order of decr match score
plot_order <- comp_facs$solution[order(comp_facs$solution$match_score, decreasing = TRUE, na.last = TRUE),,drop = FALSE]

n_plots <- nrow(plot_order)

# Significance threshold
sig_thresh <- -log10(5e-8)

par(
  mfrow = c(5, 2),
  mar = c(2.3, 4.3, 1.5, 1),
  oma = c(3, 1, 3, 0),
  las = 1
)

plots_per_page <- 10

for (i in seq_len(n_plots)) {
  true_factor_number <- plot_order$true_ix[i]
  fit_factor_number <- plot_order$est_ix[i]

  panel <- ((i - 1L) %% plots_per_page) + 1L
  page_start <- ((i - 1L) %/% plots_per_page) * plots_per_page
  panels_this_page <- min(plots_per_page, n_plots - page_start)

  unmatched <- is.na(fit_factor_number)

  panel_title <- sprintf(
    "True Factor %d (Fit Factor %s, match_score = %s)",
    true_factor_number,
    if (unmatched) "NA" else as.character(fit_factor_number),
    if (is.na(plot_order$match_score[i])) {
      "NA"
    } else {
      sprintf("%.4f", plot_order$match_score[i])
    }
  )

  if (unmatched) {
    # Empty panel for a true factor with no fitted match
    plot(
      NA_real_, NA_real_,
      type = "n",
      xlim = c(1, max(2, nrow(snp_loadings))),
      ylim = c(0, sig_thresh + 1),
      xlab = "",
      ylab = "",
      main = panel_title,
      axes = FALSE
    )
  } else {
    d <- plot_dat %>%
      filter(factor_number == fit_factor_number)

    plot(
      d$plot_position,
      d$logp,
      pch = 16,
      cex = 0.7,
      xlab = "",
      ylab = "",
      main = panel_title,
      axes = FALSE
    )
  }

  if (!unmatched) {
    # Traits with nonzero loadings on this factor
    active_traits <- which(true_F_mat[, true_factor_number] != 0)

    # Direct close peaks belonging to those traits
    close_peak_bounds_direc <- unlist(
      close_peak_info$x_bounds[
        close_peak_info$source == "direc" &
          close_peak_info$trait_number %in% active_traits
      ],
      use.names = FALSE
    )

    print(close_peak_bounds_direc)

    if (length(close_peak_bounds_direc)) {
      abline(
        v = unique(close_peak_bounds_direc),
        col = close_peak_colors[["direc"]],
        lty = 3,
        lwd = 3
      )
    }

    # Factor close peaks belonging to this factor
    close_peak_bounds_fac <- unlist(
      close_peak_info$x_bounds[
        close_peak_info$source == "fac" &
          close_peak_info$trait_number == true_factor_number
      ],
      use.names = FALSE
    )

    print(close_peak_bounds_fac)

    if (length(close_peak_bounds_fac)) {
      abline(
        v = unique(close_peak_bounds_fac),
        col = close_peak_colors[["fac"]],
        lty = 3,
        lwd = 3
      )
    }

    # Draw significance threshold line
    abline(h = sig_thresh, lty = 2, col = "red")
  }

  axis(2)
  box()

  # Show the x-axis if there is no further panel below this one
  if (panel + 2L > panels_this_page) {
    axis(1)
  }

  # One legend per page, placed in its first panel
  if (panel == 1L) {
    legend(
      "topright",
      legend = c(
        "Factor close peaks",
        "Direct-effect close peaks"
      ),
      col = c(
        close_peak_colors[["fac"]],
        close_peak_colors[["direc"]]
      ),
      lty = c(3, 3),
      lwd = 3,
      cex = 0.6,
      bty = "n"
    )
  }

  # Add outer labels before moving to the next page
  if (panel == plots_per_page || i == n_plots) {
    mtext("Variant index", side = 1, outer = TRUE, line = 1)
    mtext(
      expression(-log[10](p)),
      side = 2,
      outer = TRUE,
      line = 0
    )
    mtext(
      paste0("Simulated Factor Manhattans:  ", output_prefix),
      side = 3,
      outer = TRUE,
      line = 1,
      font = 2
    )
  }
}

dev.off()
