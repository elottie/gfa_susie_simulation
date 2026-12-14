library(GWASBrewer)
library(dplyr)
library(tidyr)

# --- read snakemake inputs ---
seed <- snakemake@params[["seed"]]
set.seed(seed)

gb_inp_filename_fac <- snakemake@input[["eff_fac"]]
gb_inp_filename_direc <- snakemake@input[["eff_direc"]]
ld_ref <- snakemake@input[["ld_ref"]]
herit_obj <- snakemake@input[["herit_obj"]]
true_F_mat <- snakemake@input[["true_F_mat"]]

N_ppl_gwas <- as.numeric(snakemake@params[["N_ppl_gwas"]])

out_file_trt_manhats <- snakemake@output[["trait_manhatts"]]
out_file_trt_dat <- snakemake@output[["trait_dat"]]

# --- load data ---
gb_inp_fac <- readRDS(gb_inp_filename_fac)
gb_inp_direc <- readRDS(gb_inp_filename_direc)

pi_L <- gb_inp_fac$pi
pi_theta <- gb_inp_direc$pi
str(pi_L)
str(pi_theta)

n_fac <- ncol(pi_L)
n_trait <- ncol(pi_theta)

ld_ref <- readRDS(ld_ref) 

# read in heritabilities so sim data can use them
met_dict <- readRDS(herit_obj)
herit <- met_dict$GREML_PC5_Herit  # need to NOT harcode this
h2_trait <- sample(herit, size = n_trait)

load(true_F_mat)

# create output pdf
pdf(out_file_trt_manhats, width = 8, height = 10)
# take everything after the first underscore and before .pdf
output_prefix <- sub("^[^_]*_(.*)\\.pdf$","\\1",out_file_trt_manhats)

# --- options ---
print('true_F_mat:')
print(true_F_mat)

dat <- sim_lf(
  F_mat = true_F_mat,
  N = N_ppl_gwas,
  J = nrow(pi_theta),
  h2_trait = h2_trait,
  omega = omega,               # heritability mediated by factors
  pi_L = pi_L,                 # factor-effect causal snp propositons
  pi_theta = pi_theta,         # direct-effect causal SNP proportions
  snp_effect_function_L = gb_inp_fac$snp_effect_function,
  snp_effect_function_theta = gb_inp_direc$snp_effect_function,
  R_LD = ld_ref$R_LD,             # jean made from metsim
  af = ld_ref$snp_info$AF,
  est_s = TRUE)
dat <- GWASBrewer:::calc_ld_scores(dat, ld_ref$R_LD)
str(dat)

saveRDS(dat,out_file_trt_dat)

# --- trait manhat plots to see if sim trait data looks like how we want ---

# mark factor structure ---
factor_colors <- hcl.colors(n_fac, palette = "Dark 3")

# Match factor causal SNPs to the same row-index axis used in your plots.
# This assumes gb_inp_direc$snp_ids is in the same order as dat$beta_hat.
stopifnot(identical(gb_inp_direc$snp_ids, gb_inp_fac$snp_ids))
stopifnot(length(gb_inp_direc$snp_ids) == nrow(dat$beta_hat))

factor_peaks <- as.data.frame(gb_inp_fac$selected)
factor_peaks$plot_position <- match(
  factor_peaks$id,
  gb_inp_direc$snp_ids
)
if (anyNA(factor_peaks$plot_position)) {
  warning("Some factor causal SNPs were not found in the plotting SNP list")
}
factor_peaks <- factor_peaks[!is.na(factor_peaks$plot_position),]

# mark close-peaks structure ---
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

# mark trait names and numbers ---
trait_names <- paste0("Trait ", seq_len(ncol(dat$beta_hat)))

# reshape gwasbrewer data for plotting ---
plot_dat <- dat$snp_info %>%
  mutate(row_id = row_number()) %>%
  bind_cols(
    as.data.frame(dat$beta_hat) %>%
      setNames(paste0("beta_", seq_len(ncol(dat$beta_hat)))),
    as.data.frame(dat$se_beta_hat) %>%
      setNames(paste0("se_", seq_len(ncol(dat$se_beta_hat))))
  ) %>%
  pivot_longer(
    cols = matches("^(beta|se)_"),
    names_to = c(".value", "trait_number"),
    names_pattern = "(beta|se)_(\\d+)"
  ) %>%
  mutate(
    trait = factor(
      paste0("Trait ", trait_number),
      levels = paste0("Trait ", seq_along(trait_names)),
      labels = trait_names
    ),
    z = beta / se,
    logp = -(log(2) + pnorm(-abs(z),log.p = TRUE)) / log(10)
  )

plot_dat <- plot_dat %>%
  mutate(plot_position = row_id)

# begin the plotting ---
# One stacked panel per trait
traits <- unique(plot_dat$trait)

# Significance threshold
# -log10p(5e^-8) = 7.301
sig_thresh <- 7.301

par(
  mfrow = c(5, 2),
  mar = c(2.3, 4.3, 1.5, 1),
  oma = c(3, 1, 3, 0),
  las = 1
)

plots_per_page <- 10
n_plots <- length(traits)

panel_titles <- paste0(
  trait_names,
  ":  n_cs_direc ", gb_inp_direc$N,
  ", h2 ", signif(h2_trait, 3)
)

for (i in seq_along(traits)) {
  tr <- traits[i]
  d <- plot_dat[plot_dat$trait == tr, ]

  # Trait column corresponding to this plot
  trait_number <- match(as.character(tr), trait_names)

  # Panel number within the current page: 1 through 10
  panel <- ((i - 1L) %% plots_per_page) + 1L

  # Bottom row on a full page: panels 9 and 10
  page_start <- ((i - 1L) %/% plots_per_page) * plots_per_page
  panels_this_page <- min(plots_per_page, n_plots - page_start)

  plot(
    d$plot_position,
    d$logp,
    pch = 16,
    cex = 0.7,
    xlab = "",
    ylab = "",
    main = panel_titles[trait_number],
    axes = FALSE
  )

  # factors affecting this trait ---
  active_factors <- which(true_F_mat[trait_number, ] != 0)

  # Significant SNP positions for this trait
  significant_positions <- d$plot_position[
    !is.na(d$logp) & d$logp > sig_thresh
  ]

  # Individual factor causal-SNP lines, only when significant
  for (k in active_factors) {
    positions <- factor_peaks$plot_position[factor_peaks$col == k]

    positions <- positions[positions %in% significant_positions]

    if (length(positions)) {
      abline(
        v = unique(positions),
        col = factor_colors[k],
        lty = 2,
        lwd = 1
      )
    }
  }

  # direct close peaks affecting this trait ---
  close_peak_bounds_direc <- unlist(close_peak_info$x_bounds[close_peak_info$source == "direc" & close_peak_info$trait_number == trait_number],use.names = FALSE)

  if (length(close_peak_bounds_direc)) {
    abline(
      v = unique(close_peak_bounds_direc),
      col = close_peak_colors[["direc"]],
      lty = 3,
      lwd = 3
    )
  }

  # factor close peaks belonging to factors affecting this trait ---
  close_peak_bounds_fac <- unlist(close_peak_info$x_bounds[close_peak_info$source == "fac" & close_peak_info$trait_number %in% active_factors],use.names = FALSE)

  if (length(close_peak_bounds_fac)) {
    abline(
      v = unique(close_peak_bounds_fac),
      col = close_peak_colors[["fac"]],
      lty = 3,
      lwd = 3
    )
  }

  # draw significance threshold line
  abline(h = sig_thresh, lty = 2, col = "red")

  axis(2)
  box()

 # Assumes a two-column panel layout:
  # show the x-axis if there is no further panel below this one
  if (panel + 2L > panels_this_page) {
    axis(1)
  }

  # One legend per page, placed in its first panel
  if (panel == 1L) {

    # Include only factors affecting traits shown on this page
    page_indices <- seq.int(
      page_start + 1L,
      page_start + panels_this_page
    )

    page_trait_numbers <- match(
      as.character(traits[page_indices]),
      trait_names
    )

    page_factors <- which(colSums(true_F_mat[page_trait_numbers, , drop = FALSE] != 0) > 0)

    legend(
      "topright",
      legend = c(
        paste("Factor", page_factors),
        "Factor close peaks",
        "Direct-effect close peaks"
      ),
      col = c(
        factor_colors[page_factors],
        close_peak_colors[["fac"]],
        close_peak_colors[["direc"]]
      ),
      lty = c(
        rep(2, length(page_factors)),
        3,
        3
      ),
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
      paste0("Simulated Trait Manhattans:  ",output_prefix),
      side = 3,
      outer = TRUE,
      line = 1,
      font = 2
    )
  }
}


dev.off()
