library(GWASBrewer)
library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)
library(GFA)
library(susieR)
library(Matrix)

set.seed(123)

# --- read gb input data obj ---
gb_inp_string <- '20Trt_5Fac_FacProp0.5_NClose4_Poly0.7'
#gb_inp_string <- "20Trt_FacProp0_NClose4_Poly0.5"
gb_inp_filename_fac <- paste0('GBInp_',gb_inp_string,'_Fac.RDS')
gb_inp_filename_dir <- paste0('GBInp_',gb_inp_string,'_Dir.RDS')
gb_inp_fac <- readRDS(gb_inp_filename_fac)
gb_inp_dir <- readRDS(gb_inp_filename_dir)
pi_L <- gb_inp_fac$pi
pi_theta <- gb_inp_dir$pi
str(pi_L)
str(pi_theta)
K <- ncol(pi_L)
M <- ncol(pi_theta)

ref <- readRDS("/nfs/turbo/sph-jvmorr/GFA_susie/simulation/metab_susie/ld_ref/metsim_ld_ref_1M.RDS") 

# read in heritabilities so sim data can use them
met_dict <- readRDS("metDict.RDS")
herit <- met_dict$GREML_PC5_Herit
h2_trait <- sample(herit, size = M)

pdf(paste0("Rplots_",gb_inp_string,".pdf"), width = 8, height = 10)

# --- options ---
# specify true facs

# no facs:
#F_mat = matrix(0, nrow = M, ncol = 2)
#omega = rep(0, M)
#pi_L = 0
#unspecificed effect func for pi_L

# 5 facs (complex example from vignette):
# sampling function
g_F <- function(n){runif(n, -1, 1)}
# number of traits affected by each factor
# NOT ANYMORE pasted from output of example_polygenic_complex.R, must change
nz_factor <- pmin(rpois(K, 5)+1, M)
# proportion of trait variance explained by factors
omega <- runif(n=M, 0.5, 1)
# heritability of each factor
h2_factor <- runif(n=K, 0.5, 1)
done <- FALSE
while(!done){
  #cat("going..")
  myF <- generate_random_F(K = K, M = M, g_F = g_F, 
                         nz_factor = nz_factor, omega = omega, 
                         h2_trait = h2_trait)
  x <- rowSums(myF^2)
  if(all(x > 0)) done <- TRUE
}

dat <- sim_lf(
  F_mat = myF,
  N = 10000,
  J = nrow(pi_theta),
  h2_trait = h2_trait,
  omega = omega,        # No heritability mediated by factors
  pi_L = pi_L,                 # Placeholder; factor effects are inactive
  pi_theta = pi_theta,          # Direct-effect causal SNP proportions
  snp_effect_function_L = gb_inp_fac$snp_effect_function,
  snp_effect_function_theta = gb_inp_dir$snp_effect_function,
  R_LD = ref$R_LD,          # jean made from metsim
  af = ref$snp_info$AF,
  est_s = TRUE)
dat <- GWASBrewer:::calc_ld_scores(dat, ref$R_LD)
str(dat)

# visualize true factor structure
p <- dat$F_mat %>%
    GFA:::norm_cols() %>%
    with(., A) %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2], name = "Normalized\nEffect") +
  xlab("Mediator") +
  ylab("Trait") +
  #ggtitle("Mediator Network") +
  #scale_x_discrete(position = "top")+
  theme(axis.text.x = element_text(angle = 0),
           panel.background = element_rect(fill = "white"),
           axis.ticks = element_blank(), 
    axis.text = element_text(size = 12),
    title = element_text(size = 20),
        legend.position = "none")
p

# --- trait manhat plots to see if looks like how we want ---
# make the plotting data
stopifnot(
  nrow(dat$beta_hat) == nrow(dat$snp_info),
  all(dim(dat$beta_hat) == dim(dat$se_beta_hat))
)

trait_names <- colnames(dat$beta_hat)
if (is.null(trait_names)) {
  trait_names <- paste0("Trait ", seq_len(ncol(dat$beta_hat)))
}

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

# added extra code, this plots the upper and lower bound of the pairs region so we can see close peaks
#stopifnot(length(gb_inp$snp_ids) == nrow(dat$beta_hat))

# Extract chromosome and position from "1:777957:G:A"
snp_parts <- strsplit(gb_inp_dir$snp_ids, ":", fixed = TRUE)

snp_chr <- vapply(snp_parts, `[`, character(1), 1L)
snp_pos <- as.numeric(vapply(snp_parts, `[`, character(1), 2L))

# Collect both sides of each pair, keeping their trait assignments
pairs <- as.data.frame(gb_inp_dir$pairs)

cs <- unique(rbind(
  data.frame(trait_number = pairs$col_a, cs = pairs$cs_a),
  data.frame(trait_number = pairs$col_b, cs = pairs$cs_b)
))

cs_parts <- strsplit(cs$cs, "|", fixed = TRUE)

cs$chr <- vapply(cs_parts, `[`, character(1), 2L)
cs$lower <- as.numeric(vapply(cs_parts, `[`, character(1), 3L))
cs$upper <- as.numeric(vapply(cs_parts, `[`, character(1), 4L))

# Map each interval to the first and last matching SNP row
cs$x_bounds <- lapply(seq_len(nrow(cs)), function(j) {
  rows <- which(
    snp_chr == cs$chr[j] &
      snp_pos >= cs$lower[j] &
      snp_pos <= cs$upper[j]
  )

  if (length(rows)) range(rows) else numeric(0)
})

# now begin the plotting
## One stacked panel per trait
traits <- unique(plot_dat$trait)

## Significance threshold
threshold <- -log10(0.05 / nrow(dat$snp_info))

## Save current graphics settings and restore them afterward
old_par <- par(no.readonly = TRUE)
on.exit(par(old_par))

par(
  mfrow = c(5, 2),
  mar = c(2.3, 4.3, 1.5, 1),
  oma = c(3, 1, 3, 0),
  las = 1
)

plots_per_page <- 10L
n_plots <- length(traits)

panel_titles <- paste0(
  trait_names,
  ":  n_cs ", gb_inp_dir$N,
  ", h2 ", signif(h2_trait, 3)
)

for (i in seq_along(traits)) {
  tr <- traits[i]
  d <- plot_dat[plot_dat$trait == tr, ]

  # Trait column corresponding to this plot
  trait_number <- match(as.character(tr), trait_names)

  # Panel number within the current page: 1 through 10
  panel <- ((i - 1L) %% plots_per_page) + 1L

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

  bounds <- unlist(
    cs$x_bounds[cs$trait_number == trait_number],
    use.names = FALSE
  )

  if (length(bounds)) {
    abline(v = unique(bounds), col = "blue", lty = 3, lwd = 1)
  }

  axis(2)
  box()

  # Bottom row on a full page: panels 9 and 10
  page_start <- ((i - 1L) %/% plots_per_page) * plots_per_page
  panels_this_page <- min(plots_per_page, n_plots - page_start)

  # No further plot below this panel in its column
  if (panel + 2L > panels_this_page) {
    axis(1)
  }

  abline(h = threshold, lty = 2, col = "red")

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
      paste0("Simulated Trait Manhattans:  ",gb_inp_string),
      side = 3,
      outer = TRUE,
      line = 1,
      font = 2
    )
  }
}


#fit regular gfa

Z_hat = with(dat, beta_hat/s_estimate)
ix <- sim_ld_prune(dat, R_LD = ref$R_LD, r2_thresh = 0.01)
Z_hat_indep <- Z_hat[ix,]

fit_toy <- gfa_fit(Z_hat = Z_hat_indep,
                   N = rep(10000, M))

p_reg <- cbind(fit_toy$F_hat,fit_toy$F_hat_single) %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2]) +
  xlab("Factor") +
  ylab("Trait") +
  ggtitle("Regular GFA Fit on Close-Peak Data")
p_reg

# look for what is L_hat_marginal
j <- 1

f_norm <- sqrt(sum(fit_toy$fit$F_pm[, j]^2))  # happens so f_hat = f_pm / norm(f_pm)
scaling_factor <- f_norm / fit_toy$scale[1]  # since we have LF^T, and f_hat normalized by dividing by norm, have to multiply L column by norm of factor.  then divide by scale, not clear on why they did that

f_norm
scaling_factor

all.equal(
  fit_toy$F_hat[, j],
  fit_toy$fit$F_pm[, j] / f_norm
)

all.equal(
  fit_toy$L_hat[, j],
  fit_toy$fit$L_pm[, j] * scaling_factor
)
# so L_hat_marginal = fit_toy$fit$L_pm[, j] * scaling_factor
L_hat_marg <- fit_toy$fit$L_pm[, j] * scaling_factor
plot(L_hat_marg)
plot(fit_toy$L_hat[,1])

comp_facs <- min_norm(myF,fit_toy$F_hat,single_trait_thresh=1)
print('compare true to regular GFA fit:')
print(comp_facs$solution)

# susie part ---

# Step 1: run SuSiE-RSS on each trait separately, one LD block at a time.
#
# Inputs
#   beta_hat, se : J x T matrices (dat_fixed$beta_hat, dat_fixed$s_estimate)
#   ld_list      : list of LD (correlation) matrices, one per block, in the same
#                  variant order as the rows of beta_hat (ld_mat_list)
#   n            : GWAS sample size (50000 in the simulation)
#
# Output (list)
#   pip   : J x T matrix of per-variant PIPs (0 for blocks that were skipped)
#   cs    : data.frame with one row per credible set, per trait
#           (trait, block, cs, size, min_abs_corr, lead, lead_pip, members)
#           `lead` and `members` are row indices into beta_hat
#   fits  : per-trait list of per-block susie fits (only if keep_fits = TRUE)
#
# Notes
#   * Blocks whose strongest |z| is below `skip_z` are not fitted (PIPs set to 0).
#     This is a speed shortcut; set skip_z = 0 to fit every block. Because the
#     union over traits is taken later, a block skipped for one trait is still
#     picked up if it matters for another.
#   * estimate_residual_variance = FALSE is susie_rss's default and is kept
#     explicit here. With z-scores plus the population LD this is the safe choice.
#   * L is the maximum number of effects per block, not per genome.

# ---------------------------------------------------------------------------

# Usage with the GWASBrewer simulation

#

# should L be altered???

print('going to susie part now')

res1 <- GFA:::run_susie_per_trait(dat$beta_hat, dat$s_estimate, ref$R_LD,
                               n = 10000, L = 10, ncores = 1)
#   res1$cs                      # credible sets, per trait
#   colSums(res1$pip > 0.5)      # variants with PIP > 0.5 per trait
#
# Optional sanity check against the truth, if your simulation object stores the
# true joint effects (I believe the element is dat_fixed$beta_joint, J x T; adjust the
# name if yours differs):
   truth <- lapply(seq_len(ncol(dat$beta_joint)), function(t) which(dat$beta_joint[, t] != 0))
   for (t in seq_along(truth)) {
     cs_t <- subset(res1$cs, trait == colnames(res1$pip)[t])
     covered <- vapply(truth[[t]], function(v) any(vapply(cs_t$members, function(m) v %in% m, TRUE)), TRUE)
     cat(colnames(res1$pip)[t], ": ", sum(covered), "/", length(truth[[t]]),
         " true causal variants in a credible set; ", nrow(cs_t), " sets total\n", sep = "")
   }


# collect top snps from each credible set. For now ignore how big the pip is for the top snp
   # alternate: collect all snps with pip > C

#ix <- unique(sort(res1$cs$lead))
#R_ix <- GWASBrewer::sim_extract_ld(dat_fixed = dat_fixed, index = ix, R_LD = ld_mat_list)

a <- apply(res1$pip, 1, max)
ix <- which(a > 0.5) # threshold chosen based on number of variants. using 0.5 gives 44 variants. this gives 222 which seemed like a good number to test with.
print(paste('length of variants w/ pip > 0.5:',length(ix)))
blocks <- dat$snp_info$block[ix]
R_ix <- lapply(unique(blocks), function(b){
  ixb <- ix[blocks == b]
  if(length(ixb) == 1){
    R <- matrix(1, nrow = 1, ncol = 1)
    rownames(R) <- ixb
    colnames(R) <- ixb
    return(R)
  }
  sim_extract_ld(dat = dat, index = ixb, R_LD = ref$R_LD)
})

# whitening --

w <- GFA:::make_whitening(R_ix, keep_frac = 0)
fn  <- GFA:::susie_ebnm_fn(w$design, L = 10)
Z <- lapply(unique(blocks), function(b){
  ixb <- ix[blocks == b]
  Z_hat[ixb,]
})
Zwhitened <- Map(function(W, z){ W %*% z}, w$W, Z)
Zwhitened <- Reduce(rbind, Zwhitened)
fit1 <- gfa_fit(Z_hat = Zwhitened, N = rep(10000, M), params = list(ebnm_fn_L = fn))

# construct scaled F_hat and L_hat
F_hat_marg <- matrix(data=NA,nrow=nrow(fit1$fit$F_pm),ncol=ncol(fit1$fit$F_pm))
L_hat_marg <- matrix(data=NA,nrow=nrow(fit1$fit$L_pm),ncol=ncol(fit1$fit$L_pm))

for (j in 1:ncol(fit1$fit$F_pm)){
  f_norm <- sqrt(sum(fit1$fit$F_pm[, j]^2))  # happens so f_hat = f_pm / norm(f_pm)
  scaling_factor <- f_norm / fit1$scale[1]  # since we have LF^T, and f_hat normalized by dividing by norm, have to multiply L column by norm of factor.  then divide by scale, not clear on why they did that

  # so L_hat_marginal = fit1$fit$L_pm[, j] * scaling_factor
  L_hat_marg[,j] <- fit1$fit$L_pm[, j] * scaling_factor

  F_hat_marg[,j] <- fit1$fit$F_pm[, j] / f_norm
}

plot(L_hat_marg[,1])

comp_facs <- min_norm(myF,fit1$F_hat,single_trait_thresh=1)
print('compare true to susie GFA fit:')
print(comp_facs$solution)

p_whiten <- F_hat_marg %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2]) +
  xlab("Factor") +
  ylab("Trait") +
  ggtitle("Whitened GFA Fit on Close-Peak Data (Questionable SuSiE conv)")

p_whiten

dev.off()
