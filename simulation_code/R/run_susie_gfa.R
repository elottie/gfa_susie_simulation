library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)
library(GWASBrewer)
library(GFA)
library(susieR)

# --- start time for runtime measurement ---
start_time <- Sys.time()

# --- read snakemake inputs ---
seed <- snakemake@params[["seed"]]
set.seed(seed)

trt_dat_file <- snakemake@input[["trait_dat"]]
ld_ref <- snakemake@input[["ld_ref"]]

N_ppl_gwas <- snakemake@params[["N_ppl_gwas"]]  # probably save to avoid keep passing this
susie_pip <- as.numeric(snakemake@params[["susie_pip"]])
susie_cutoff <- as.numeric(snakemake@params[["susie_cutoff"]])

out_file_fit <- snakemake@output[["gfa_fit"]]
out_file_F_mats <- snakemake@output[["gfa_heatmaps"]]

# --- load data ---
dat <- readRDS(trt_dat_file)
n_trait <- length(dat$pheno_sd)

ld_ref <- readRDS(ld_ref)

susie_cutoff_z <- qnorm(susie_cutoff / 2, lower.tail = FALSE)

# create output pdf
pdf(out_file_F_mats, width = 8, height = 10)
# take everything after the first underscore and before .pdf
output_prefix <- sub("^[^_]*_(.*)\\.pdf$","\\1",out_file_F_mats)

print(paste('we are working on analysis:',output_prefix),quote=FALSE)

# --- visualize true factor structure ---
p_true <- dat$F_mat %>%
    GFA:::norm_cols() %>%
    with(., A) %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2], name = "Normalized\nEffect") +
  xlab("Mediator") +
  ylab("Trait") +
  ggtitle(paste("True Factor Structure on",output_prefix)) +
  #scale_x_discrete(position = "top")+
  theme(axis.text.x = element_text(angle = 0),
           panel.background = element_rect(fill = "white"),
           axis.ticks = element_blank(), 
    axis.text = element_text(size = 12),
    title = element_text(size = 20),
        legend.position = "none")
p_true

# --- fit susie gfa ---

# run susie per trait ---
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

# should L be altered???  I think regular susie assumes 1-10 true causal eff

# ALTER, default skip_z = 3, make genome-wide sig z now (5.4513)
susie_per_trait <- GFA:::run_susie_per_trait(dat$beta_hat, dat$s_estimate, ld_ref$R_LD,
                               n = N_ppl_gwas, L = 10, skip_z = susie_cutoff_z, ncores = 1)
#   susie_per_trait$cs                      # credible sets, per trait
#   colSums(susie_per_trait$pip > 0.5)      # variants with PIP > 0.5 per trait
#
# Optional sanity check against the truth, if your simulation object stores the
# true joint effects (I believe the element is dat_fixed$beta_joint, J x T; adjust the
# name if yours differs):
truth <- lapply(seq_len(ncol(dat$beta_joint)), function(t) which(dat$beta_joint[, t] != 0))
for (t in seq_along(truth)) {
  cs_t <- subset(susie_per_trait$cs, trait == colnames(susie_per_trait$pip)[t])
  covered <- vapply(truth[[t]], function(v) any(vapply(cs_t$members, function(m) v %in% m, TRUE)), TRUE)
  cat(colnames(susie_per_trait$pip)[t], ": ", sum(covered), "/", length(truth[[t]]),
      " true causal variants in a credible set; ", nrow(cs_t), " sets total\n", sep = "")
}

# collect top snps from each credible set. For now ignore how big the pip is for the top snp
# alternate: collect all snps with pip > C

#ix <- unique(sort(susie_per_trait$cs$lead))
#R_ix <- GWASBrewer::sim_extract_ld(dat_fixed = dat_fixed, index = ix, R_LD = ld_mat_list)

a <- apply(susie_per_trait$pip, 1, max)
ix <- which(a > susie_pip) # threshold chosen based on number of variants. using 0.5 gives 44 variants. this gives 222 which seemed like a good number to test with.
print(paste('we are giving variants w/ pip >', susie_pip, 'to gfa, length of variants:',length(ix)))

blocks <- dat$snp_info$block[ix]
R_ix <- lapply(unique(blocks), function(b){
  ixb <- ix[blocks == b]
  if(length(ixb) == 1){
    R <- matrix(1, nrow = 1, ncol = 1)
    rownames(R) <- ixb
    colnames(R) <- ixb
    return(R)
  }
  sim_extract_ld(dat = dat, index = ixb, R_LD = ld_ref$R_LD)
})

# whitening ---
w <- GFA:::make_whitening(R_ix, keep_frac = 0)

fn  <- GFA:::susie_ebnm_fn(w$design, L = 10)

Z_hat <- dat$beta_hat / dat$se_beta_hat
Z <- lapply(unique(blocks), function(b){
  ixb <- ix[blocks == b]
  Z_hat[ixb,]
})

Zwhitened <- Map(function(W, z){ W %*% z}, w$W, Z)
Zwhitened <- Reduce(rbind, Zwhitened)

# fit gfa using susie solver for L ---
fit_susie <- gfa_fit(Z_hat = Zwhitened, N = rep(N_ppl_gwas, n_trait), params = list(ebnm_fn_L = fn))
str(fit_susie, max.level=3)

# construct scaled F_hat and L_hat ---
F_hat_marg <- matrix(data=NA,nrow=nrow(fit_susie$fit$F_pm),ncol=ncol(fit_susie$fit$F_pm))
L_hat_marg <- matrix(data=NA,nrow=nrow(fit_susie$fit$L_pm),ncol=ncol(fit_susie$fit$L_pm))

for (j in 1:ncol(fit_susie$fit$F_pm)){
  f_norm <- sqrt(sum(fit_susie$fit$F_pm[, j]^2))  # happens so f_hat = f_pm / norm(f_pm)
  scaling_factor <- f_norm / fit_susie$scale[1]  # since we have LF^T, and f_hat normalized by dividing by norm, have to multiply L column by norm of factor.  then divide by scale, not clear on why they did that
  # so L_hat_marginal = fit_susie$fit$L_pm[, j] * scaling_factor
  L_hat_marg[,j] <- fit_susie$fit$L_pm[, j] * scaling_factor
  F_hat_marg[,j] <- fit_susie$fit$F_pm[, j] / f_norm
}

plot(L_hat_marg[,1], main='L_hat calculated from GFA scaling factor')

p_susie <- F_hat_marg %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2], name = "Normalized\n Effect") +
  xlab("Factor") +
  ylab("Trait") +
  ggtitle(paste("SuSiE GFA Fit on",output_prefix))
p_susie

# --- compare the true to fitted factors ---
comp_facs <- min_norm(dat$F_mat,fit_susie$F_hat,single_trait_thresh=1)
print('comparing true to susie GFA fit:')
print(comp_facs$solution)

# get the comparison to go in the pdf output too
plot.new()
title("Compare true factors to SuSiE GFA fit using min_norm()")

text(x = 0, y = 0.95,
     labels = paste(capture.output(print(comp_facs$solution)), collapse = "\n"),
     adj = c(0, 1),
     family = "mono",
     cex = 0.8
)

# get number of variants in pdf
message_text <- paste("Fitting SuSiE GFA, using variants from susie_per_trait w/ pip >",susie_pip,"0.5, we passed",length(ix),"variants to GFA")

text(x = 0, y = 0.05,
     labels = message_text,
     adj = c(0, 0),
     cex = 0.8
)

# get elapsed time in pdf too
runtime_seconds <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
print(paste('we spent',round(runtime_seconds/60),'minutes running SuSiE GFA'))

runtime_text <- sprintf("Total runtime: %.1f minutes (%.1f seconds)",
			runtime_seconds / 60,
			runtime_seconds
		       )

text(
     x = 0, y = 0.01,
     labels = runtime_text,
     adj = c(0, 0),
     cex = 0.8
)

saveRDS(fit_susie,out_file_fit)

dev.off()
