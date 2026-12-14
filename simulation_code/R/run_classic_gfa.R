library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)
library(GWASBrewer)
library(GFA)

# --- start time for runtime measurement ---
start_time <- Sys.time()

# --- read snakemake inputs ---
seed <- snakemake@params[["seed"]]
set.seed(seed)

trt_dat_file <- snakemake@input[["trait_dat"]]
ld_ref <- snakemake@input[["ld_ref"]]

N_ppl_gwas <- snakemake@params[["N_ppl_gwas"]]  # probably save to avoid keep passing this

out_file_fit <- snakemake@output[["gfa_fit"]]
out_file_F_mats <- snakemake@output[["gfa_heatmaps"]]

# --- load data ---
dat <- readRDS(trt_dat_file)
n_trait <- length(dat$pheno_sd)

ld_ref <- readRDS(ld_ref)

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

# --- fit classic gfa ---
Z_hat = with(dat, beta_hat/s_estimate)
ix <- sim_ld_prune(dat, R_LD = ld_ref$R_LD, r2_thresh = 0.01)

print(paste('fitting regular gfa, using ld pruning, we passed',length(ix),'variants to gfa'),quote=FALSE)
Z_hat_indep <- Z_hat[ix,]

fit_classic <- gfa_fit(Z_hat = Z_hat_indep,
                   N = rep(N_ppl_gwas, n_trait))
str(fit_classic,max.level=3)

p_classic <- cbind(fit_classic$F_hat,fit_classic$F_hat_single) %>%
  plot_factors(.) +
  scale_fill_gradient2(low = viridis(3)[1], high = viridis(3)[2], name = "Normalized\nEffect") +
  xlab("Factor") +
  ylab("Trait") +
  ggtitle(paste("Classic GFA Fit on",output_prefix))
p_classic

# look for what is L_hat_marginal
j <- 1

f_norm <- sqrt(sum(fit_classic$fit$F_pm[, j]^2))  # happens so f_hat = f_pm / norm(f_pm)
scaling_factor <- f_norm / fit_classic$scale[1]  # since we have LF^T, and f_hat normalized by dividing by norm, have to multiply L column by norm of factor.  then divide by scale, not clear on why they did that

f_norm
scaling_factor

all.equal(
  fit_classic$F_hat[, j],
  fit_classic$fit$F_pm[, j] / f_norm
)

all.equal(
  fit_classic$L_hat[, j],
  fit_classic$fit$L_pm[, j] * scaling_factor
)
# so L_hat_marginal = fit_classic$fit$L_pm[, j] * scaling_factor
L_hat_marg <- fit_classic$fit$L_pm[, j] * scaling_factor
plot(fit_classic$L_hat[,1], main = 'L_hat from GFA output')
plot(L_hat_marg, main = 'L_hat calculated from GFA scaling factor')

# --- compare the true to fitted factors ---
comp_facs <- min_norm(dat$F_mat,fit_classic$F_hat,single_trait_thresh=1)
print('comparing true to classic GFA fit:')
print(comp_facs$solution)

# get the comparison to go in the pdf output too
plot.new()
title("Compare true factors to classic GFA fit using min_norm()")

text(x = 0, y = 0.95,
     labels = paste(capture.output(print(comp_facs$solution)), collapse = "\n"),
     adj = c(0, 1),
     family = "mono",
     cex = 0.8
)

# get number of variants in pdf
message_text <- paste("Fitting regular GFA, using LD pruning, we passed",length(ix),"variants to GFA")

text(x = 0, y = 0.05,
     labels = message_text,
     adj = c(0, 0),
     cex = 0.8
)

# get elapsed time in pdf too
runtime_seconds <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
print(paste('we spent',round(runtime_seconds/60),'minutes running classic GFA'))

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

saveRDS(fit_classic,out_file_fit)

dev.off()
