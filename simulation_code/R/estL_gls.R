library(dplyr)
library(purrr)
library(stringr)
library(data.table)
library(GFA)

# --- read snakemake input ---
dat <- readRDS(snakemake@input[["trait_dat"]])
gfa_fit <- readRDS(snakemake@input[["gfa_fit"]])

out_file_loadings <- snakemake@output[["snp_loadings"]]

# --- get Z ---
#List of 20
# $ beta_hat   : num [1:1026097, 1:20] -0.0514 -0.0172 0.0219 0.0212 0.0163 ...
# $ se_beta_hat: num [1:1026097, 1:20] 0.0533 0.064 0.0179 0.0179 0.0176 ...
Z_hat <- dat$beta_hat / dat$se_beta_hat
R <- dat$R

# --- gls stuff ---
S <- matrix(1, nrow = nrow(Z_hat), ncol = ncol(Z_hat))
# this does not use info from other snps, so ok to run on all data like this instead of split by chr
gls_sol <- GFA:::loadings_gls(Z_hat, S, R, gfa_fit$F_hat)
gls_zscores <- gls_sol$L/gls_sol$S
gls_log10pvals <- -(log(2) + pnorm(-abs(gls_zscores),log.p = TRUE)) / log(10)
nf <- ncol(gfa_fit$F_hat)
res <- data.frame(cbind(gls_zscores, gls_log10pvals))
names(res) <- c(paste0("factor", 1:nf, ".z"), paste0("factor", 1:nf, ".log10p"))

# --- add back to some snp info: chrom, snp, ref, alt, gls_z, gls_p ---
#res <- bind_cols(data[,c("chrom", "snp", "REF", "ALT")], res)

# here add back chrom, ref, alt
# a bit clunky, but chrom, ref, and alt do not change by trait.  so just take the last iteration of them from last harmon object
#snps_dt <- data.table(chrom = harmon$chrom, snp = snps, ref = harmon$ref, alt = harmon$alt)
snps_dt <- data.table(snp = dat$snp_info$SNP, af = dat$snp_info$AF)
res <- bind_cols(snps_dt, res)
#saveRDS(res, file = out)
fwrite(res, file=out_file_loadings, sep="\t")
