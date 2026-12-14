# --- source helper ---
source("R/helper_gwasbrewer_input.R")
options(warn=1)

# --- read snakemake inputs and output ----
cs_obj_dir <- snakemake@input[["cs_obj_dir"]]
ld_ref <- snakemake@input[["ld_ref"]]
cs_counts <- snakemake@input[["cs_counts"]]

out_file_eff_fac <- snakemake@output[["eff_fac"]]
out_file_eff_dir <- snakemake@output[["eff_direc"]]

# --- read snakemake params ---
seed <- snakemake@params[["seed"]]
set.seed(seed)

cs_obj_prefix <- snakemake@params[["cs_obj_prefix"]]

# assume we didn't detect all cs
detect_buffer <- snakemake@params[["detect_buffer"]]
# how many cs you want to act thru factors vs traits
# default 0.5, make 1 to make all cs thru facs or traits
prop_eff_thru_fac <- snakemake@params[["prop_eff_thru_fac"]]

n_trait = snakemake@params[["n_trait"]]
n_fac = snakemake@params[["n_fac"]]

# simulates not truly related traits getting pulled into same factor bc of ld
n_close_peaks_trait <- as.integer(snakemake@wildcards[["n_close_peaks_trait"]])
# simulates not truly related factors getting pulled into one factor bc of ld
n_close_peaks_fac <- as.integer(snakemake@wildcards[["n_close_peaks_fac"]])

# I was interested in making this a range of plausible vals
# in the future could be improved by using the real polygenicities
# or just looking up typical vals for metabolites
trait_polygenicity_range <- as.numeric(snakemake@params[["trait_polygenicity_range"]])
trait_polygenicity <- runif(n_trait, trait_polygenicity_range[1],trait_polygenicity_range[2])
# for now assume the polygenic proportions of factors are also drawn from the trait polygenicity range
fac_polygenicity <- runif(n_fac, trait_polygenicity_range[1],trait_polygenicity_range[2])

# --- load data ---
# load credible sets and their relationships
ld_ref <- readRDS(ld_ref)
cs_pool <- load_cs_pool(
  dir = cs_obj_dir,
  prefix = cs_obj_prefix,
  chrs = 1:22,
  r2_min = 0.05,
  ref_info = ld_ref$snp_info
)

# load object of credible sets per traits for each of causal eff funcs
n_cs <- readRDS(cs_counts)

# sample polygenicity from the range

# --- make causal eff func ---
n_causal_fn_fac <- function(n_col) {
    samp_cs <- sample(n_cs, size = n_trait, replace = TRUE)
    samp_fac_cs <- samp_cs * detect_buffer * prop_eff_thru_fac
    
    total_fac_cs <- sum(samp_fac_cs)

    # assign the total cs allocated to factors among factors w/ poisson w/ mean of n_fac_cs/n_facs
    # pmax ensures all factors have at least 1 cs
    # would be a problem if you only want dir eff (prop_eff_thru_fac = 0), but in that case, you just omit n_causal_fn_fac and set pi_L = 0 anyway
    n_fac_cs <- pmax(rpois(n_col, total_fac_cs/n_col), 1)

    return(n_fac_cs)
}

n_causal_fn_dir <- function(n_col) {
    samp_cs <- sample(n_cs, size = n_col, replace = TRUE)
    samp_direc_cs <- samp_cs * detect_buffer * (1 - prop_eff_thru_fac)
    
    # assign the cs allocated to each trait back to each trait w/ poisson w/ mean of the num of cs alloc to that trait
    # just inducing some randomness
    # pmax ensures all traits have at least 1 cs
    n_dir_cs <- pmax(rpois(n_col, samp_direc_cs), 1)

    return(n_dir_cs)
}

# --- make gwasbrewer inputs ---
# we need two gwasbrewer input objects, one for factor effects, and one for direct effects
# factor effects
gb_inp_poly_fac <- make_gwasbrewer_inputs(
  cs_pool = cs_pool,
  n_col = n_fac,  # num facs
  n_causal_fn = n_causal_fn_fac,
  n_close = n_close_peaks_fac,
  snp_ids = ld_ref$snp_info$SNP,
  seed = seed,
  polygenic_pi = 1000/nrow(ld_ref$snp_inf),
  polygenic_proportion = fac_polygenicity
)
# direct effects
gb_inp_poly_dir <- make_gwasbrewer_inputs(
  cs_pool = cs_pool,
  n_col = n_trait,  # num traits
  n_causal_fn = n_causal_fn_dir,
  n_close = n_close_peaks_trait,  
  snp_ids = ld_ref$snp_info$SNP,
  seed = seed,
  polygenic_pi = 1000/nrow(ld_ref$snp_inf),
  polygenic_proportion = trait_polygenicity,
  exclude_cs = gb_inp_poly_fac$cs_key  # make sure to exclude cs used for factor effects
)

str(gb_inp_poly_fac)
str(gb_inp_poly_dir)

# --- save inputs ---
saveRDS(gb_inp_poly_fac,out_file_eff_fac)
saveRDS(gb_inp_poly_dir,out_file_eff_dir)
