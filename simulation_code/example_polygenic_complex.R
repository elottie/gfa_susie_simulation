source("build_gwasbrewer_input_polygenic.R")
options(warn=1)

# --- options ----
seed <- 123
set.seed(seed)

# assume we didn't detect all cs
buffer <- 1.5
# how many cs you want to act thru factors vs traits
# default 0.5, make 1 to make all cs thru facs or traits
factor_fraction <- 0.5

# set number of traits or facts
# let K = 3 factors for example
K <- 5
# let M = 20 traits for example
M <- 20

n_close <- 4

# 0.5 too high
polygen_prop <- 0.7

# --- load data ---
# load credible sets and their relationships
ref <- readRDS("/nfs/turbo/sph-jvmorr/GFA_susie/simulation/metab_susie/ld_ref/metsim_ld_ref_1M.RDS")
pool <- load_cs_pool(
  dir = "/nfs/turbo/sph-jvmorr/GFA_susie/simulation/metab_susie/credible_set_info/cs_objects/",
  prefix = "metsim_2022.susie.all_in.pval5e-8",
  chrs = 1:22,
  r2_min = 0.05,
  ref_info = ref$snp_info
)

n_cs <- readRDS("../credible_set_counts.RDS")

# --- make causal eff func ---
# number of traits affected by each factor
#nz_factor <- pmin(rpois(nfactor, 5)+1, ntrait)

n_causal_fn_fac <- function(n_col) {
    x <- sample(n_cs, size = 20, replace = TRUE)  # sample 20 traits, hardcoded and must change
    x <- ceiling(x*buffer*factor_fraction)
    
    n_fac_cs <- sum(x)

    # assign the total cs allocated to factors among factors w/ poisson w/ mean of n_fac_cs/n_facs
    return(rpois(n_col,n_fac_cs/n_col))
}
n_causal_fn_fac(K)
stopifnot(all(n_causal_fn_fac(K) > 0))

#n_causal_fn_fac <- function(n_col) {
#    x <- sample(n_cs, size = n_col, replace = TRUE)
#    x <- x*buffer*factor_fraction
#    return(ceiling(x))
#}

n_causal_fn_dir <- function(n_col) {
    x <- sample(n_cs, size = n_col, replace = TRUE)
    x <- ceiling(x*buffer*(1-factor_fraction))
    
    n_dir_cs <- x

    return(n_dir_cs)
}

# --- make gwasbrewer inputs ---
#gb_inp <- make_gwasbrewer_inputs(
#  pool = pool,
#  n_col = M,
#  n_causal_fn = n_causal_fn,
#  n_close = n_close,
#  snp_ids = ref$snp_info$SNP,
#  seed = seed
#)

# we def want polygenicity
# we need two gwasbrewer input objects, one for factor effects, and one for direct effects
# factor effects
gb_inp_poly_fac <- make_gwasbrewer_inputs(
  pool = pool,
  n_col = K,  # num facs
  n_causal_fn = n_causal_fn_fac,
  n_close = 0,
  snp_ids = ref$snp_info$SNP,
  seed = seed,
  polygenic_pi = 1000/nrow(ref$snp_inf),
  polygenic_proportion = polygen_prop
)
# direct effects
gb_inp_poly_dir <- make_gwasbrewer_inputs(
  pool = pool,
  n_col = M,  # num traits
  n_causal_fn = n_causal_fn_dir,
  n_close = n_close,  # is this where we want nclose??
  snp_ids = ref$snp_info$SNP,
  seed = seed,
  polygenic_pi = 1000/nrow(ref$snp_inf),
  polygenic_proportion = polygen_prop,
  exclude_cs = gb_inp_poly_fac$cs_key  # make sure to exclude cs used for factor effects
)

str(gb_inp_poly_fac)
str(gb_inp_poly_dir)

# --- save inputs ---
#saveRDS(gb_inp,'GBInp_20Trt_FacProp0_NClose4_Poly0.RDS')
saveRDS(gb_inp_poly_fac,paste0('GBInp_',M,'Trt_',K,'Fac_FacProp',factor_fraction,'_NClose',n_close,'_Poly',polygen_prop,'_Fac.RDS'))
saveRDS(gb_inp_poly_dir,paste0('GBInp_',M,'Trt_',K,'Fac_FacProp',factor_fraction,'_NClose',n_close,'_Poly',polygen_prop,'_Dir.RDS'))
