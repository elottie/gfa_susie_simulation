library(GWASBrewer)

# --- read snakemake inputs ---
seed <- snakemake@params[["seed"]]
set.seed(seed)

herit_obj <- snakemake@input[["herit_obj"]]

n_trait <- snakemake@params[["n_trait"]]
n_fac <- snakemake@params[["n_fac"]]

out_file_F_mat <- snakemake@output[["true_F_mat"]]

# --- load data ---
# read in heritabilities so sim data can use them
met_dict <- readRDS(herit_obj)
herit <- met_dict$GREML_PC5_Herit  # need to NOT harcode this
h2_trait <- sample(herit, size = n_trait)

# --- specify true facs ---

# no facs:
#F_mat = matrix(0, nrow = n_trait, ncol = 2)
#omega = rep(0, n_trait)
#pi_L = 0
#unspecificed effect func for pi_L

# 5 facs (complex example from vignette):
# sampling function
g_F <- function(n){runif(n, -1, 1)}
# number of traits affected by each factor
# NOT ANYMORE pasted from output of example_polygenic_complex.R, must change
nz_factor <- pmin(rpois(n_fac, 5)+1, n_trait)
# proportion of trait variance explained by factors
omega <- runif(n=n_trait, 0.5, 1)
# heritability of each factor
h2_factor <-runif(n=n_fac, 0.5, 1)

done <- FALSE
while(!done){
  #cat("going..")
  true_F_mat <- generate_random_F(K = n_fac, M = n_trait, g_F = g_F,
                         nz_factor = nz_factor, omega = omega,
                         h2_trait = h2_trait)
  x <- rowSums(true_F_mat^2)
  if(all(x > 0)) done <- TRUE
}
print('true_F_mat:')
print(true_F_mat)

save(true_F_mat, omega, file = out_file_F_mat)
