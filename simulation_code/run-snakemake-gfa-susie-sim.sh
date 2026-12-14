#!/bin/bash

snakemake --profile snakemake-profile-slurm -s Snakefile_gfa_susie_sim

# for if snakemake run did not complete and gives error next time you try to run
#snakemake --profile snakemake-profile-slurm -s Snakefile_gfa_susie_sim --unlock
