#!/bin/bash
#SBATCH -t 200:00:00
#SBATCH --nodes=1 --ntasks-per-node=1
#SBATCH --export=NONE
#SBATCH --partition standard

source ~/.bashrc
mamba activate snakemake-8.20.3

snakemake --unlock
snakemake --executor slurm --default-resources slurm_account=nefsc slurm_partition=standard --configfile=config.yaml --jobs 25 --use-conda
#snakemake --executor slurm --default-resources slurm_partition=stanard
#snakemake --executor cluster-generic --cluster-generic-submit-cmd "sbatch -t {cluster.time} -N {cluster.nodes} --ntasks-per-node {cluster.ntasks-per-node} --mem {cluster.mem} --partition {cluster.partition}" --latency-wait 120 --cluster-config config.yml -j 10

