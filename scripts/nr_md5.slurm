#!/bin/bash
# Verify the nr.gz download against NCBI's checksum. 2026-12-21.
#SBATCH --job-name=nrmd5
#SBATCH --output=logs/nrmd5-%j.out
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
cd /scratch/group/hu-lab/databases/ncbi_nr && md5sum -c nr.gz.md5
