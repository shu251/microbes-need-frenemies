#!/bin/bash
# Submit one step of prok_origin_DH.sh on Grace (TAMU HPRC). 2026-12-18.
# Keep prok_origin_DH.sh, this file and reference_genomes_manifest.tsv together in
# $WD and submit from there (the log folder must exist before sbatch):
#   cd $WD && mkdir -p logs
#   sbatch prok_origin_DH.slurm extract
#   sbatch -p long -t 3-00:00:00 prok_origin_DH.slurm phylo_trees
#   TOY=1 sbatch -p short -t 02:00:00 prok_origin_DH.slurm map        # toy run
# The defaults below (medium, 1 day, one 48-core node) suit most steps; override
# partition / time on the sbatch line as in the launch guide. Exported variables
# (TOY, WD, TX_FASTA, PEP_FASTA, READS_DIR, NR_DMND, ...) reach the job.
#SBATCH --job-name=prokDH
#SBATCH --output=logs/prokDH-%j.out
#SBATCH --partition=medium
#SBATCH --time=1-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=360G
##SBATCH --account=CHANGE_ME          # your project account number: run `myproject`
STEP=${1:?usage: sbatch prok_origin_DH.slurm <step>}

# module and conda activation scripts can trip strict mode, so it is set afterwards
module purge
module load Anaconda3                 # pick a version with: module spider Anaconda3
source activate prokorigin || { echo "conda env prokorigin not found (see the launch guide)" >&2; exit 1; }
case $STEP in download|db_download) module load WebProxy ;; esac   # compute nodes have no internet
set -euo pipefail

export THREADS=${SLURM_CPUS_PER_TASK:-8}
echo "step: $STEP  host: $(hostname)  start: $(date)  TOY=${TOY:-0}"
bash "$SLURM_SUBMIT_DIR/prok_origin_DH.sh" "$STEP"
echo "end: $(date)"
