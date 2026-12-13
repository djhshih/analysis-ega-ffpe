#!/usr/bin/env bash
#SBATCH --job-name=ega_ideafix_1950
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate ideafix_env

module load gnuparallel


set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ega-ffpe/ffpe-snvf/script_ideafix_EGAD50000001950
echo "Model: ideafix  Env: ideafix_env  N_scripts: $(ls *.sh | wc -l)"
echo "Start: $(date)"
# IDEAFIX uses a fixed /tmp/mut_regions.temp path, so it must run serially.
pdlazy . -j 1
echo "End: $(date)"
