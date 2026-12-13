#!/usr/bin/env bash
#SBATCH --job-name=ega_sobdetector_1950
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=10
#SBATCH --nodes=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

module load gnuparallel


set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ega-ffpe/ffpe-snvf/script_sobdetector_EGAD50000001950
echo "Model: sobdetector  Env: bio  N_scripts: $(ls *.sh | wc -l)"
echo "Start: $(date)"
pdlazy . -j "$SLURM_NTASKS"
echo "End: $(date)"
