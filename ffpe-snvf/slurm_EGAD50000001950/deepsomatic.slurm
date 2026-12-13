#!/usr/bin/env bash
#SBATCH --job-name=ega_deepsomatic_1950
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --mem=256G
#SBATCH --time=2-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

module load gnuparallel
module load singularity/3.8.0

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ega-ffpe/ffpe-snvf/script_deepsomatic_EGAD50000001950
echo "Model: deepsomatic  Env: bio  N_scripts: $(ls *.sh | wc -l)"
echo "Start: $(date)"
pdlazy . -j "$SLURM_NTASKS"
echo "End: $(date)"
