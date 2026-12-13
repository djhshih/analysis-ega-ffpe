#!/usr/bin/env bash
#SBATCH --job-name=ega_prep_ffperase_1950
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ega-ffpe/ffpe-snvf
echo "Start: $(date)"
python create_ffperase_scripts.py --dataset EGAD50000001950 --variant-set filtered_pass-orientation-exome
echo "End: $(date)"
