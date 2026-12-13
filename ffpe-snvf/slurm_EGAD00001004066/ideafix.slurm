#!/bin/bash
#SBATCH --job-name=ega-ideafix        # 1. Job name
#SBATCH --mail-type=BEGIN,END,FAIL    # 2. Send email upon events (Options: NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=moyukh@hku.hk     #    Email address to receive notification
#SBATCH --partition=amd               # 3. Request a partition
#SBATCH --qos=normal                  # 4. Request a QoS
#SBATCH --ntasks=1                   # 5. Request total number of tasks (MPI workers)
#SBATCH --nodes=1                     #    Request number of node(s)
#SBATCH --mem=8G                     # 6. Request total amount of RAM
#SBATCH --time=1-00:00:00             # 7. Job execution duration limit day-hour:min:sec
#SBATCH --output=sbatch_log/%x_%j.out            # 8. Standard output log as $job_name_$job_id.out
#SBATCH --error=sbatch_log/%x_%j.err             #    Standard error log as $job_name_$job_id.err

module load gnuparallel

# switch to proper environment
source ~/.bashrc
conda activate ideafix_env

echo -e "\nSLURM_Cores: $SLURM_NTASKS\n"

echo -e "Start Time: $(date)\n"

cd script_ideafix_EGAD00001004066
echo -e "N_samples: $(ls *.sh | wc -l)"
dlazy .

echo -e "\nEnd Time: $(date)"
