#!/bin/bash
#SBATCH --job-name=ega-ffpolish        # 1. Job name
#SBATCH --mail-type=BEGIN,END,FAIL    # 2. Send email upon events (Options: NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=moyukh@hku.hk     #    Email address to receive notification
#SBATCH --partition=amd               # 3. Request a partition
#SBATCH --qos=normal                  # 4. Request a QoS
#SBATCH --ntasks=13                   # 5. Request total number of tasks (MPI workers)
#SBATCH --nodes=1                     #    Request number of node(s)
#SBATCH --mem=128G                     # 6. Request total amount of RAM
#SBATCH --time=1-00:00:00             # 7. Job execution duration limit day-hour:min:sec
#SBATCH --output=sbatch_log/%x_%j.out            # 8. Standard output log as $job_name_$job_id.out
#SBATCH --error=sbatch_log/%x_%j.err             #    Standard error log as $job_name_$job_id.err

module load gnuparallel

# switch to proper environment
source ~/.bashrc
conda activate ffpolish-test

echo -e "\nSLURM_Cores: $SLURM_NTASKS\n"

echo -e "Start Time: $(date)\n"

cd script_ffpolish_EGAD00001004066
echo -e "N_samples: $(ls *.sh | wc -l)"

# Remove stale status files so the post-run check reflects this run only.
rm -f log/*.rc

pdlazy . -j $(($SLURM_NTASKS)) || true

# pdlazy does not propagate sample failures; check every sample status.
failed=0
for rc in log/*.rc; do
	[[ -e "$rc" ]] || continue
	status=$(cat "$rc")
	if [[ "$status" != "0" ]]; then
		echo "ERROR: FFPolish failed for $(basename "$rc" .rc): rc=$status" >&2
		failed=1
	fi
done
if (( failed )); then
	echo "ERROR: one or more FFPolish samples failed" >&2
	exit 1
fi

echo -e "\nEnd Time: $(date)"
