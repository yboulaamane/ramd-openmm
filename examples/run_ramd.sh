#!/bin/bash
# One RAMD replica per array task, each with its own seed.
#
# Seeds are the replica's identity: keep a record of which seed produced which
# trajectory, and never reuse a seed across arms of a campaign.
#SBATCH --job-name=ramd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH -t 0-04:00:00
#SBATCH --array=1-15
#SBATCH --output=logs/ramd_%a_%j.out

set -euo pipefail
REPO=/path/to/ramd-openmm
SYS=system/complex_solv

SEED=$(printf "%02d" "$SLURM_ARRAY_TASK_ID")
OUT=ramd_out/seed${SEED}
mkdir -p "$(dirname "$OUT")" logs

"$REPO"/ramdRunner \
    ${SYS}.prmtop ${SYS}_equil.rst7 \
    -l LIG -f 10.0 -n 1 -m 5000000 -d 8.0 \
    --equilibrate 500000 \
    --seed $((14000 + SLURM_ARRAY_TASK_ID)) \
    --trajectory-interval 1000 \
    -p CUDA -o "$OUT"
