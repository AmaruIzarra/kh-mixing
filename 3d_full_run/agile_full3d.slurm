#!/bin/bash -l
# FULL-RESOLUTION 3D run (160 x 400 x 800, t = 0 -> 60) on 16 P100 GPUs
# (4 wICE nodes x 4 GPUs).
#
# The SAME script starts the run AND continues it:
#   - first job: no snapshots yet -> AGILE starts at t = 0
#   - later jobs: -resume picks up the newest output/kh3d_full####.dat
# So if a job hits its time limit before t = 60, just submit this script again.
#
# Needs in $VSC_DATA/kh-mixing/3d_full_run:  mod_usr.fpp  Makefile  agile_full3d.par
# Submit from the login node:   sbatch agile_full3d.slurm
#SBATCH --export=NONE
#SBATCH --job-name=kh3d_full
#SBATCH --output=%x_%j.out
#SBATCH --account=lp_edu_amrvac
#SBATCH --clusters=wice
#SBATCH --partition=gpu_p100
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --gpus-per-node=4
#SBATCH --time=24:00:00

module load Python/3.13
module load OpenMPI/5.0.8-nvidia-compilers-25.9-CUDA-12.9.1

export AGILE_DIR="$VSC_DATA/AGILE"
export PATH="$PATH:.:$AGILE_DIR:$AGILE_DIR/tools"
source "$AGILE_DIR/.venv/bin/activate"

echo "Nodes: $SLURM_NNODES   MPI processes (= GPUs): $SLURM_NTASKS"
echo "GPUs on the first node:"
nvidia-smi -L

SETUP="$VSC_DATA/kh-mixing/3d_full_run"
RUNDIR="$VSC_SCRATCH/kh3d_full"
mkdir -p "$RUNDIR/output"
cd "$RUNDIR"

# Copy the setup and compile ONLY the first time, so a continuation job
# never changes the program or the settings in the middle of the run.
if [ ! -x ./agile ]; then
  cp "$SETUP"/{Makefile,mod_usr.fpp,agile_full3d.par} .
  make -j $SLURM_CPUS_PER_TASK arch=nvidia OPENACC=1 CONFIG=agile_full3d.par
fi

echo "Snapshots so far:"
ls output | tail -3

# Starts at t = 0 if output/ has no snapshots, otherwise continues from the newest
mpirun -np $SLURM_NTASKS ./agile -i agile_full3d.par -resume

echo "Job finished. Snapshots now:"
ls output | tail -3
