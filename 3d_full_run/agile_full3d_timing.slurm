#!/bin/bash -l
# TIMING TEST for the full-resolution 3D run (160 x 400 x 800): 100 steps,
# no snapshots, on P100 GPU nodes (4 GPUs per node). The number of nodes is
# chosen when submitting, so the same script measures the scaling:
#   sbatch --nodes=1 agile_full3d_timing.slurm     (4 GPUs)
#   sbatch --nodes=4 agile_full3d_timing.slurm     (16 GPUs)
# Each run works in its own folder, so both can run at the same time.
# Needs in $VSC_DATA/kh-mixing/3d_full_run:
#   mod_usr.fpp  Makefile  agile_full3d.par  agile_full3d_timing.par
# Submit from the login node:   sbatch agile_full3d_timing.slurm
#SBATCH --export=NONE
#SBATCH --job-name=kh3d_full_timing
#SBATCH --output=%x_%j.out
#SBATCH --account=lp_edu_amrvac
#SBATCH --clusters=wice
#SBATCH --partition=gpu_p100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --gpus-per-node=4
#SBATCH --time=01:00:00

module load Python/3.13
module load OpenMPI/5.0.8-nvidia-compilers-25.9-CUDA-12.9.1

export AGILE_DIR="$VSC_DATA/AGILE"
export PATH="$PATH:.:$AGILE_DIR:$AGILE_DIR/tools"
source "$AGILE_DIR/.venv/bin/activate"

echo "Nodes: $SLURM_NNODES   MPI processes (= GPUs): $SLURM_NTASKS"
echo "GPUs on the first node:"
nvidia-smi -L

SETUP="$VSC_DATA/kh-mixing/3d_full_run"
RUNDIR="$VSC_SCRATCH/kh3d_full_timing_${SLURM_NNODES}nodes"
mkdir -p "$RUNDIR/output"
cp "$SETUP"/{Makefile,mod_usr.fpp,agile_full3d.par,agile_full3d_timing.par} "$RUNDIR"/
cd "$RUNDIR"

make -j $SLURM_CPUS_PER_TASK arch=nvidia OPENACC=1 CONFIG=agile_full3d.par

# Report GPU memory use while running (every 60 s, in the background)
nvidia-smi --query-gpu=index,memory.used,memory.total,utilization.gpu \
           --format=csv -l 60 > gpu_usage_timing.csv &
SMI_PID=$!

mpirun -np $SLURM_NTASKS ./agile -i agile_full3d_timing.par

kill $SMI_PID
echo "GPU memory / utilisation on the first node during the test:"
cat gpu_usage_timing.csv
echo "Done."
