#!/bin/bash -l
#SBATCH --export=NONE
#SBATCH --job-name=kh3d_ref
#SBATCH --output=%x_%j.out
#SBATCH --account=lp_edu_amrvac
#SBATCH --clusters=wice
#SBATCH --partition=gpu_p100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --gpus-per-node=4
#SBATCH --time=04:00:00

module load Python/3.13
module load OpenMPI/5.0.8-nvidia-compilers-25.9-CUDA-12.9.1

export AGILE_DIR="$VSC_DATA/agile/AGILE"
export PATH="$PATH:.:$AGILE_DIR:$AGILE_DIR/tools"
source "$AGILE_DIR/.venv/bin/activate"

echo "GPUs on this node:"
nvidia-smi -L

# Point exactly to your mysetup folder
SETUP="$VSC_DATA/agile/AGILE/tests/mhd/mysetup"

RUNDIR="$VSC_SCRATCH/kh3d_ref"

mkdir -p "$RUNDIR/output"
cp "$SETUP"/{Makefile,mod_usr.fpp,agile_ref3d.par} "$RUNDIR"/
cd "$RUNDIR"

make -j $SLURM_CPUS_PER_TASK arch=nvidia OPENACC=1 CONFIG=agile_ref3d.par

mpirun -np $SLURM_NTASKS ./agile -i agile_ref3d.par

echo "Done. Output in $RUNDIR/output"
