#!/bin/bash
#SBATCH --uenv=julia/26.3:v1
#SBATCH --view=juliaup,modules
#SBATCH --output=%x_%j.out
# One weak-scaling point on GPU and then CPU in one allocation (rep_point.sh for each), so both
# share the nodes and one queue wait. Each part stops on its own when a variant scales below
# EFF_MIN (rep_point.sh); the CPU part runs even if the GPU part stopped or failed. The CPU part
# starts with a burn-in nat run: the first CPU run of a multi-node job has scattered slow solves.
# Usage (submit from this directory):
#   sbatch --account=A --job-name=rep_both_n512 --nodes=512 --gpus-per-node=4 --time=... \
#          rep_both.sh N CPU_LEVELS GPU_LEVELS TELESCOPE CPU_NREP CPU_NSOLVE GPU_NREP GPU_NSOLVE variant...
set -uo pipefail
n=$1 cpu_levels=$2 gpu_levels=$3 telescope=$4 cpu_nrep=$5 cpu_nsolve=$6 gpu_nrep=$7 gpu_nsolve=$8; shift 8
cd "$SLURM_SUBMIT_DIR"
# Fastest steady solve on 1 node [s], 705³ per node
RUN_TIMEOUT=360 T1=0.587 bash rep_point.sh gpu $n $gpu_levels $telescope $gpu_nrep $gpu_nsolve "$@"
gpu=$?
BURNIN=nat_nothp RUN_TIMEOUT=300 T1=4.212 bash rep_point.sh cpu $n $cpu_levels $telescope $cpu_nrep $cpu_nsolve "$@"
cpu=$?
echo "exit codes: gpu $gpu, cpu $cpu (2: efficiency below threshold)"
(( gpu == 0 && cpu == 0 ))
