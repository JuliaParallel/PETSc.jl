# Weak scaling on Daint (GH200)

`weak_scaling.pdf` compares native PETSc (C), PETSc.jl on a local PETSc build, and PETSc.jl on PETSc_jll / PETSc_CUDA_jll, solving ex45 with 705³ unknowns per node on 1 to 512 nodes of CSCS Alps (Daint), on CPUs and on GPUs.

## Redraw the figure

```
julia --project=.. fig_weak_scaling.jl
```

It reads `weak_scaling.csv` and writes `weak_scaling.pdf`, and the PNG of the HPC manual page to `docs/src/assets/img/weak_scaling_ex45_daint.png`.

## Rerun the measurements

The drivers are `../ex45_rep.c` (built with `../makefile_rep` against a CPU and a CUDA PETSc build) and `../ex45_rep.jl` (`gpu_rep.jl` on GPUs), with the options in `../opts/common.opts`.
Build `nothp` with `gcc -O2 -o nothp nothp.c`.
`rep_point.sh` lists the environment variables that point to the builds.

Each point is one job, submitted from this directory:

| hardware | nodes | command |
|---|---|---|
| CPU | 1 | `sbatch --nodes=1 rep_point.sh cpu 705 6 4 10 5 nat_nothp loc_nothp jll_nothp` |
| CPU | 8 | `sbatch --nodes=8 rep_point.sh cpu 1409 7 32 10 5 nat_nothp loc_nothp jll_nothp` |
| CPU | 64 | `sbatch --nodes=64 rep_point.sh cpu 2817 8 256 3 5 nat_nothp loc_nothp jll_nothp` |
| GPU | 1 | `sbatch --nodes=1 --gpus-per-node=4 rep_point.sh gpu 705 7 4 3 3 nat_nothp loc_nothp jll_nothp` |
| GPU | 8 | `sbatch --nodes=8 --gpus-per-node=4 rep_point.sh gpu 1409 8 32 3 3 nat_nothp loc_nothp jll_nothp` |
| GPU | 64 | `sbatch --nodes=64 --gpus-per-node=4 rep_point.sh gpu 2817 9 256 3 3 nat_nothp loc_nothp jll_nothp` |
| both | 512 | `sbatch --nodes=512 --gpus-per-node=4 rep_both.sh 5633 8 9 2048 2 3 1 5 loc_nothp nat_nothp jll_nothp` |

Add `--account`, `--job-name` and `--time` to each.
The arguments are grid size, multigrid levels, telescope reduction factor, repetitions and solves per repetition.
The level counts keep the coarsest grid at 23³ (CPU) and 12³ (GPU) up to 64 nodes; at 512 nodes it must span more ranks per direction, so it is 45³ and 23³.

Then collect the logs of the figure's runs:

```
julia parse_rep.jl rep_*_nothp_n*_*.1.out > weak_scaling.csv
```
