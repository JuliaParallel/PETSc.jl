#!/bin/bash
#SBATCH --uenv=julia/26.3:v1
#SBATCH --view=juliaup,modules
#SBATCH --output=%x_%j.out
# One point of the weak-scaling line with repetitions in one process (../ex45_rep.c, ../ex45_rep.jl):
# each run does NREP full solves (create, setup, solve) with NSOLVE KSPSolves each, and every
# solve must give the first run's iterations and L2 error.
#   cpu: 64 ranks per node; nat = native C on the CPU PETSc build, loc = PETSc.jl on that build,
#        jll = PETSc.jl on PETSc_jll through MPItrampoline
#   gpu: 4 ranks per node, one GH200 each, GPU-aware MPI; nat = native C on the CUDA build,
#        loc = PETSc.jl on that build, jll = PETSc.jl on PETSc_CUDA_jll
# A variant with the suffix _nothp runs every rank through nothp (nothp.c).
# Submit from this directory. Paths to the builds, with their defaults:
#   NATIVE, NATIVE_CUDA  directories of ex45_rep built with ../makefile_rep on the CPU and CUDA PETSc
#   CPU_JLL_ENV, CPU_LOC_ENV, GPU_JLL_ENV, GPU_LOC_ENV  Julia environments with PETSc.jl
#   MPITRAMPOLINE_LIB    MPIwrapper built against the uenv's Cray MPICH, for the CPU jll variant
# The true-residual monitor and -memory_view of the shared options are left out: they would
# add work to every timed solve.
# Usage:
#   sbatch --account=A --job-name=rep_cpu_n1 --nodes=1 --time=... rep_point.sh cpu N LEVELS TELESCOPE NREP NSOLVE variant...
#   sbatch --account=A --job-name=rep_gpu_n1 --nodes=1 --gpus-per-node=4 --time=... rep_point.sh gpu N LEVELS TELESCOPE NREP NSOLVE variant...
# Logs: rep_<hw>_<variant>_n<nodes>_<jobid>.<k>.out, k counting repeated variants.
# With T1 (fastest steady solve on 1 node [s]) set, a variant whose weak-scaling efficiency
# T1/t is below EFF_MIN [%] (default 50) stops the script with exit code 2.
# BURNIN=variant runs that variant once (1 × 2 solves, log rep_<hw>_burnin_n<nodes>_<jobid>.out)
# before the measured runs, which keeps the noisy first run of a job out of the data.
set -uo pipefail
# A crashing rank would write a core file of over 1 GB to the home quota
ulimit -c 0
hw=$1 n=$2 levels=$3 telescope=$4 nrep=$5 nsolve=$6; shift 6
# N is one size for a cube, or NxxNyxNz
IFS=x read -r nx ny nz <<< "$n"
[[ -z $ny ]] && ny=$nx nz=$nx
[[ -n $nz && $nx$ny$nz =~ ^[0-9]+$ ]] || { echo "N must be a number or NxxNyxNz, got $n"; exit 1; }
# The coarsest level lives on all ranks before telescope, and the DMDA needs at least as many
# points as ranks along each direction: (N − 1)/2^(L−1) + 1 ≥ ranks along the widest direction,
# which for 2^k ranks is 2^⌈k/3⌉.
[[ $hw == cpu ]] && ranks=$((64 * SLURM_NNODES)) || ranks=$((4 * SLURM_NNODES))
(( ranks & (ranks - 1) )) && { echo "level check needs a power-of-two rank count, got $ranks"; exit 1; }
k=0; while (( (1 << k) < ranks )); do ((k++)); done
widest=$(( 1 << ((k + 2) / 3) ))
for m in $nx $ny $nz; do
    (( (m - 1) % (1 << (levels - 1)) == 0 )) || { echo "N − 1 = $((m - 1)) is not divisible by 2^(levels − 1)"; exit 1; }
    coarse=$(( (m - 1) / (1 << (levels - 1)) + 1 ))
    (( coarse >= widest )) || { echo "coarsest grid $coarse < $widest ranks along a direction: use fewer levels"; exit 1; }
done
cd "$SLURM_SUBMIT_DIR" || exit 1
native=${NATIVE:-$HOME/petsc_bench/native_rep}
native_cuda=${NATIVE_CUDA:-$HOME/petsc_bench/native_rep_cuda}
OPTS="$(sed "s/-memory_view//; s/-ksp_monitor_true_residual//" ../opts/common.opts) -Nx $nx -Ny $ny -Nz $nz -pc_mg_levels $levels -mg_coarse_pc_telescope_reduction_factor $telescope"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case $hw in
    cpu)
        export MPICH_GPU_SUPPORT_ENABLED=0
        export MPITRAMPOLINE_LIB=${MPITRAMPOLINE_LIB:-$HOME/mpiwrapper/lib64/libmpiwrapper.so}
        # Explicit, so that rep_both.sh can run cpu and gpu in one allocation
        layout=(--ntasks-per-node=64 --ntasks=$((64 * SLURM_NNODES)))
        jll_env=${CPU_JLL_ENV:-$HOME/petsc_bench_rep_mpt} loc_env=${CPU_LOC_ENV:-$HOME/petsc_bench_rep_local}
        wrap=()
        ;;
    gpu)
        export MPICH_GPU_SUPPORT_ENABLED=1
        OPTS="$OPTS -dm_vec_type cuda -dm_mat_type aijcusparse"
        layout=(--ntasks-per-node=4 --ntasks=$((4 * SLURM_NNODES)) --cpus-per-task=72 --gpus-per-node=4)
        jll_env=${GPU_JLL_ENV:-$HOME/petsc_bench_gpu} loc_env=${GPU_LOC_ENV:-$HOME/petsc_bench_gpu_local}
        # One GPU per rank, by its rank on the node
        wrap=($PWD/gpu_of_rank_$SLURM_JOB_ID.sh)
        printf '#!/bin/bash\nexport CUDA_VISIBLE_DEVICES=$SLURM_LOCALID\nexec "$@"\n' > ${wrap[0]}
        chmod +x ${wrap[0]}
        ;;
    *) echo "first argument must be cpu or gpu, got $hw"; exit 1 ;;
esac
echo "job $SLURM_JOB_ID: $hw, $SLURM_NNODES nodes, ${layout[1]#--ntasks=} ranks, ${nx}×${ny}×${nz}, $levels levels, $nrep × $nsolve solves, started $(date)"
echo "options: $OPTS"

# The PETSc cache of each environment must be valid before the MPI launch: otherwise every
# rank compiles at once, and ranks still compiling after 180 s make Cray PMI abort MPI_Init.
cache_ok='exit(Base.isprecompiled(Base.PkgId(Base.UUID("ace2c81b-2b5f-4b1e-a30d-d662738edfe0"), "PETSc")) ? 0 : 1)'
for env in $jll_env $loc_env; do
    if ! julia --project=$env -e "$cache_ok"; then
        echo "$env: PETSc cache stale"
        # Precompiling here leaves every node idle: on large jobs, stop and fix it on a login node
        (( SLURM_NNODES > 8 )) && { echo "$env: precompile on a login node and resubmit, stopping"; exit 1; }
        julia --project=$env -e "using Pkg; Pkg.precompile()"
        julia --project=$env -e "$cache_ok" || { echo "$env: PETSc cache still stale, stopping"; exit 1; }
    fi
    # Warm-up, not measured: load the packages once per node. A cold load on 512 nodes took 5 min.
    timeout ${WARMUP_TIMEOUT:-480} srun --ntasks-per-node=1 --ntasks=$SLURM_NNODES --cpu-bind=none julia --project=$env -e "using PETSc" ||
        { echo "$env: warm-up failed or took over ${WARMUP_TIMEOUT:-480} s, stopping"; exit 1; }
    echo "$env: warm-up done, $(date +%T)"
done

ref=""
declare -A count
runs=("$@")
[[ -n ${BURNIN:-} ]] && runs=("burnin:$BURNIN" "$@")
for v in "${runs[@]}"; do
    burnin=0 nr=$nrep ns=$nsolve
    [[ $v == burnin:* ]] && { burnin=1 nr=1 ns=2; v=${v#burnin:}; }
    (( burnin )) || count[$v]=$(( ${count[$v]:-0} + 1 ))
    pre=()
    base=$v
    if [[ $v == *_nothp ]]; then
        base=${v%_nothp}
        pre=($PWD/nothp)
    fi
    case $hw/$base in
        cpu/nat) prog=($native/ex45_rep) ;;
        cpu/jll) prog=(julia --project=$jll_env $PWD/../ex45_rep.jl) ;;
        cpu/loc) prog=(julia --project=$loc_env $PWD/../ex45_rep.jl) ;;
        gpu/nat) prog=($native_cuda/ex45_rep) ;;
        gpu/jll) prog=(julia --project=$jll_env $PWD/gpu_rep.jl) ;;
        gpu/loc) prog=(julia --project=$loc_env $PWD/gpu_rep.jl) ;;
        *) echo "unknown variant $v"; exit 1 ;;
    esac
    log=rep_${hw}_${v}_n${SLURM_NNODES}_$SLURM_JOB_ID.${count[$v]:-0}.out
    (( burnin )) && log=rep_${hw}_burnin_n${SLURM_NNODES}_$SLURM_JOB_ID.out
    echo "===== $v ($( (( burnin )) && echo burn-in || echo "run ${count[$v]}")), $(date +%T)"
    timeout ${RUN_TIMEOUT:-900} srun "${layout[@]}" --mpi=cray_shasta --cpu-bind=cores --distribution=block:cyclic \
        "${pre[@]}" "${wrap[@]}" "${prog[@]}" $OPTS -nrep $nr -nsolve $ns > $log 2>&1
    s=$?
    grep -E "^rep [0-9]+ (create|solve)" $log | awk '
        $3 == "create" { printf "  rep %s: create %.3f setup %.3f solves", $2, $4, $6 }
        $3 == "solve"  { printf " %.3f", $5 }
        $3 == "solve" && $4 == '"$ns"' { printf "\n" }'
    unused=$(grep "^Option left:" $log | grep -vE "name:-N[xyz] " || true)
    [[ -n $unused ]] && { echo "$unused"; echo "UNUSED OPTION, stopping"; exit 1; }
    (( s == 0 )) || { grep -m3 -E "PETSC ERROR|ERROR" $log; echo "FAILED: $v exited with $s, stopping"; exit 1; }
    result=$(grep -E "^(Outer KSP iterations|L2 error):" $log | sort -u)
    echo "$result" | tr "\n" " "; echo
    [[ -z $ref ]] && ref=$result
    [[ $result == "$ref" ]] || { echo "MISMATCH: $v differs from the first run, stopping"; exit 1; }
    if [[ -n ${T1:-} ]] && (( ! burnin )); then
        tmin=$(awk '/^rep [0-9]+ solve/ && $4 > 1 && (m == "" || $5 < m) { m = $5 } END { print m }' $log)
        eff=$(awk -v t1=$T1 -v t=$tmin 'BEGIN { printf "%.0f", 100 * t1 / t }')
        echo "efficiency $eff% (fastest steady solve $tmin s, 1 node $T1 s)"
        (( eff >= ${EFF_MIN:-50} )) || { echo "EFFICIENCY below ${EFF_MIN:-50}%, stopping"; exit 2; }
    fi
done
[[ $hw == gpu ]] && rm -f ${wrap[0]}
echo "finished $(date)"
