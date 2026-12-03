# GPU Support (CUDA, HIP + KernelAbstractions)

Julia has outstanding support for GPUs as it compiles machine code for the particular devices. Importantly, all modern GPUs are supported, which implies that it is quite straightforward to write GPU kernels in Julia, for example using packages such as [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl) with no need to write new code when you use AMD instead of NVIDIA GPU's

PETSc has also added GPU support in recent years, and PETSc vector and matrix objects, along with many of the solvers, can be moved to the GPU.

GPU support needs a PETSc built with CUDA or HIP; the `PETSc_jll` binaries are CPU-only. For NVIDIA GPUs on x86_64 Linux, `PETSc_CUDA_jll` provides one, selected with `PETSc.set_library!(:cuda)`. On other machines (AMD GPUs, or aarch64 such as Grace Hopper) build PETSc yourself, see [Using a custom PETSc build](@ref).

NVIDIA GPUs go through CUDA.jl (`PETScCUDAExt`), AMD GPUs through AMDGPU.jl (`PETScAMDGPUExt`). The examples below use CUDA; for AMD, load AMDGPU instead, use PETSc's HIP types (`-vec_type hip`, `-mat_type aijhipsparse`) and expect `ROCArray` where the text says `CuArray`.

## Prerequisites

1. **A PETSc with GPU support**, one of:
   - `PETSc_CUDA_jll`, a dependency of PETSc.jl, for NVIDIA GPUs on x86_64 Linux. It has `PetscScalar = Float64`, `PetscInt = Int64` or `Int32`, and needs `MPICH_jll` (MPI.jl's default) or `MPIABI_jll` as MPI. It uses the CUDA runtime CUDA.jl uses, so there is no toolkit to set up:
     ```julia
     using PETSc
     PETSc.set_library!(:cuda)   # stored in LocalPreferences.toml; restart Julia
     ```
     `PETSc.unset_library!()` returns to `PETSc_jll`.
   - A local build: configure with `--with-cuda=1` (and the matching `--with-cuda-dir`), or `--with-hip=1 --with-hip-dir=$ROCM_DIR --with-hip-arch=gfx1100` (your GPU's architecture), and select it with `PETSc.set_library!(path)`. Confirm with:
     ```bash
     grep -i -e cuda -e hip $PETSC_DIR/$PETSC_ARCH/include/petscconf.h
     # should show: #define PETSC_HAVE_CUDA 1  (or PETSC_HAVE_HIP 1)
     ```
     PETSc and the Julia GPU package must use the same GPU runtime: for HIP, AMDGPU.jl loads the system ROCm, so build PETSc against that ROCm. CUDA.jl downloads its own CUDA runtime by default; point it at the toolkit PETSc was built with by running `CUDA.set_runtime_version!(local_toolkit = true)` once in your environment, then restarting Julia.

2. **CUDA.jl** or **AMDGPU.jl** in your Julia environment:
   ```julia
   pkg> add CUDA      # NVIDIA
   pkg> add AMDGPU    # AMD
   ```

3. **KernelAbstractions.jl** if you want to write portable GPU/CPU kernels:
   ```julia
   pkg> add KernelAbstractions
   ```

## Several ranks and GPUs

### One GPU per rank

PETSc uses the GPU that CUDA.jl or AMDGPU.jl has selected when `PETSc.initialize` runs. That is device 0 unless the program picks another, so without a choice all ranks of a node share one GPU. Give each rank its own before initializing:

```julia
using MPI, CUDA, PETSc
MPI.Init()
comm = MPI.COMM_WORLD
node = MPI.Comm_split_type(comm, MPI.COMM_TYPE_SHARED, MPI.Comm_rank(comm))
CUDA.device!(MPI.Comm_rank(node) % length(CUDA.devices()))   # AMDGPU.device!(AMDGPU.devices()[…]) for AMD
PETSc.initialize(petsclib)
```

A scheduler that hands each rank one GPU (`CUDA_VISIBLE_DEVICES`, or `--gpus-per-task=1` on SLURM) has the same effect. The option `-device_select_cuda n` (`-device_select_hip n`) overrides the choice.

### GPU-aware MPI

A PETSc built with CUDA checks at startup whether MPI can send device memory, and stops with "your MPI is not GPU-aware" when it cannot. `MPICH_jll` and `MPIABI_jll`, the MPIs PETSc.jl uses by default, cannot. Turn the check off with the option `-use_gpu_aware_mpi 0`, for example `PETSC_OPTIONS="-use_gpu_aware_mpi 0"` in the environment. PETSc then copies the halo values through host memory, which works on any number of ranks and GPUs.

A GPU-aware MPI sends device memory directly. On a cluster that is the system MPI, see [Running on HPC Systems](hpc.md). On a workstation, `MPICH_CUDA_jll` is MPICH built with CUDA; it shares MPICH's ABI, so it pairs with the `MPICH_jll` builds of `PETSc_jll` and `PETSc_CUDA_jll`. MPIPreferences does not list it as a binary, so select it as a system MPI:

```julia
using MPICH_CUDA_jll, MPIPreferences
MPIPreferences.use_system_binary(;
    library_names = [MPICH_CUDA_jll.get_libmpi_path()],
    mpiexec = MPICH_CUDA_jll.get_mpiexec_path())
```

and, before starting Julia:

- put the directory of CUDA_Runtime_jll's `libcudart` on `LD_LIBRARY_PATH`, since a library selected this way does not load the libraries its package depends on;
- if the NVIDIA driver is older than the CUDA runtime CUDA.jl picks, pin CUDA.jl to one the driver supports, e.g. `CUDA.set_runtime_version!(v"12.2")`: MPICH uses the system driver;
- on a node whose GPUs cannot access each other's memory (`CUDA.can_access_peer(a, b)` is `false` for two of its devices), set `MPIR_CVAR_CH4_IPC_MAP_REPEAT_ADDR=0` and `MPIR_CVAR_CH4_IPC_GPU_P2P_THRESHOLD=2147483647`. Otherwise MPICH sends repeated or large messages between those GPUs through a path that delivers wrong values (NaN) without an error. The same two settings let CUDA.jl keep its memory pool; without them, MPICH fails on pool memory unless `JULIA_CUDA_MEMORY_POOL=none`.

On two GPUs without that access, GPU-aware MPI was slower than `-use_gpu_aware_mpi 0` for `examples/dmda/ex19.jl`, since MPICH copies through host memory as well.

## How it works

When CUDA.jl or AMDGPU.jl is loaded alongside PETSc.jl, the matching extension (`PETScCUDAExt` or `PETScAMDGPUExt`) is activated automatically and adds device-aware methods for the functions below. No extra configuration is needed.

PETSc manages where vector data lives (host or device). The extension inspects the `PetscMemType` returned by `VecGetArray*AndMemType` calls and either wraps the device pointer as a `CuArray` (zero-copy) or allocates a bounce buffer if the data needs to move between host and device.

## Public API

### `with_local_array!`

`with_local_array!` gives callback-based access to the underlying array of one or more Vecs.
When CUDA.jl is loaded, it automatically returns a `CuArray` for device-resident Vecs and a plain `Vector` for host-resident Vecs:

```julia
using PETSc, CUDA, KernelAbstractions

# single Vec
PETSc.with_local_array!(my_vec; write=true) do arr
    # arr is CuArray on GPU, Vector on CPU
    fill!(arr, 42)
end

# two Vecs — backend selected from the array type at runtime
PETSc.with_local_array!(g_fx, l_x; read=(true, true), write=(true, false)) do fx, lx
    kern = KernelAbstractions.get_backend(fx)
    my_kernel!(kern, 256)(fx, lx; ndrange = length(fx))
    KernelAbstractions.synchronize(kern)
end
```

The array type (`CuArray` or `Vector`) is determined automatically from the `PetscMemType` of each Vec, so the same code works on both CPU and GPU.  Each Vec keeps its own memory, so when one Vec is on the host and the other on the device the arrays are of different types.

### `with_local_arrays!`

For a residual callback, `with_local_arrays!(g_fx, l_x) do fx, lx … end` checks out the output and the input Vec as a pair and always hands the kernel arrays on the same side.
With both on the device they wrap device memory; when one is on the host (coarser multigrid levels, PETSc's finite-difference coloring) it is copied to the device and, for the output, copied back on return. Without a GPU extension loaded both are host arrays. The device is synchronized before the arrays go back to PETSc, since the GPU packages launch kernels on their own streams.

### Host code on device Vecs

A common PETSc setup keeps the residual and Jacobian callbacks on the CPU and moves only the solve to the GPU, with `-vec_type hip -mat_type aijhipsparse` (or `cuda` and `aijcusparse`). `with_local_array!`, `with_local_arrays!` and `with_field_views!` give host arrays for device Vecs in two cases:

- No GPU package is loaded. Then every checkout goes through `VecGetArray`, `VecGetArrayRead` or `VecGetArrayWrite`, which work for any Vec type. Pass `-use_gpu_aware_mpi 0` in this setup: PETSc's check for GPU-aware MPI resets Julia's signal handlers, and without a GPU package loaded PETSc.jl can't put them back, so Julia can crash at exit.
- The call passes `memtype = :host`. This lets one program run device kernels on some checkouts and host code on others, on the same Vecs. The default, `memtype = :native`, gives each Vec's own memory as described above, so its result follows the packages loaded in the session: a loop written for host arrays that works today breaks with a scalar-indexing error once another package loads CUDA.jl. Code that must stay on the host passes `memtype = :host`.

```julia
using PETSc, AMDGPU

# host loops in the residual, while the Vecs and the solve live on the GPU
c = corners(dm)
with_field_views!(dm, x, r; fields = flow, write = (false, true), memtype = :host) do (Vx, Vy, P), (Rx, Ry, Rp)
    for I in c.lower:c.upper
        Rp[I] = Vx[I + CartesianIndex(1, 0)] - Vx[I] + Vy[I + CartesianIndex(0, 1)] - Vy[I]
    end
end
```

Each host checkout of a device Vec costs a copy. PETSc copies the local entries to the host when the current values are on the device only, unless the checkout is write-only (`read = false`). After a checkout that writes, the host copy is the current one, and PETSc copies it back to the device before the next operation there. `-log_view` counts these copies as `GpuToCpu` and `CpuToGpu`.

## Writing portable kernels with KernelAbstractions

`using CUDA` is sufficient — loading it activates `PETScCUDAExt` automatically and no
extra imports are needed.  Write kernels with `@kernel` and select the backend at
runtime via `KernelAbstractions.get_backend`:

```julia
using PETSc, CUDA, KernelAbstractions

@kernel function my_kernel!(out, inp)
    i = @index(Global)
    out[i] = inp[i] * 2
end

PETSc.with_local_array!(out_vec, inp_vec; read=(true, true), write=(true, false)) do out, inp
    kern = KernelAbstractions.get_backend(out)
    my_kernel!(kern, 256)(out, inp; ndrange = length(out))
    KernelAbstractions.synchronize(kern)
end
```

The same kernel runs on CPU (when Vecs are host-resident) and GPU (when Vecs are device-resident) without any code changes.

## Example

[`examples/dmda/ex19.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex19.jl) is a full 2D driven-cavity example (velocity–vorticity–temperature) that demonstrates:

- Switching between CPU, CUDA and HIP with a single `gpu` flag.
- FD coloring-based Jacobian assembly running entirely on-device.
- `with_local_arrays!` in the residual callback, which also covers the multigrid levels where one Vec is on the host.
  
- Using [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl) to run kernels on various flavors of GPUs or CPUs.
  
- Multigrid preconditioning with coarser levels falling back to a CPU Jacobian.

To run it on a GPU:

1. Set `const gpu = :cuda` (or `:hip`) near the top of `ex19.jl`.
2. Select a PETSc with GPU support, see [Prerequisites](#Prerequisites).
3. Launch:
   ```bash
   PETSC_OPTIONS="-use_gpu_aware_mpi 0" julia --project ex19.jl -da_grid_x 257 -da_grid_y 257 \
       -pc_type mg -pc_mg_levels 4 \
       -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi \
       -snes_monitor -ksp_monitor
   ```
   On several ranks, start it with `mpiexec -n 2 julia …` and give each rank its own GPU, see [One GPU per rank](#One-GPU-per-rank).

!!! note
    With a local build, the `PetscInt` type in your `LocalPreferences.toml` must match it. Check with `grep sizeof_PetscInt $PETSC_DIR/$PETSC_ARCH/include/petscconf.h`.


## Profiling

To profile GPU activity, wrap the solve call with `CUDA.@profile`:

```julia
using CUDA
CUDA.@profile PETSc.solve!(x, snes)
```

This records a trace compatible with NSight Systems (`nsys profile`) and NVTX. For a quick check of kernel timing, `CUDA.@profile external=true` launches the process under `nsys` automatically.

## Performance 

### Poisson equation (ex45)

[`examples/dmda/ex45.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex45.jl) solves −∇²u = f on the unit cube with CG and geometric multigrid (Chebyshev/Jacobi smoothers), with the same solver on CPU and GPU. Every run takes 12 to 14 CG iterations, so the solve time grows linearly with the number of unknowns. The right panel plots the matrix-vector product rate against the read bandwidth measured on each device with a plain array sum; the lines are the rates at which MatMult would use all of that bandwidth.

![KSPSolve time of ex45 and memory bandwidth use on CPUs and GPUs](../assets/img/ex45_cpu_gpu.png)

- The solve is limited by memory bandwidth, and MatMult runs close to the bandwidth limit on every device. More CPU cores help only until they saturate it: at 257³ (17M unknowns), 64 EPYC cores are 13× faster than one.
- A GPU needs about 10⁶ unknowns to be fully used. At 257³, one A100 is 5× faster than all 64 EPYC cores.
- Two A100, with halos staged through the host, are 1.4× faster than one at 513³ (135M unknowns).

### Driven cavity (ex19)

We have checked the performance of `examples/dmda/ex19.jl` by running it on GPU and on 1 or 32 CPU's of a Grace-Hopper 200 machine, using the following options:

```bash
$mpiexec -n 1 julia --project ex19.jl -snes_monitor -snes_converged_reason -snes_monitor   -pc_type mg  -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi -ksp_monitor -log_view  -mg_levels_esteig_ksp_max_it 20  -mg_levels_esteig_ksp_max_it 20 -mg_levels_ksp_chebyshev_esteig 0,0.1,0,1.1 -mg_levels_ksp_max_it 3  -da_grid_x 513 -da_grid_y 513 -pc_mg_levels 6 
```
We performed tests in which we doubled the resolution in `x` and `y` while increasing the number of multigrid levels such that the coarse grid level has the same size in all cases.

The results of the full solve include booting up Julia and computing the coloring pattern (which doesn't scale well).

Below we report results for the inner solve itself (KSPSolve) on a GPU (with 1 MPI rank), and compare that with the results on CPU on 1 core and on 32 cores


**KSPSolve** — time and throughput:

| Resolution | GPU (s) | GPU GFlop/s | 1 core (s) | 1 core GFlop/s |
|---|---|---|---|---|
| 513²  |  0.116 | 144.3 |  4.337 |  4.1 |
| 1025² |  0.299 | 249.5 | 19.10  |  3.9 |
| 2049² |  1.118 | 295.5 | 89.76  |  3.6 |
| 4097² |  4.540 | 312.4 | 422.2  |  3.3 |

| Resolution | GPU (s) | GPU GFlop/s | 32 cores (s) | 32 cores GFlop/s |
|---|---|---|---|---|
| 513²  |  0.116 | 144.3 |  0.297 | 61.0 |
| 1025² |  0.299 | 249.5 |  1.196 | 61.7 |
| 2049² |  1.118 | 295.5 |  5.757 | 56.6 |
| 4097² |  4.540 | 312.4 | 28.30  | 49.4 |


**SNESSolve** — time and throughput:

| Resolution | GPU (s) | GPU GFlop/s | 1 core (s) | 1 core GFlop/s |
|---|---|---|---|---|
| 513²  |  3.645 |  6.7 |  8.041 | 3.2 |
| 1025² |  5.127 | 20.5 | 32.75  | 3.2 |
| 2049² | 11.37  | 39.7 | 144.1  | 3.1 |
| 4097² | 36.88  | 47.7 | 658.3  | 2.9 |

| Resolution | GPU (s) | GPU GFlop/s | 32 cores (s) | 32 cores GFlop/s |
|---|---|---|---|---|
| 513²  |  3.645 |  6.7 |  2.118 | 12.3 |
| 1025² |  5.127 | 20.5 |  3.698 | 28.2 |
| 2049² | 11.37  | 39.7 | 10.57  | 42.3 |
| 4097² | 36.88  | 47.7 | 43.58  | 43.2 |

From this it is clear that the `KSPSolve` itself is very efficient on the GPU (and clearly beats the CPU), but that there is quite some overhead when we compare it with `SNESSolve` where this difference is not so large anymore.



***GPU Utilisation Evidence — ex19.jl on GH200 (SM90)***

Lets have a look in detail on whether the example actually runs on the GPU:

All GPU runs use a CUDA-enabled PETSc build (cuSPARSE, cuBLAS) with KernelAbstractions.jl providing the residual kernel. The PETSc `GPU %F` column (fraction of flops executed on GPU) and the host↔device transfer logs provide direct evidence of efficient GPU utilisation.

*1. Flop fraction on GPU*

Nearly all floating point work executes on the GPU across all resolutions and all major solver phases:

| Event | GPU %F |
|---|---|
| KSPSolve | 100% |
| PCApply | 100% |
| PCSetUp | 98–99% |
| SNESSolve | 99–100% |

At the kernel level, all key GMRES and multigrid operations run fully on the GPU: `MatMult`, `MatResidual`, `VecMAXPY`, `VecMDot`, `VecAXPBYCZ`, `VecAYPX`, `VecPointwiseMult`, `VecNormalize` all report 100% GPU %F.

*2. Sparse matrix storage and transfers*

System matrices are assembled on the host and uploaded once per Newton iteration via `MatCUSPARSECopyTo`, then all SpMV operations run in cuSPARSE format. Only 3 GpuToCpu copies occur per solve (one per Newton iteration), confirming matrices remain GPU-resident throughout.

| Resolution | Matrix upload (MB) |
|---|---|
| 513²  |    495 |
| 1025² |  1,990 |
| 2049² |  7,950 |
| 4097² | 31,800 |

*3. Vector transfers*

Vectors stay GPU-resident. The number of host↔device copies is small relative to the hundreds of thousands of vector operations performed:

| Resolution | CpuToGpu count | CpuToGpu (MB) | GpuToCpu count | GpuToCpu (MB) |
|---|---|---|---|---|
| 513²  | 37 |    109 | 24 |    42 |
| 1025² | 55 |    437 | 36 |   168 |
| 2049² | 64 |  1,750 | 42 |   672 |
| 4097² | 73 |  6,980 | 48 | 2,690 |

*4. Residual evaluation (KernelAbstractions)*

`MatFDColorApply` performs residual evaluations for the finite-difference Jacobian — reports 0% GPU %F in PETSc's profiler. This is expected: the residual kernel is launched by Julia's CUDA.jl runtime (via KernelAbstractions) and its flops are invisible to PETSc's event system. GPU execution is confirmed indirectly by the GpuToCpu transfer pattern in `MatFDColorApply`: PETSc hands off perturbed vectors, the KA kernel evaluates the residual on the GPU, and the result is returned.
