# GPU Support (CUDA, HIP + KernelAbstractions)

PETSc can keep vectors and matrices on the GPU and run many of its solvers there. PETSc.jl hands the device data of a Vec to Julia code, so residuals and other callbacks can run as GPU kernels. Kernels written with [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl) run unchanged on NVIDIA and AMD GPUs and on the CPU.

GPU support needs a PETSc built with CUDA or HIP; the `PETSc_jll` binaries are CPU-only. For NVIDIA GPUs on x86_64 Linux, `PETSc_CUDA_jll` provides one, selected with `PETSc.set_library!(:cuda)`. On other machines (AMD GPUs, or aarch64 such as Grace Hopper) build PETSc yourself; see [Using a custom PETSc build](@ref).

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
petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib)
```

A scheduler that hands each rank one GPU (`CUDA_VISIBLE_DEVICES`, or `--gpus-per-task=1` on SLURM) has the same effect. The option `-device_select_cuda n` (`-device_select_hip n`) overrides the choice.

### GPU-aware MPI

A PETSc built with CUDA checks at startup whether MPI can send device memory, and stops with "your MPI is not GPU-aware" when it cannot. `MPICH_jll` and `MPIABI_jll`, the MPIs PETSc.jl uses by default, cannot. Turn the check off with the option `-use_gpu_aware_mpi 0`, for example `PETSC_OPTIONS="-use_gpu_aware_mpi 0"` in the environment. PETSc then copies the halo values through host memory, which works on any number of ranks and GPUs.

A GPU-aware MPI sends device memory directly. On a cluster that is the system MPI; see [Running on HPC Systems](hpc.md). On a workstation, `MPICH_CUDA_jll` is MPICH built with CUDA; it shares MPICH's ABI, so it pairs with the `MPICH_jll` builds of `PETSc_jll` and `PETSc_CUDA_jll`. MPIPreferences does not list it as a binary, so select it as a system MPI:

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

On two GPUs without that access, GPU-aware MPI is slower than `-use_gpu_aware_mpi 0` for `examples/dmda/ex19.jl`, since MPICH copies through host memory too.

## How it works

Loading CUDA.jl or AMDGPU.jl next to PETSc.jl loads the matching extension (`PETScCUDAExt` or `PETScAMDGPUExt`), which adds device methods for the functions below.

PETSc decides where the data of a Vec lives (host or device) and reports it as a `PetscMemType` from `VecGetArray*AndMemType`. For device memory the extension wraps the pointer as a `CuArray` without copying. `with_local_arrays!` also copies a host Vec to a device array when its partner is on the device, as described below.

## Public API

### `with_local_array!`

`with_local_array!` calls a function with the local arrays of one or more Vecs. With CUDA.jl loaded, a Vec on the device gives a `CuArray` and a Vec on the host a `Vector`:

```julia
using PETSc, CUDA

PETSc.with_local_array!(my_vec; write=true) do arr
    # arr is CuArray on GPU, Vector on CPU
    fill!(arr, 42)
end
```

The array type follows the `PetscMemType` of each Vec, so the same code runs on the CPU and the GPU. Each Vec keeps its own memory, so when one Vec is on the host and the other on the device the arrays have different types. [Writing portable kernels with KernelAbstractions](@ref) passes two Vecs to a kernel.

### `with_local_arrays!`

For a residual callback, `with_local_arrays!(g_fx, l_x) do fx, lx … end` checks out the output and the input Vec as a pair and always hands the kernel arrays on the same side.
With both on the device they wrap device memory; when one is on the host (coarser multigrid levels, PETSc's finite-difference coloring) it is copied to the device and, for the output, copied back on return. Without a GPU extension loaded both are host arrays. The device is synchronized before the arrays go back to PETSc, since the GPU packages launch kernels on their own streams.

### Host code on device Vecs

A common PETSc setup keeps the residual and Jacobian callbacks on the CPU and moves only the solve to the GPU, with `-vec_type hip -mat_type aijhipsparse` (or `cuda` and `aijcusparse`). `with_local_array!`, `with_local_arrays!` and `with_field_views!` give host arrays for device Vecs in two cases:

- No GPU package is loaded. Then every checkout goes through `VecGetArray`, `VecGetArrayRead` or `VecGetArrayWrite`, which work for any Vec type. Pass `-use_gpu_aware_mpi 0` in this setup: PETSc's check for GPU-aware MPI resets Julia's signal handlers, and without a GPU package loaded PETSc.jl can't put them back, so Julia can crash at exit.
- The call passes `memtype = :host`. This lets one program run device kernels on some checkouts and host code on others, on the same Vecs. The default, `memtype = :native`, gives each Vec's own memory as described above, so its result follows the packages loaded in the session: a loop written for host arrays breaks with a scalar-indexing error once another package loads CUDA.jl. Code that must stay on the host passes `memtype = :host`.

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

`using CUDA` loads `PETScCUDAExt`; nothing else needs importing. Write kernels with `@kernel` and take the backend from the array with `KernelAbstractions.get_backend`:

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

The same kernel runs on the CPU for host Vecs and on the GPU for device Vecs.

## Example

[`examples/dmda/ex19.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex19.jl), the 2D driven cavity in the velocity–vorticity–temperature formulation, shows:

- Switching between CPU, CUDA and HIP with the command-line option `-gpu cuda` or `-gpu hip`.
- A residual written with [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl), so it runs on the CPU or on NVIDIA and AMD GPUs.
- `with_local_arrays!` in the residual callback, which also covers the multigrid levels where one Vec is on the host.
- A finite-difference Jacobian from a coloring of the stencil, computed on the device on the finest grid; the coarser multigrid levels use PETSc's own coloring on the host.

To run it on a GPU:

1. Select a PETSc with GPU support; see [Prerequisites](#Prerequisites).
2. Launch it from the `examples/` directory:
   ```bash
   PETSC_OPTIONS="-use_gpu_aware_mpi 0" julia --project dmda/ex19.jl -gpu cuda -da_grid_x 257 -da_grid_y 257 \
       -pc_type mg -pc_mg_levels 4 \
       -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi \
       -snes_monitor -ksp_monitor
   ```
   On several ranks, start it with `mpiexec -n 2 julia …`. Each rank of a node takes its own GPU, as in [One GPU per rank](#One-GPU-per-rank).

!!! note
    With a local build, the `PetscInt` type in your `LocalPreferences.toml` must match it. Check with `grep sizeof_PetscInt $PETSC_DIR/$PETSC_ARCH/include/petscconf.h`.


## Profiling

To profile GPU activity, wrap the solve call with `CUDA.@profile`:

```julia
using CUDA
CUDA.@profile PETSc.solve!(x, snes)
```

This prints a summary of the kernels and memory copies inside the call, from CUDA.jl's own profiler (`trace = true` lists them in order). Under NSight Systems (`nsys launch julia …`), `CUDA.@profile` instead starts and stops the external profiler around the call; `external = true` forces that mode when the detection fails.

## Performance

### Poisson equation (ex45)

[`examples/dmda/ex45.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex45.jl) solves −∇²u = f on the unit cube with CG and geometric multigrid (Chebyshev/Jacobi smoothers), with the same solver on CPU and GPU. Every run takes 12 to 14 CG iterations, so the solve time grows linearly with the number of unknowns. The right panel plots the matrix-vector product rate against the read bandwidth measured on each device with a plain array sum; the lines are the rates at which MatMult would use all of that bandwidth.

![KSPSolve time of ex45 and memory bandwidth use on CPUs and GPUs](../assets/img/ex45_cpu_gpu.png)

- The solve is limited by memory bandwidth, and MatMult runs close to the bandwidth limit on every device. More CPU cores help only until they saturate it: at 257³ (17M unknowns), 64 EPYC cores are 13× faster than one.
- A GPU needs about 10⁶ unknowns to be fully used. At 257³, one A100 is 5× faster than all 64 EPYC cores.
- Two A100, with halos staged through the host, are 1.4× faster than one at 513³ (135M unknowns).

For GPU runs on many nodes with GPU-aware MPI, see [Performance and weak scalability](@ref) on the HPC page.
