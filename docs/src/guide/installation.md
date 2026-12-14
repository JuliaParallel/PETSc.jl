# Installation

## Using pre-built libraries

Install the package with:
```julia
julia> ]
(@v1.12) pkg> add PETSc
```
This installs a pre-built PETSc library (`PETSc_jll`) and `MPI.jl`, which run in serial and in parallel on your machine.

!!! note "Windows Users"
    The Windows binaries of `PETSc_jll` 3.25.4 and later are built with MPI (`MicrosoftMPI_jll`), so PETSc.jl runs natively on Windows in serial and in parallel. CI runs the test suite there, including the MPI tests. With PETSc 3.25.x on Windows, `Tao` objects can only be created before the first `PETSc.finalize`; see `PETSc.tao_usable_after_reinitialize()`.

    For a custom PETSc build, the [Windows Subsystem for Linux](https://en.wikipedia.org/wiki/Windows_Subsystem_for_Linux) is an alternative.

### One `PetscInt` width per process

`PETSc.petsclibs` holds the four scalar variants (`Float64`, `Float32`, `ComplexF64`, `ComplexF32`) of one integer width, `Int64` by default. The `Int64` and `Int32` builds of `PETSc_jll` link external packages (HYPRE, SuperLU_DIST) that export the same symbols with different integer types, so loading both widths into one process is unsafe. To use the `Int32` libraries instead:

```julia
using PETSc
PETSc.set_petscint!(Int32)   # stored in LocalPreferences.toml; restart Julia
```

## Using a custom PETSc build

To use a PETSc with other external packages, or one you compiled yourself, build it as a **dynamic** (shared) library against the same MPI library that MPI.jl uses.

`scripts/build_petsc.sh` in the repository builds such a library: PETSc 3.25 with `Int64` indices, linked against the MPI library MPI.jl loads, with BLAS and LAPACK from Julia's libblastrampoline and with Triangle and CTetGen for simplex meshes. CI uses it to run the test suite on a custom library.

```
scripts/build_petsc.sh ~/petsc -j 4
scripts/build_petsc.sh ~/petsc -- --download-hypre   # with extra configure options
```

It prints the library path on its last line, ready for `set_library!`.

Set the path once with `set_library!`. It is stored in `LocalPreferences.toml`, so no environment variables are needed:

```julia
using PETSc
PETSc.set_library!(
    "/path/to/custom/libpetsc.so";
    PetscScalar = Float64,
    PetscInt    = Int64,
)
# Restart Julia: PETSc.jl then loads your library instead of PETSc_jll.
```

To revert to the bundled binaries: `PETSc.unset_library!()`.

To show the configured library: `PETSc.library_info()`.

To load a library for one session only, without changing the stored preference, call the `PetscLibType` constructor:

```julia
petsclib = PETSc.LibPETSc.PetscLibType("/path/to/custom/libpetsc.so";
                              PetscScalar=Float64, PetscInt=Int64)
PETSc.initialize(petsclib, log_view=true)
# ... your code ...
PETSc.finalize(petsclib)
```

## GPU support

For NVIDIA GPUs on x86_64 Linux, `PETSc_CUDA_jll` provides a PETSc built with CUDA. It is a dependency of PETSc.jl and downloads its binaries only when selected:

```julia
using PETSc
PETSc.set_library!(:cuda)   # restart Julia
```

Other GPU setups need a custom build. See [GPU Support](gpu.md) for both.

## HPC systems

Most clusters need the cluster's own MPI library. [Running on HPC Systems](hpc.md) describes the options.
