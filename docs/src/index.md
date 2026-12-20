# PETSc.jl

!!! note "PETSc.jl 0.5 and 0.6 are breaking releases"
    Code written for 0.4 or 0.5 needs changes. [Upgrading](guide/upgrading.md) goes through them in order, and the [Release notes](guide/release_notes.md) list everything that changed.

[PETSc.jl](https://github.com/JuliaParallel/PETSc.jl) is a Julia wrapper for [PETSc](https://petsc.org/), the Portable, Extensible Toolkit for Scientific Computation. PETSc solves linear, nonlinear and time-dependent problems from partial differential equations in parallel, from a laptop to large HPC systems.

From Julia you write less code than in C, and you can use Julia tools such as automatic differentiation. PETSc.jl ships a prebuilt PETSc library, so a first parallel run works on Linux, macOS and Windows without building PETSc yourself.

Most of the PETSc API is wrapped, with its docstrings. The high-level interface covers only part of the library, and the tests cover only part of the wrappers: functions without tests may not work.

See the PETSc [user guide](https://petsc.org/release/overview/) to learn more about PETSc itself. For Julia examples, see the [examples](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples) and [tests](https://github.com/JuliaParallel/PETSc.jl/tree/main/test).

## How this manual is organized

- **Getting started**: installation, a first example, upgrading from earlier versions and the release notes.
- **Guides**: worked problems (Stokes flow on a `DMStag`, direct solvers) and running PETSc.jl well: performance, HPC systems, GPUs, and a FAQ.
- **High-level interface**: the Julia types and functions for `Vec`, `Mat`, the DMs, `KSP`, `SNES` and `TS`.
- **Low-level interface (LibPETSc)**: the generated wrappers of the C API, one page per PETSc class, and an index from C names to Julia functions.
- **Development**: contributing, the API conventions, and how the low-level wrappers are regenerated.

## The High-Level Interface

The high-level interface works like other Julia packages but exposes only part of PETSc.

For example, PETSc's [KSP](https://petsc.org/release/docs/manual/ksp) linear solvers (including Krylov methods) can be used like the solvers of other Julia packages. See the example in [Getting started](@ref) and the API in [KSP](@ref).

For nonlinear problems, [NonlinearSolve.jl](https://github.com/SciML/NonlinearSolve.jl) can use PETSc's [SNES](https://petsc.org/release/docs/manual/snes) nonlinear solvers as a backend, with automatic sparsity detection and sparse Jacobians.

## The Low-Level Interface

The low-level interface covers most of the PETSc API. It follows the C API closely, so it assumes you know PETSc. It is generated from PETSc's own description of its API; [Regenerating the wrappers](dev/wrapping.md) explains how.

Tao, PETSc's optimization component, has only the low-level interface, plus a `Tao` handle with `destroy!`. Call its `LibPETSc.Tao*` functions directly; the [Tao page](lowlevel/tao.md) lists them.

The high-level interface is built on the low-level one. You can call the low-level interface directly; its functions take the library handle `petsclib` first. This example calls [`PetscGetVersionNumber()`](https://petsc.org/release/docs/manualpages/PetscGetVersionNumber.html):

```julia
using MPI
MPI.Initialized() || MPI.Init()
using PETSc

# Select the appropriate library
petsclib = PETSc.petsclibs[1]

# Initialize PETSc (with logging turned off; the default)
PETSc.initialize(petsclib, log_view=false)

# Call the low-level interface (which always starts with petsclib)
version = LibPETSc.PetscGetVersionNumber(petsclib)

# Print result
println("PETSc $(version[1]).$(version[2]).$(version[3])")

# Finalize
PETSc.finalize(petsclib)
```
