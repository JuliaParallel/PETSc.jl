# Sys (Runtime, Memory, Strings, Errors) - Low-level Interface

This page lists the PETSc functions that do not belong to a class: initialization and version queries, memory and timing utilities, error handling, string and sorting helpers, MPI helpers (`PetscSplitOwnership`, `PetscGlobalMinMax*`, ...), binary I/O and the `PetscInfo` diagnostics.

`PETSc.initialize(petsclib)` and `PETSc.finalize(petsclib)` call `PetscInitialize` and `PetscFinalize`; do not call those directly.

## Basic Usage

```julia
using PETSc, MPI
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

major, minor, subminor, release = LibPETSc.PetscGetVersionNumber(petsclib)
mem = LibPETSc.PetscMemoryGetCurrentUsage(petsclib)       # bytes used by this process
t0 = LibPETSc.PetscGetCPUTime(petsclib)                    # CPU time [s]; PetscTime is a C inline, not wrapped
LibPETSc.PetscSleep(petsclib, 0.01)
elapsed = LibPETSc.PetscGetCPUTime(petsclib) - t0          # near zero: sleeping uses no CPU time

# Split N = 100 unknowns over the processes of a communicator; returns (local n, global N)
n, N = LibPETSc.PetscSplitOwnership(petsclib, MPI.COMM_WORLD, LibPETSc.PETSC_DECIDE, 100)

PETSc.finalize(petsclib)
```

## Function Reference

### Sys

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/Sys_wrappers.jl"]
Order   = [:function]
```
