# SNES - Low-level Interface

This page lists the generated `LibPETSc` wrappers of the PETSc SNES (scalable nonlinear equations solvers) functions.

The high-level interface is on the [SNES](../highlevel/snes.md) page.

## Overview

The functions come from two files:
- `SNES_wrappers.jl`: creating, configuring and running nonlinear solvers
- `SNESLineSearch_wrappers.jl`: line searches for nonlinear solvers

## Usage

Every function takes a `petsclib` as its first argument:

```julia
using PETSc

# Get the library instance
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Get PETSc types
PetscInt = petsclib.PetscInt

# Create SNES solver
snes = LibPETSc.SNESCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

# Set function and Jacobian (compute_function and compute_jacobian are C function pointers, e.g. from @cfunction)
# LibPETSc.SNESSetFunction(petsclib, snes, r, compute_function, ctx)
# LibPETSc.SNESSetJacobian(petsclib, snes, J, J, compute_jacobian, ctx)

# Configure from command line
LibPETSc.SNESSetFromOptions(petsclib, snes)

# Solve
# LibPETSc.SNESSolve(petsclib, snes, C_NULL, x)

# Get convergence info
reason = LibPETSc.SNESGetConvergedReason(petsclib, snes)

iterations = LibPETSc.SNESGetIterationNumber(petsclib, snes)

println("SNES reason: $(reason), iterations: $(iterations)")

# Clean up
LibPETSc.SNESDestroy(petsclib, snes)
PETSc.finalize(petsclib)
```

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/SNES_wrappers.jl", "autowrapped/SNESLineSearch_wrappers.jl"]
Order   = [:function]
```

### Hand-written helpers

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/extra_wrappers.jl"]
Order   = [:function]
Filter  = t -> startswith(string(nameof(t)), "SNES")
```
