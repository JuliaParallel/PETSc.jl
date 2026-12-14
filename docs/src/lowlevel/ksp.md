# KSP - Low-level Interface

This page lists the generated `LibPETSc` wrappers of the PETSc KSP (Krylov subspace methods) functions.

The high-level interface is on the [KSP](../highlevel/ksp.md) page.

## Overview

The functions come from two files:
- `KSP_wrappers.jl`: creating, configuring and running linear solvers
- `KSPGuess_wrappers.jl`: KSPGuess, which builds initial guesses for iterative solvers

## Usage

Every function takes a `petsclib` as its first argument:

```julia
using PETSc

# Get the library instance
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Get PETSc types
PetscInt = petsclib.PetscInt

# Assume mat, b, x are already created

# Create KSP solver
ksp = LibPETSc.KSPCreate(petsclib, LibPETSc.PETSC_COMM_SELF)
LibPETSc.KSPSetOperators(petsclib, ksp, mat, mat)
LibPETSc.KSPSetFromOptions(petsclib, ksp)

# Solve Ax = b
LibPETSc.KSPSolve(petsclib, ksp, b, x)

# Get convergence info
reason = LibPETSc.KSPGetConvergedReason(petsclib, ksp)

iterations = LibPETSc.KSPGetIterationNumber(petsclib, ksp)

# Clean up
LibPETSc.KSPDestroy(petsclib, ksp)
PETSc.finalize(petsclib)
```

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/KSP_wrappers.jl", "autowrapped/KSPGuess_wrappers.jl"]
Order   = [:function]
```
