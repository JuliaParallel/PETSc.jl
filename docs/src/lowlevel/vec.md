# Vec - Low-level Interface

This page lists the generated `LibPETSc` wrappers of the PETSc Vec functions.

The high-level interface is on the [Vec](../highlevel/vec.md) page.

## Overview

The functions come from three files:
- `Vec_wrappers.jl`: creating vectors, setting and getting values, and vector arithmetic
- `Vecs_wrappers.jl`: scatters, FFTW integration and further vector operations
- `VecTagger_wrappers.jl`: VecTagger, which selects vector entries that meet a criterion

## Usage

Every function takes a `petsclib` as its first argument:

```julia
using PETSc

# Get the library instance
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Get PETSc types
PetscInt = petsclib.PetscInt

# Create a vector
vec = LibPETSc.VecCreate(petsclib, LibPETSc.PETSC_COMM_SELF)
LibPETSc.VecSetSizes(petsclib, vec, PetscInt(10), PetscInt(10))
LibPETSc.VecSetType(petsclib, vec, "seq")  # Set vector type
LibPETSc.VecSetFromOptions(petsclib, vec)

# Set values
LibPETSc.VecSet(petsclib, vec, 1.0)

# Query the vector
n = LibPETSc.VecGetSize(petsclib, vec)
println("Vector size: $n")

# Get values (0-based indexing!)
idx = PetscInt(0)
val = LibPETSc.VecGetValues(petsclib, vec, PetscInt(1), [idx])
println("Value at index 0: $(val[1])")

# Clean up
LibPETSc.VecDestroy(petsclib, vec)
PETSc.finalize(petsclib)
```

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/Vec_wrappers.jl", "autowrapped/Vecs_wrappers.jl", "autowrapped/VecTagger_wrappers.jl"]
Order   = [:function]
```
