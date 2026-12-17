# DMDA (Structured Grids)

DMDA manages logically rectangular grids in 1D, 2D and 3D, for finite difference and finite volume methods.

The high-level interface is on the [DMDA](../highlevel/dmda.md) page.

## Overview

DMDA provides:
- Ghost point exchange for star or box stencils
- Conversion between PETSc and natural ordering
- Several degrees of freedom per grid point
- Boundary types per direction (none, ghosted, periodic)

## Basic Usage Pattern

```julia
using PETSc, MPI

petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Integer type of this PETSc build
PetscInt = petsclib.PetscInt

# Create a 2D structured grid: 10x10 global size, 1 dof per point
dm = LibPETSc.DMDACreate2d(
    petsclib,
    MPI.COMM_WORLD,
    LibPETSc.DM_BOUNDARY_NONE,  # x boundary
    LibPETSc.DM_BOUNDARY_NONE,  # y boundary
    LibPETSc.DMDA_STENCIL_STAR, # stencil type
    PetscInt(10), PetscInt(10),  # global dimensions
    PetscInt(LibPETSc.PETSC_DECIDE), # processes in x
    PetscInt(LibPETSc.PETSC_DECIDE), # processes in y
    PetscInt(1),                 # dof per node
    PetscInt(1),                 # stencil width
    C_NULL, C_NULL               # nodes per process
)

# Set up
LibPETSc.DMSetFromOptions(petsclib, dm)
LibPETSc.DMSetUp(petsclib, dm)

# Local vector, with ghost points
local_vec = LibPETSc.DMCreateLocalVector(petsclib, dm)

# Global vector
global_vec = LibPETSc.DMCreateGlobalVector(petsclib, dm)

# Cleanup
LibPETSc.VecDestroy(petsclib, local_vec)
LibPETSc.VecDestroy(petsclib, global_vec)
LibPETSc.DMDestroy(petsclib, dm)

PETSc.finalize(petsclib)
```

## DMDA Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMDA")
```
