# DMStag (Staggered Grids)

DMStag manages staggered grids, as used in computational fluid dynamics and geodynamics. Variables can live on vertices, edges, faces and element centers.

The high-level interface is on the [DMStag](../highlevel/dmstag.md) page.

## Overview

DMStag provides:
- Staggered layouts for MAC (marker-and-cell) schemes
- Any number of degrees of freedom on vertices, edges, faces and element centers
- Ghost exchange for staggered variables
- 1D, 2D and 3D grids
- Boundary types per direction

## Basic Usage Pattern

```julia
using PETSc, MPI

petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Integer type of this PETSc build
PetscInt = petsclib.PetscInt

# 2D staggered grid: velocity components on edges, pressure at cell centers
dm = LibPETSc.DMStagCreate2d(
    petsclib,
    MPI.COMM_WORLD,
    LibPETSc.DM_BOUNDARY_NONE,
    LibPETSc.DM_BOUNDARY_NONE,
    PetscInt(10), PetscInt(10),  # global dimensions
    PetscInt(LibPETSc.PETSC_DECIDE),
    PetscInt(LibPETSc.PETSC_DECIDE),
    PetscInt(0),                 # dof per vertex
    PetscInt(1),                 # dof per edge (velocity)
    PetscInt(1),                 # dof per element (pressure)
    LibPETSc.DMSTAG_STENCIL_BOX,
    PetscInt(1),                 # stencil width
    C_NULL, C_NULL
)

# Set up
LibPETSc.DMSetFromOptions(petsclib, dm)
LibPETSc.DMSetUp(petsclib, dm)

# Create vectors
x = LibPETSc.DMCreateGlobalVector(petsclib, dm)

# DMStagGetLocationSlot gives the index of each staggered component

# Cleanup
LibPETSc.VecDestroy(petsclib, x)
LibPETSc.DMDestroy(petsclib, dm)
PETSc.finalize(petsclib)
```

## DMStag Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMStag")
```
