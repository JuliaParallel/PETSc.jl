# DMPlex (Unstructured Meshes)

DMPlex manages unstructured meshes, stored as a graph of points (cells, faces, edges, vertices). It is used for finite element and finite volume methods.

The high-level interface is on the [DMPlex](../highlevel/dmplex.md) page.

## Overview

DMPlex provides:
- General unstructured mesh topology (simplices, tensor products, polyhedra)
- Mesh partitioning and distribution
- Overlap and ghost cells
- Section-based field layout
- FEM assembly through PetscDS and PetscFE
- Mesh refinement and adaptation

## Basic Usage Pattern

```julia
using PETSc, MPI

petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a simple 2D quadrilateral mesh
dm = LibPETSc.DMPlexCreateBoxMesh(
    petsclib,
    MPI.COMM_WORLD,
    2,                           # dimension
    LibPETSc.PETSC_FALSE,        # simplex (false = tensor/quad)
    [5, 5],                      # faces per dimension
    [0.0, 0.0],                  # lower bounds
    [1.0, 1.0],                  # upper bounds
    [LibPETSc.DM_BOUNDARY_NONE, LibPETSc.DM_BOUNDARY_NONE],  # boundary types
    LibPETSc.PETSC_TRUE,         # interpolate
    0,                           # localizationHeight
    LibPETSc.PETSC_FALSE         # sparseLocalize
)

# Distribute the mesh across processes. In serial no new DM is created and
# both returned handles are NULL; `sf` is the point migration star forest.
sf, dmParallel = LibPETSc.DMPlexDistribute(petsclib, dm, 0)
if dmParallel.ptr != C_NULL
    LibPETSc.DMDestroy(petsclib, dm)
    dm = dmParallel
    LibPETSc.PetscSFDestroy(petsclib, sf)
end

# Set up
LibPETSc.DMSetFromOptions(petsclib, dm)
LibPETSc.DMSetUp(petsclib, dm)

# The section describing the field layout; the DM owns it, do not destroy it
section = LibPETSc.DMGetLocalSection(petsclib, dm)

# Create a global vector
x = LibPETSc.DMCreateGlobalVector(petsclib, dm)

# Cleanup
LibPETSc.VecDestroy(petsclib, x)
LibPETSc.DMDestroy(petsclib, dm)
PETSc.finalize(petsclib)
```

## DMPlex Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMPlex")
```
