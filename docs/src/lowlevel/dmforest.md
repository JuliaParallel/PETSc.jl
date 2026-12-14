# DMForest (Adaptive Mesh Refinement)

DMForest manages adaptive mesh refinement (AMR) on a forest of quadtrees (2D) or octrees (3D).

## Overview

DMForest provides:
- Adaptive mesh refinement and coarsening
- The p4est library as backend
- Multi-level mesh hierarchies for multigrid
- Metric-based adaptation
- Label-based adaptation

## Basic Usage Pattern

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a DMForest
forest = LibPETSc.DMCreate(petsclib, MPI.COMM_WORLD)
LibPETSc.DMSetType(petsclib, forest, LibPETSc.DMFOREST)
# Set the dimension
LibPETSc.DMSetDimension(petsclib, forest, 2)

# Set the topology by name
LibPETSc.DMForestSetTopology(petsclib, forest, "brick")

# Base DM (the coarse mesh): a DMPlex box mesh
base_dm = LibPETSc.DMPlexCreateBoxMesh(
    petsclib, MPI.COMM_WORLD, 2, LibPETSc.PETSC_FALSE,
    [2, 2], [0.0, 0.0], [1.0, 1.0], [LibPETSc.DM_BOUNDARY_NONE, LibPETSc.DM_BOUNDARY_NONE], LibPETSc.PETSC_TRUE, 0, LibPETSc.PETSC_FALSE
)
LibPETSc.DMForestSetBaseDM(petsclib, forest, base_dm)

# Set initial refinement level
LibPETSc.DMForestSetInitialRefinement(petsclib, forest, 2)

# Adjacency dimension and partition overlap start unset (negative); set them
LibPETSc.DMForestSetAdjacencyDimension(petsclib, forest, 0)
LibPETSc.DMForestSetPartitionOverlap(petsclib, forest, 0)

# Set up. DMSetFromOptions is left out so that runtime options do not change
# this example.
LibPETSc.DMSetUp(petsclib, forest)

# A new forest with the same base DM and settings. Adapt it with
# DMForestSetAdaptivityForest / DMForestSetAdaptivityLabel before DMSetUp
adapted = LibPETSc.DMForestTemplate(petsclib, forest, MPI.COMM_WORLD)

# Cleanup
LibPETSc.DMDestroy(petsclib, adapted)
LibPETSc.DMDestroy(petsclib, forest)
LibPETSc.DMDestroy(petsclib, base_dm)

PETSc.finalize(petsclib)
```

## DMForest Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMForest")
```
