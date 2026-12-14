# DM (Domain Management)

A DM (Domain Management object) connects a mesh, particle set or network to the vectors and matrices defined on it. All DM types share one interface.

The high-level interface is on the [DM](../highlevel/dm.md) page.

## Overview

A DM manages:
- Topology and geometry of computational domains
- Mapping between geometric entities and degrees of freedom
- Distribution of data across MPI processes
- Multi-level representations for multigrid
- Field definitions and discretizations

## Basic Usage Pattern

```julia
using PETSc, MPI

# Initialize
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a DM with a type-specific function (DMDACreate1d, DMPlexCreateBoxMesh, ...);
# the subtype pages show each one

# Set up the DM
LibPETSc.DMSetFromOptions(petsclib, dm)
LibPETSc.DMSetUp(petsclib, dm)

# Create global vectors
x = LibPETSc.DMCreateGlobalVector(petsclib, dm)

# Create matrices
A = LibPETSc.DMCreateMatrix(petsclib, dm)

# Use the DM...

# Cleanup
LibPETSc.VecDestroy(petsclib, x)
LibPETSc.MatDestroy(petsclib, A)
LibPETSc.DMDestroy(petsclib, dm)
PETSc.finalize(petsclib)
```

## DM Subtypes

PETSc provides several DM implementations for different problem types:

- **[DMDA](dmda.md)**: Structured grids (1D, 2D, 3D) with regular topology
- **[DMPlex](dmplex.md)**: Unstructured meshes
- **[DMStag](dmstag.md)**: Staggered grids for finite differences and finite volumes
- **[DMSwarm](dmswarm.md)**: Particle methods, including particle-in-cell
- **[DMForest](dmforest.md)**: Adaptive mesh refinement on a forest of quadtrees or octrees
- **[DMNetwork](dmnetwork.md)**: Problems on networks (graphs)
- **[DMShell and others](dmshell.md)**: DMShell, DMProduct, DMRedundant and DMComposite

## General DM Functions

The following functions work across all DM types:

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl", "DMaddons_wrappers.jl"]
Order   = [:function]
Filter = t -> begin
    name = string(nameof(t))
    # Include only general DM functions, exclude subtype-specific ones
    startswith(name, "DM") && 
    !startswith(name, "DMDA") &&
    !startswith(name, "DMPlex") &&
    !startswith(name, "DMStag") &&
    !startswith(name, "DMSwarm") &&
    !startswith(name, "DMForest") &&
    !startswith(name, "DMNetwork") &&
    !startswith(name, "DMShell") &&
    !startswith(name, "DMProduct") &&
    !startswith(name, "DMRedundant") &&
    !startswith(name, "DMComposite")
end
```
