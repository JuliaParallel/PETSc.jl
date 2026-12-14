# DM

A `DM` manages a distributed grid or mesh in PETSc. `DMDA`, `DMStag` and `DMPlex` build on it.

## Overview

A `DM` holds the topology and data layout of a grid and provides:
- distribution of the data across MPI processes
- ghost points and the communication that fills them
- vectors and matrices with the matching parallel layout
- multigrid hierarchies

## DM Types in PETSc

PETSc provides several DM implementations for different mesh types.

### High-Level Interface Available in PETSc.jl

| DM Type | Description |
|---------|-------------|
| **DMDA** | Distributed arrays for structured grids (1D/2D/3D) |
| **DMStag** | Staggered grids for finite volume/difference methods |
| **DMPlex** | Unstructured meshes and the FEM workflow (Gmsh, FE spaces, callbacks, VTK) |

### The DM type is a Julia type

`DMDA`, `DMStag` and `DMPlex` are Julia types, and constructing one returns that type:

```julia
da = PETSc.DMDA(petsclib, comm, (PETSc.DM_BOUNDARY_NONE,), (10,), 1; stencil_width = 1)
da isa PETSc.DMDA{typeof(petsclib), 1}     # true: DM type and dimension
```

All three are subtypes of `LibPETSc.AbstractPetscDM`, which is what a function working on any DM takes. `corners`, `ghost_corners`, `local_indices`, `set_uniform_coordinates!` and `Base.size` are separate methods for `DMDA` and `DMStag`.

`LibPETSc.PetscDM` is the low-level handle: `LibPETSc.DMCreate` and the other C wrappers return it because the DM type is not known when they return. Turn one into a typed handle with [`PETSc.narrow`](@ref):

```julia
d = PETSc.narrow(dm)          # DMDA{L,N}, DMStag{L,N}, DMPlex{L}, or dm unchanged
```

`narrow` queries PETSc, so its return type is a wide `Union` and the call is a dynamic dispatch. One dispatch is cheap, but passing an abstractly typed DM through a hot loop is not, so narrow once behind a function barrier. The accessors that return a DM owned by PETSc (`dm(ksp)`, `dm(snes)`, `dm(ts)`, `coarse_dm`) narrow for you. What they return is a **borrowed** handle: it belongs to the object it came from, and `destroy!` on it does nothing.

### Low-Level Interface Only (via LibPETSc)

The following DM types are available through the low-level `LibPETSc` wrapper and have no high-level Julia interface:

| DM Type | Description | Use Case |
|---------|-------------|----------|
| **DMForest** | Adaptive mesh refinement (AMR) via p4est/p8est | Octree-based adaptivity |
| **DMNetwork** | Graph/network structures | Power grids, pipe networks |
| **DMSwarm** | Particle data management | PIC methods, Lagrangian particles |
| **DMProduct** | Tensor product of DMs | Semi-structured problems |
| **DMSliced** | Sliced representation | Legacy, specialized uses |
| **DMShell** | User-defined DM | Custom implementations |
| **DMComposite** | Composition of multiple DMs | Multi-physics coupling |
| **DMRedundant** | Redundant storage on all ranks | Small coupled systems |

### Using Low-Level DM Types

For these DM types, call the `LibPETSc` functions directly:

```julia
using PETSc, MPI
using PETSc.LibPETSc

# Example: create a DMSwarm (low-level)
petsclib = PETSc.petsclibs[1]
PETSc.initialize(petsclib)
dm = LibPETSc.DMCreate(petsclib, MPI.COMM_WORLD)
LibPETSc.DMSetType(petsclib, dm, "swarm")
# ... configure using LibPETSc functions ...
LibPETSc.DMDestroy(petsclib, dm)
```

!!! note "Contributing"
    Contributions that add high-level interfaces for other DM types are welcome. See the [Contributing](@ref) page for guidelines.

## Functions

```@autodocs
Modules = [PETSc]
Pages   = ["dm/dm.jl"]
```
