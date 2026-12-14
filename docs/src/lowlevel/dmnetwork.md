# DMNetwork (Network/Graph Problems)

DMNetwork manages problems on networks (graphs) with data on edges and vertices, such as power grids and pipe or transport networks.

## Overview

DMNetwork provides:
- Network topology with edges and vertices
- Components (user data) on edges and vertices
- Coupling of network problems with other DM types
- Distribution across MPI processes
- Algebraic constraints at vertices

## Basic Usage Pattern

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a DMNetwork (returns a PetscDM)
network = LibPETSc.DMNetworkCreate(petsclib, MPI.COMM_WORLD)

# One subnetwork named "main" with 2 edges on 3 vertices
nedges = 2
nvertices = 3
LibPETSc.DMNetworkSetNumSubNetworks(petsclib, network, 1, 1)
edgelist = [0, 1, 1, 2]  # global vertex indices (0-based), two per edge
LibPETSc.DMNetworkAddSubnetwork(petsclib, network, "main", nedges, edgelist)

# Register a component: its name and the size in bytes of its data (0 here).
# Returns the component key.
compkey = LibPETSc.DMNetworkRegisterComponent(petsclib, network, "bus", Csize_t(0))

# DMNetworkAddComponent attaches components to vertices and edges (not shown)

# Lay out the network and set up
LibPETSc.DMNetworkLayoutSetUp(petsclib, network)
LibPETSc.DMSetUp(petsclib, network)

# Create vectors
x = LibPETSc.DMCreateGlobalVector(petsclib, network)

# Cleanup
LibPETSc.VecDestroy(petsclib, x)
LibPETSc.DMDestroy(petsclib, network)

PETSc.finalize(petsclib)
```

## DMNetwork Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMNetwork")
```
