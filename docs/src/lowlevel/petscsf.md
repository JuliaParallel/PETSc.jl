# PetscSF (Star Forest) - Low-level Interface

A `PetscSF` (star forest) describes a parallel communication pattern: which local entries (leaves) receive data from which owned entries (roots), on this process or another. PETSc uses it for scatters, ghost updates and parallel reductions.

## Overview

PetscSF is used for:
- **Point-to-point communication**: MPI messages between the processes that share data
- **Scatter and gather**: moving data between processes
- **Halo exchange**: updating ghost values
- **Reductions**: sums, maxima and minima over shared data
- **Irregular communication**: non-uniform data distributions

A star forest consists of:
- **Roots**: data owned by this process
- **Leaves**: data this process needs, from a remote or local root
- **Graph**: which root each leaf comes from

DM ghost-point updates and many other parallel operations in PETSc run on a PetscSF.

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)
PetscInt = petsclib.PetscInt

# Create a star forest
sf = LibPETSc.PetscSFCreate(petsclib, MPI.COMM_WORLD)

# Define communication pattern
# nleaves: number of leaves (data items we need)
# ilocal: local indices for leaves (can be C_NULL if identity)
# iremote: (rank, index) pairs specifying which process/index to get from

nleaves = 5
# number of roots owned locally (for this simple example set equal to nleaves)
nroots = 5
ilocal = PetscInt[0, 1, 2, 3, 4]  # Local indices where data will be stored
iremote = [
    LibPETSc.PetscSFNode(0, 0),
    LibPETSc.PetscSFNode(0, 1),
    LibPETSc.PetscSFNode(0, 2),
    LibPETSc.PetscSFNode(0, 3),
    LibPETSc.PetscSFNode(0, 4),
]

LibPETSc.PetscSFSetGraph(petsclib, sf, nroots, nleaves, ilocal, LibPETSc.PETSC_COPY_VALUES,
                         iremote, LibPETSc.PETSC_COPY_VALUES)

# Setup
LibPETSc.PetscSFSetUp(petsclib, sf)

# Cleanup
LibPETSc.PetscSFDestroy(petsclib, sf)

PETSc.finalize(petsclib)
```

## Communication Operations

### Broadcast (Scatter)

Send data from roots to leaves:

```julia
# Root data: data we own
root_data = Float64[1.0, 2.0, 3.0, 4.0, 5.0]

# Leaf data: buffer to receive data
leaf_data = zeros(Float64, nleaves)

# Broadcast: send root data to leaves (the datatype and op are MPI.jl objects)
LibPETSc.PetscSFBcastBegin(petsclib, sf, MPI.Datatype(Float64), root_data, leaf_data, MPI.REPLACE)
LibPETSc.PetscSFBcastEnd(petsclib, sf, MPI.Datatype(Float64), root_data, leaf_data, MPI.REPLACE)
```

### Reduce

Accumulate data from leaves back to roots:

```julia
# Leaf contributions
leaf_data = Float64[0.1, 0.2, 0.3, 0.4, 0.5]

# Root accumulator
root_data = zeros(Float64, nroots)

# Reduce: accumulate leaf data to roots
LibPETSc.PetscSFReduceBegin(petsclib, sf, MPI.Datatype(Float64), leaf_data, root_data, MPI.SUM)
LibPETSc.PetscSFReduceEnd(petsclib, sf, MPI.Datatype(Float64), leaf_data, root_data, MPI.SUM)
```

### Fetch and Op

Atomically update roots and return their previous values:

```julia
# Fetch the old root value into leaf_updates, then apply op(root, leaf) at the root
leaf_updates = zeros(Float64, nleaves)
LibPETSc.PetscSFFetchAndOpBegin(petsclib, sf, MPI.Datatype(Float64), root_data, leaf_data, leaf_updates, MPI.SUM)
LibPETSc.PetscSFFetchAndOpEnd(petsclib, sf, MPI.Datatype(Float64), root_data, leaf_data, leaf_updates, MPI.SUM)
```

## MPI Operations

Supported MPI operations for reduce (MPI.jl objects):
- `MPI.SUM`: sum
- `MPI.MAX`: maximum
- `MPI.MIN`: minimum
- `MPI.REPLACE`: replace (last write wins)
- `MPI.PROD`: product

The communication functions (`PetscSFBcastBegin/End`, `PetscSFReduceBegin/End`, `PetscSFFetchAndOpBegin/End`) are hand-written wrappers, because PETSc's API extractor skips functions that take an `MPI_Datatype`. They accept `Array`s or raw pointers and keep the arrays alive during each call. Keep the arrays alive between `Begin` and `End` too: PETSc reads and writes them until `End` returns.

## Star Forest Types

Available through `PetscSFSetType`:
- **PETSCSFBASIC**: point-to-point MPI messages
- **PETSCSFNEIGHBOR**: MPI neighborhood collectives
- **PETSCSFALLGATHERV**: MPI all-gather (variable counts)
- **PETSCSFALLGATHER**: MPI all-gather
- **PETSCSFGATHERV**: MPI gather (variable counts)
- **PETSCSFGATHER**: MPI gather
- **PETSCSFALLTOALL**: MPI all-to-all

## Graph Queries

```julia
# Get the graph: root count, leaf count, leaf locations and remote (rank, index) pairs.
# `ilocal` is `nothing` when the leaves are contiguous [0, nleaves); the arrays are
# owned by the SF and valid until it changes.
nroots, nleaves, ilocal, iremote = LibPETSc.PetscSFGetGraph(petsclib, sf)
for leaf in 1:nleaves
    node = iremote[leaf]          # node.rank, node.index
end
```

## Embedded Star Forests

Keep only the edges that reach a subset of the roots (indices are not renumbered):

```julia
selected = PetscInt[0, 2, 4]   # roots to keep on this process
esf = LibPETSc.PetscSFCreateEmbeddedRootSF(petsclib, sf, length(selected), selected)
```

## Common Use Cases

### 1. Ghost Point Updates (Halo Exchange)

```julia
# After modifying owned data, update ghost points: broadcast roots to leaves
LibPETSc.PetscSFBcastBegin(petsclib, sf, MPI.Datatype(Float64), local_data, ghost_data, MPI.REPLACE)
LibPETSc.PetscSFBcastEnd(petsclib, sf, MPI.Datatype(Float64), local_data, ghost_data, MPI.REPLACE)
```

### 2. Parallel Assembly

```julia
# After local assembly, accumulate contributions from other processes at the owners
LibPETSc.PetscSFReduceBegin(petsclib, sf, MPI.Datatype(Float64), local_contrib, global_data, MPI.SUM)
LibPETSc.PetscSFReduceEnd(petsclib, sf, MPI.Datatype(Float64), local_contrib, global_data, MPI.SUM)
```

### 3. DM Point Communication

```julia
# Get the point SF of a DM (describes the point distribution); the DM owns it
dm_sf = LibPETSc.DMGetPointSF(petsclib, dm)

# Use it to communicate point-based data
```

## Performance Considerations

- **Type**: `PETSCSFNEIGHBOR` is often fastest for structured grids.
- **Reuse SF objects**: building the communication pattern is expensive.
- **Batch communications**: combine several small messages into one when possible.

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/PetscSF_wrappers.jl"]
Order   = [:function]
```

### Communication (hand-written wrappers)

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/extra_wrappers.jl"]
Order   = [:function]
Filter  = t -> startswith(string(nameof(t)), "PetscSF")
```
