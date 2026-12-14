# IS (Index Sets) - Low-level Interface

An index set (`IS`) is a list of integer indices. PETSc uses index sets to describe parallel data distribution, to assemble and extract parts of vectors and matrices, and to map between numberings.

## Overview

Index sets are used for:
- **Parallel data distribution**: which indices each process owns
- **Submatrix and subvector extraction**: which rows and columns to select
- **Scatter and gather**: the source and destination indices of a communication pattern
- **Field splitting**: which DOFs belong to each field
- **Reordering**: permutations, for example to reduce bandwidth

PETSc has several IS types:
- **General IS**: an arbitrary list of indices
- **Stride IS**: evenly spaced indices (first, step, length)
- **Block IS**: indices grouped in blocks of a fixed size
- **Complement IS**: all indices in a range except the given ones

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Get PETSc types
PetscInt = petsclib.PetscInt

# Create an index set from an array of 0-based indices.
# The indices must have the library's PetscInt type (Int64 or Int32, depending on the PETSc build).
indices = PetscInt[0, 2, 4, 6, 8]
is = LibPETSc.ISCreateGeneral(petsclib, LibPETSc.PETSC_COMM_SELF, PetscInt(length(indices)), indices, LibPETSc.PETSC_COPY_VALUES)

# Create a stride index set: indices = first:step:(first + step*(n-1))
is_stride = LibPETSc.ISCreateStride(petsclib, LibPETSc.PETSC_COMM_SELF, PetscInt(10), PetscInt(0), PetscInt(2))  # 0, 2, 4, ..., 18

# Global and local size
n = LibPETSc.ISGetSize(petsclib, is)
local_n = LibPETSc.ISGetLocalSize(petsclib, is)

# The returned array wraps PETSc's memory: use it only until ISRestoreIndices
indices = LibPETSc.ISGetIndices(petsclib, is)
# ... use indices ...
LibPETSc.ISRestoreIndices(petsclib, is, indices)

# Cleanup
LibPETSc.ISDestroy(petsclib, is)
LibPETSc.ISDestroy(petsclib, is_stride)

PETSc.finalize(petsclib)
```

## Common Operations

### Creating Index Sets

```julia
# General index set from array
is = LibPETSc.ISCreateGeneral(petsclib, comm, n, indices, copymode)

# Stride index set: first, first+step, first+2*step, ...
is = LibPETSc.ISCreateStride(petsclib, comm, n, first, step)

# Block index set: n blocks of size blocksize, starting at blocksize*indices[i]
is = LibPETSc.ISCreateBlock(petsclib, comm, blocksize, n, indices, copymode)
```

### Set Operations

```julia
# Union of two index sets
is_union = LibPETSc.ISSum(petsclib, is1, is2)

# Difference: is1 - is2
is_diff = LibPETSc.ISDifference(petsclib, is1, is2)

# Intersection
is_intersect = LibPETSc.ISIntersect(petsclib, is1, is2)

# Complement: all indices in [nmin, nmax) not in is
is_complement = LibPETSc.ISComplement(petsclib, is, nmin, nmax)
```

### Querying Properties

```julia
# Each query returns a PetscBool
is_sorted = LibPETSc.ISSorted(petsclib, is) == LibPETSc.PETSC_TRUE
is_identity = LibPETSc.ISIdentity(petsclib, is) == LibPETSc.PETSC_TRUE
is_perm = LibPETSc.ISPermutation(petsclib, is) == LibPETSc.PETSC_TRUE
```

## Index Set Types

Available through `ISSetType`:
- **ISGENERAL**: a general list of indices
- **ISSTRIDE**: an arithmetic sequence
- **ISBLOCK**: block-structured indices

## Scatter Context

A scatter context moves the entries `is_from` of one vector into the entries `is_to` of another:

```julia
# Create scatter context
scatter = LibPETSc.VecScatterCreate(petsclib, vec_from, is_from, vec_to, is_to)

# Perform scatter operation
LibPETSc.VecScatterBegin(petsclib, scatter, vec_from, vec_to, LibPETSc.INSERT_VALUES, LibPETSc.SCATTER_FORWARD)
LibPETSc.VecScatterEnd(petsclib, scatter, vec_from, vec_to, LibPETSc.INSERT_VALUES, LibPETSc.SCATTER_FORWARD)
LibPETSc.VecScatterDestroy(petsclib, scatter)
```

## Parallel Considerations

- Index sets hold global indices by default.
- Each process stores its own part of a parallel index set; `ISGetLocalSize` returns its length.
- Scatters do the parallel communication for you.

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/IS_wrappers.jl"]
Order   = [:function]
```

## IS Add-ons

Additional IS functions:

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/ISaddons_wrappers.jl"]
Order   = [:function]
```
