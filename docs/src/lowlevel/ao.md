# AO (Application Ordering) - Low-level Interface

An `AO` (application ordering) maps between the ordering of unknowns used by an application and PETSc's parallel ordering, in which each process owns a contiguous range of indices.

## Overview

Use an AO when:
- **The application numbers unknowns differently from PETSc**
- **Reading or writing data in application order**
- **Displaying results in the application's numbering**
- **Coupling to existing code that has its own numbering**

An AO converts in both directions:
- **Application → PETSc**: from your numbering to PETSc's
- **PETSc → Application**: from PETSc's numbering to yours

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Define the mapping (indices must have the library's integer type)
# application[i] is the application index for PETSc index i
PetscInt = petsclib.PetscInt
n = 10
application = PetscInt[9, 8, 7, 6, 5, 4, 3, 2, 1, 0]  # Reverse ordering
petsc = PetscInt[0, 1, 2, 3, 4, 5, 6, 7, 8, 9]        # Natural PETSc ordering

# Create AO object
ao = LibPETSc.AOCreateBasic(petsclib, LibPETSc.PETSC_COMM_SELF, n, application, petsc)

# Convert application indices to PETSc indices
app_indices = PetscInt[0, 5, 9]
LibPETSc.AOApplicationToPetsc(petsclib, ao, length(app_indices), app_indices)
# app_indices now contains corresponding PETSc indices

# Convert PETSc indices to application indices  
petsc_indices = PetscInt[0, 1, 2]
LibPETSc.AOPetscToApplication(petsclib, ao, length(petsc_indices), petsc_indices)
# petsc_indices now contains corresponding application indices

# Cleanup
LibPETSc.AODestroy(petsclib, ao)

PETSc.finalize(petsclib)
```

## Creating AO Objects

### Basic AO

Built from explicit mapping arrays; every process stores the whole mapping:

```julia
# Create from application and PETSc index arrays
ao = LibPETSc.AOCreateBasic(petsclib, comm, n, app_indices, petsc_indices)
```

### Identity Mapping

When application and PETSc orderings are the same, pass the same index array twice:

```julia
idx = PetscInt.(0:n-1)
ao = LibPETSc.AOCreateBasic(petsclib, comm, n, idx, idx)
```

### Memory Scalable

For large problems where storing the whole mapping on every process is too expensive:

```julia
# Each process stores only part of the mapping
ao = LibPETSc.AOCreateMemoryScalable(petsclib, comm, n, app_indices, petsc_indices)
```

## Conversion Operations

### Forward Conversion (Application → PETSc)

```julia
# Convert application indices to PETSc indices; an index outside the mapping becomes -1
indices = PetscInt[1, 3, 5, 7]
LibPETSc.AOApplicationToPetsc(petsclib, ao, length(indices), indices)
# indices are now in PETSc ordering (modified in-place)
```

### Reverse Conversion (PETSc → Application)

```julia
# Convert PETSc indices to application indices
indices = PetscInt[0, 5, 8, 9]
LibPETSc.AOPetscToApplication(petsclib, ao, length(indices), indices)
# indices are now in application ordering (modified in-place)
```

### Index Set Conversion

```julia
# Convert an IS (index set) from application to PETSc ordering, in place
is_app = LibPETSc.ISCreateGeneral(petsclib, LibPETSc.PETSC_COMM_SELF, 3, PetscInt[0, 5, 9],
                                  LibPETSc.PETSC_COPY_VALUES)
LibPETSc.AOApplicationToPetscIS(petsclib, ao, is_app)
# is_app now contains PETSc indices
LibPETSc.ISDestroy(petsclib, is_app)
```

## Parallel Considerations

- Each process passes its own part of the application and PETSc index arrays.
- Converting an index owned by another process involves MPI communication; the AO does it for you.

```julia
# Create parallel AO
ao = LibPETSc.AOCreateBasic(petsclib, MPI.COMM_WORLD, local_n, 
                           local_app_indices, local_petsc_indices)
```

## Common Use Cases

### 1. Reading Data in Application Order

```julia
# Read matrix entries in application ordering
# Then convert to PETSc ordering for assembly

# Application-ordered rows/cols
app_rows = PetscInt[...]
app_cols = PetscInt[...]

# Convert to PETSc ordering
LibPETSc.AOApplicationToPetsc(petsclib, ao, length(app_rows), app_rows)
LibPETSc.AOApplicationToPetsc(petsclib, ao, length(app_cols), app_cols)

# app_rows and app_cols are now in PETSc ordering, ready for MatSetValues
```

### 2. Displaying Results

```julia
# After solve, convert solution indices for output
solution_indices = PetscInt[0, 1, 2, 3, 4]  # PETSc ordering

# Convert to application ordering for display
LibPETSc.AOPetscToApplication(petsclib, ao, length(solution_indices), solution_indices)

# Display in application order
# for i in solution_indices
#     println("Application DOF $i: value = ", solution[i])
# end
```

### 3. Integration with DM

`LibPETSc.DMDAGetAO(petsclib, da)` returns the `AO` that maps a DMDA's natural ordering to its PETSc ordering, for use with the conversion functions above; the DM owns it, so don't destroy it.

## Viewing and Debugging

```julia
# View the mapping (for debugging)
viewer = LibPETSc.PETSC_VIEWER_STDOUT_SELF(petsclib)
LibPETSc.AOView(petsclib, ao, viewer)
```

## AO Types

Available types (set with `AOSetType`):
- **AOBASIC**: every process stores the whole mapping (`AOCreateBasic`)
- **AOMEMORYSCALABLE**: the mapping is distributed over the processes (`AOCreateMemoryScalable`)
- **AOMAPPING**: a mapping that need not be a permutation (`AOCreateMapping`)

## Performance Tips

- **Reuse AO objects**: creating one is expensive for large problems.
- **Batch conversions**: convert arrays rather than single indices.
- **Skip the AO** when the two orderings match.
- **Type**: use `AOMEMORYSCALABLE` for very large problems.

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/AO_wrappers.jl"]
Order   = [:function]
```
