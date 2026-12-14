# PetscSection - Low-level Interface

A `PetscSection` describes the layout of degrees of freedom (DOFs) over the points of a mesh. It is used for finite elements and other multi-field problems where different points carry different numbers of DOFs.

## Overview

PetscSection is used to:
- **Define DOF layouts**: how many DOFs sit on each point (vertex, edge, face, cell)
- **Handle multiple fields**: several variables per point
- **Map local to global**: convert between local and global numbering
- **Lay out FEM discretizations**: the DOF distribution of finite elements
- **Work with a DM**: the layout behind mesh-based vectors and matrices

A section maps each point (a mesh entity such as a vertex or cell) to a range of DOFs. It answers:
- How many DOFs are at point `p`?
- What is the offset of the DOFs for point `p`?
- Which field do specific DOFs belong to?

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)
PetscInt = petsclib.PetscInt

# Create a section
section = LibPETSc.PetscSectionCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

# Set chart: range of valid point indices [pStart, pEnd)
LibPETSc.PetscSectionSetChart(petsclib, section, 0, 10)

# Set DOF count for each point
for p in 0:9
    num_dofs = (p < 4) ? 1 : 2  # Different DOFs per point
    LibPETSc.PetscSectionSetDof(petsclib, section, p, num_dofs)
end

# Setup: compute offsets
LibPETSc.PetscSectionSetUp(petsclib, section)

# Query the section
dof = LibPETSc.PetscSectionGetDof(petsclib, section, 5)
println("DOF count for point 5: ", dof)

offset = LibPETSc.PetscSectionGetOffset(petsclib, section, 5)
println("Offset for point 5: ", offset)

# Get total storage size
storage_size = LibPETSc.PetscSectionGetStorageSize(petsclib, section)
println("Total storage size: ", storage_size)

# Cleanup
LibPETSc.PetscSectionDestroy(petsclib, section)

PETSc.finalize(petsclib)
```

This prints:

```
DOF count for point 5: 2
Offset for point 5: 6
Total storage size: 16
```

## Multi-Field Sections

For problems with several fields (for example velocity and pressure):

```julia
# Create section with 2 fields
section = LibPETSc.PetscSectionCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

LibPETSc.PetscSectionSetNumFields(petsclib, section, 2)

# Set field names
LibPETSc.PetscSectionSetFieldName(petsclib, section, 0, "velocity")
LibPETSc.PetscSectionSetFieldName(petsclib, section, 1, "pressure")

# Set chart
LibPETSc.PetscSectionSetChart(petsclib, section, 0, 10)

# Set field components: velocity has 3 components (vx, vy, vz), pressure has 1
LibPETSc.PetscSectionSetFieldComponents(petsclib, section, 0, 3)
LibPETSc.PetscSectionSetFieldComponents(petsclib, section, 1, 1)

# Set DOFs per field per point
for p in 0:9
    LibPETSc.PetscSectionSetFieldDof(petsclib, section, p, 0, 3)  # 3 velocity DOFs
    LibPETSc.PetscSectionSetFieldDof(petsclib, section, p, 1, 1)  # 1 pressure DOF
    LibPETSc.PetscSectionSetDof(petsclib, section, p, 4)          # Total: 4 DOFs
end

LibPETSc.PetscSectionSetUp(petsclib, section)
```

## Constrained DOFs

Mark DOFs as constrained, for example by Dirichlet boundary conditions:

```julia
# Set chart and DOFs, then before PetscSectionSetUp:
# Set constraint DOF count
LibPETSc.PetscSectionSetConstraintDof(petsclib, section, point, num_constrained)

LibPETSc.PetscSectionSetUp(petsclib, section)

# After set-up: specify which of the point's DOFs are constrained
constrained_indices = PetscInt[0, 2]
LibPETSc.PetscSectionSetConstraintIndices(petsclib, section, point, constrained_indices)

# Storage size excluding the constrained DOFs
LibPETSc.PetscSectionGetConstrainedStorageSize(petsclib, section)
```

## Integration with DM

A DM holds a local and a global section:

```julia
# Get the local (ghosted) section of a DM; the DM owns it
local_section = LibPETSc.DMGetLocalSection(petsclib, dm)

# Set a section on a DM
LibPETSc.DMSetLocalSection(petsclib, dm, section)

# Get the global section (owned DOFs only, built on demand)
global_section = LibPETSc.DMGetGlobalSection(petsclib, dm)
```

## Common Workflows

### 1. FEM Discretization

```julia
# Section for P1/Q1 elements on a DMPlex: 1 DOF per vertex, none on other points
pStart, pEnd = LibPETSc.DMPlexGetChart(petsclib, dm)
vStart, vEnd = LibPETSc.DMPlexGetDepthStratum(petsclib, dm, 0)  # vertices are depth 0

section = LibPETSc.PetscSectionCreate(petsclib, comm)

LibPETSc.PetscSectionSetChart(petsclib, section, pStart, pEnd)

for v in vStart:vEnd-1
    LibPETSc.PetscSectionSetDof(petsclib, section, v, 1)
end

LibPETSc.PetscSectionSetUp(petsclib, section)
```

### 2. Point Closure

Get all DOFs in the closure of a point (the point and its boundary):

```julia
# Get the closure of a cell: `closure` holds 2 * npoints entries, (point, orientation) pairs
npoints, closure = LibPETSc.DMPlexGetTransitiveClosure(petsclib, dm, cell, LibPETSc.PETSC_TRUE)

# Map closure points to DOF offsets using the section
for i in 1:npoints
    p = closure[2i - 1]
    dof = LibPETSc.PetscSectionGetDof(petsclib, section, p)
    off = LibPETSc.PetscSectionGetOffset(petsclib, section, p)
    # ... DOFs of point p are off:off+dof-1 ...
end

# Hand the closure array back to PETSc
LibPETSc.DMPlexRestoreTransitiveClosure(petsclib, dm, cell, LibPETSc.PETSC_TRUE, npoints, closure)
```

## Querying Section Properties

```julia
# Get total number of fields
num_fields = LibPETSc.PetscSectionGetNumFields(petsclib, section)

# Get field components
components = LibPETSc.PetscSectionGetFieldComponents(petsclib, section, field)

# Get field name (returns a String)
name = LibPETSc.PetscSectionGetFieldName(petsclib, section, field)

# Get maximum DOF count across all points
max_dof = LibPETSc.PetscSectionGetMaxDof(petsclib, section)

# Clone a section
new_section = LibPETSc.PetscSectionClone(petsclib, section)
```

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/PetscSection_wrappers.jl"]
Order   = [:function]
```
