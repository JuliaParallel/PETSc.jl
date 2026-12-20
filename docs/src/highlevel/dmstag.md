# DMStag

```@meta
CurrentModule = PETSc
```

A `DMStag` manages a staggered grid, as used in finite-difference and finite-volume methods for fluid dynamics. [Stokes flow on a DMStag](../guide/dmstag_stokes.md) walks through a complete solve: residual, Jacobian, free-slip walls and a Schur fieldsplit with a velocity multigrid.

## Overview

DMStag fits problems where:
- variables live at different grid locations (vertices, edges, faces, cell centers)
- a staggered layout is needed for a stable discretization, as in incompressible flow
- a grid location carries several degrees of freedom

### Staggered Grid Layout

A staggered grid stores different quantities at different locations:

**1D**:
- Vertices: Scalar quantities (pressure, temperature)
- Elements: Flux quantities

**2D**:
- Vertices: Corner values
- Edges: Face-normal velocities (u on vertical edges, v on horizontal edges)
- Elements: Cell-centered values (pressure)

**3D**:
- Vertices: Corner values
- Edges: Edge-centered values
- Faces: Face-normal quantities
- Elements: Cell-centered values

## Creating a DMStag

```julia
# 2D staggered grid
dm = DMStag(
    petsclib,
    MPI.COMM_WORLD,
    (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE),  # boundary types
    (nx, ny),                                          # global dimensions
    (dof_vertex, dof_edge, dof_element);               # DOF at each location
    stencil_width = 1,
    stencil_type = PETSc.DMSTAG_STENCIL_BOX,   # with diagonal neighbors; DMSTAG_STENCIL_STAR: axis-aligned only
)

dm isa PETSc.DMStag{typeof(petsclib), 2}   # true: the DM type and the dimension

# 3D staggered grid
dm = DMStag(
    petsclib,
    MPI.COMM_WORLD,
    (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE),
    (nx, ny, nz),
    (dof_vertex, dof_edge, dof_face, dof_element);
    stencil_width = 1,
    stencil_type = PETSc.DMSTAG_STENCIL_BOX,
)
```

## Accessing Data

### Grid Corners and Sizes

```julia
# Get local grid extent (without ghost points)
c = PETSc.corners(dm)
# (; lower, upper, size, nextra). `lower` and `upper` are CartesianIndex{N},
# `size` and `nextra` are NTuple{N,Int}: on a 2D DM they are 2-tuples, and
# `c.size[3]` throws a BoundsError

# Get local grid extent (with ghost points): (; lower, upper, size), no nextra
gc = PETSc.ghost_corners(dm)
```

### Working with Vectors

```julia
# Create global and local vectors
gvec = PETSc.global_vec(dm)
lvec = PETSc.local_vec(dm)

# Transfer data between global and local
# The written vector comes first, the DM follows it
PETSc.global_to_local!(lvec, dm, gvec; mode = PETSc.INSERT_VALUES)
PETSc.local_to_global!(gvec, dm, lvec; mode = PETSc.ADD_VALUES)

# Refresh the ghost points of a local vector from its neighbors, in place
PETSc.local_to_local!(lvec, dm)
```

### Getting Location Indices

```julia
# Get indices (ghost-aware) for accessing specific DOF locations in a local array
indices = PETSc.local_indices(dm)
# `indices.center` and `indices.vertex` are NamedTuples keyed by axis, and a 2D
# DM yields (x = …, y = …) with no `z`

# Get indices (no ghosts) for accessing specific DOF locations in a global array
indices = PETSc.global_indices(dm)
```

### Views by field

[`with_field_views!`](@ref) checks out local vectors and hands the block one view per field. Views are indexed by the element index, ghosts included, like `stencil`, and their types are concrete, so a loop over them compiles to plain array code:

```julia
flow = (PETSc.face_location(dm, 1) => 0, PETSc.face_location(dm, 2) => 0,
        PETSc.element_location(dm) => 0)
c = PETSc.corners(dm)
PETSc.with_field_views!(dm, x_local, r_local; fields = flow, write = (false, true)) do (Vx, Vy, P), (Rx, Ry, Rp)
    for I in c.lower:c.upper
        Rp[I] = Vx[I + CartesianIndex(1, 0)] - Vx[I] + Vy[I + CartesianIndex(0, 1)] - Vy[I]
    end
end
```

Without `fields`, the block gets each whole array, indexed `[I..., slot]` with `slot` from `dof_slot`. `write = false` checks out read-only.

On a DM whose vectors live on the GPU (`dm_vec_type = "hip"` or `"cuda"`, with AMDGPU.jl or CUDA.jl loaded), the views wrap device arrays. Pass them to a KernelAbstractions kernel as they are, with the same indices, and write the loop above as the kernel body. A broadcast over a view runs element by element on the host, because `OffsetArray` doesn't pass its parent's broadcast style on, so broadcast over `parent(view)` instead, which drops the offsets and stays on the device:

```julia
PETSc.with_field_views!(dm, r_local; fields = flow) do (Rx, Ry, Rp)
    parent(Rp) .= 0
end
```

### Locations and stencils

DMStag names a point by where it sits on an element: `DMSTAG_LEFT`, `DMSTAG_DOWN`, `DMSTAG_BACK_DOWN_LEFT`, and so on. Those names shift meaning between dimensions (`DOWN` is the second axis, whatever it's called in your model), so the location functions count axes instead:

```julia
PETSc.vertex_location(dm)        # the element's lower corner
PETSc.face_location(dm, axis)    # the face normal to `axis`, on the lower side
PETSc.edge_location(dm, a, b)    # the edge touching the lower faces of `a` and `b` (3D; the vertex in 2D)
PETSc.element_location(dm)       # the element interior
```

`face_location(dm, ndims(dm))` is the last axis in any dimension. An axis outside `1:ndims(dm)` throws an `ArgumentError`.

[`on_lower_side`](@ref)`(loc, axis)` says whether a location sits on the lower side of its element along `axis` (`LEFT`, `DOWN`, `BACK`). Such points have one more index along that axis than there are elements, which is what an "is this column inside the domain" check needs. It takes no DM, so it can't check `axis` against the dimension.

A stencil addresses one unknown: a location, the element index and a component. [`stencil`](@ref) takes the 1-based element index that `corners` and `ghost_corners` use, and PETSc's 0-based component, as [`dof_slot`](@ref) does. Indices are not bounds-checked, so ghost elements work, and the call allocates nothing:

```julia
I = PETSc.corners(dm).lower
row  = PETSc.stencil(dm, PETSc.face_location(dm, 1), I)
cols = [PETSc.stencil(dm, PETSc.element_location(dm), I),
        PETSc.stencil(dm, PETSc.element_location(dm), I + CartesianIndex(1, 0))]
```

### Assembling with stencils

```julia
J = PETSc.PetscMat(dm)
PETSc.set_values!(J, dm, [row], cols, [-1.0, 1.0]; mode = PETSc.ADD_VALUES)   # row-major block
PETSc.assemble!(J)

PETSc.zero_rows_local!(J, dm, wall_rows; diag = 1.0)   # Dirichlet rows, given as stencils
PETSc.set_values!(b, dm, wall_rows, wall_values)
```

Under `ADD_VALUES`, repeated (row, column) entries in one call are summed. `zero_rows_local!` is collective: a rank that owns no wall passes an empty vector.

A `Vector`, or a prefix view `view(buf, 1:n)` of one, is passed to PETSc without a copy, so one scratch buffer per kind can serve blocks of every size. Any other vector is copied first.

`PetscMat(dm)` stores every coupling the stencil allows, as explicit zeros. To let the first assembly define the pattern instead, call `PETSc.set_matrix_preallocate_only!(dm, true)` before creating the matrix.

For COO assembly, `PETSc.set_matrix_preallocate_skip!(dm, true)` makes `PetscMat(dm)` allocate no storage. Give the matrix its pattern with `set_preallocation_coo_local!(A, rows_0b, cols_0b)` (0-based local indices, ghosts included) or `set_preallocation_coo_local!(A, dm, rows, cols)` (vectors of stencils, one entry per pair), then fill and assemble it with `set_values_coo!(A, vals)`.

An index set of whole fields, for a field split, takes (location, component) pairs:

```julia
flow = LibPETSc.IS(dm, PETSc.face_location(dm, 1) => 0,
                       PETSc.face_location(dm, 2) => 0,
                       PETSc.element_location(dm) => 0)
PETSc.set_fieldsplit_is!(PETSc.pc(ksp), "flow", flow)
length(flow)    # the global number of indices
```

## Setting Coordinates

```julia
# Set uniform coordinates
PETSc.set_uniform_coordinates!(dm, (xmin,), (xmax,))                             # 1D
PETSc.set_uniform_coordinates!(dm, (xmin, ymin), (xmax, ymax))                   # 2D
PETSc.set_uniform_coordinates!(dm, (xmin, ymin, zmin), (xmax, ymax, zmax))       # 3D

# Read the per-axis coordinates: x[i, 1] is the lower face of element i, x[i, 2] its center
PETSc.with_product_coordinates(dm) do x, y
    x[i, 2], y[j, 2]
end
```

## Multigrid and semi-coarsening

A geometric multigrid (`pc_type = "mg"` on a KSP or SNES with the DM set) coarsens by a factor of 2 in every direction. Set another factor per direction with the constructor options `stag_refine_x`, `stag_refine_y` and `stag_refine_z`; a factor of 1 keeps that direction at full resolution on every level. Each coarsened direction needs a number of elements divisible by its factor on every level.

```julia
# coarsen in y only
dm = DMStag(petsclib, comm, bcs, (64, 64), (0, 1, 1); stag_refine_x = 1)
```

A DMDA takes `da_refine_x`, `da_refine_y` and `da_refine_z`.

## Functions

```@autodocs
Modules = [PETSc]
Pages   = ["dm/stag/stag.jl", "dm/stag/locations.jl", "dm/stag/assembly.jl", "dm/stag/coordinates.jl", "dm/stag/field_views.jl"]
```
