# DMDA

A `DMDA` (distributed array) manages a structured grid in 1D, 2D or 3D.

## Overview

`DMDA` fits problems where:
- the grid is logically rectangular
- each grid point has the same number of degrees of freedom
- the stencil is a star or a box

## Creating a DMDA

```julia
# 2D grid example
da = DMDA(
    petsclib,
    MPI.COMM_WORLD,
    (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE),  # boundary types
    (nx, ny),                                          # global dimensions
    1;                                                 # degrees of freedom per node
    stencil_width = 1,
    stencil_type = PETSc.DMDA_STENCIL_STAR,
)

da isa PETSc.DMDA{typeof(petsclib), 2}   # true: the DM type and the dimension
```

The dimension is part of the type, and the accessors return tuples of that length: `PETSc.corners(da).size` is a 2-tuple for the grid above. `PETSc.info(da)` also reports `ndofs` and `procs`.

## Reading the local extent

```julia
c  = PETSc.corners(da)         # (; lower, upper, size), 1-based and inclusive
gc = PETSc.ghost_corners(da)   # the same, with the ghost points
i  = PETSc.info(da)            # (; dim, global_size, procs, ndofs, …)
ndims(da)                      # the dimension
```

## Coloring for a finite-difference Jacobian

```julia
# Each index field name gives its base: _0b is 0-based, _1b is 1-based
c = PETSc.star_fd_coloring(da)
c.row_coo_local_0b     # pass to MatSetPreallocationCOOLocal as is
c.perturb_cols_1b      # indexes Julia arrays
```

## Functions

```@autodocs
Modules = [PETSc]
Pages   = ["dm/da.jl"]
```
