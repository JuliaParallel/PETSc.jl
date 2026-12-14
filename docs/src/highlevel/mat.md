# Mat

A PETSc matrix (`Mat`) stores a sparse or dense matrix, distributed by rows across MPI processes. It holds the operator of a linear system or the Jacobian of a nonlinear one.

## Overview

PETSc matrices come in these kinds:
- sparse: AIJ (CSR), BAIJ (block CSR) and others;
- dense, for small matrices or dense operations;
- matrix-free: a `MatShell` applies a custom operator.

Sparse and dense matrices are built with a `PetscMat` constructor, shell matrices with `MatShell`. The [v0.5 release notes](../guide/release_notes.md#v0.5.0) list the v0.4 functions these replace.

## Example

```jldoctest mat
julia> using PETSc, SparseArrays

julia> petsclib = PETSc.petsclibs[1];

julia> PETSc.initialize(petsclib)

julia> A = PetscMat(petsclib, sparse([2.0 -1 0; -1 2 -1; 0 -1 2]));

julia> A[2, 1]
-1.0

julia> A * [1.0, 1.0, 1.0]
3-element Vector{Float64}:
 1.0
 0.0
 1.0

julia> PETSc.destroy!(A);
```

## Creating Matrices

### Sparse Matrices (AIJ/CSR Format)

```julia
# A sparse matrix with room for nnz_per_row nonzeros in each row
A = PetscMat(petsclib, num_rows, num_cols, nnz_per_row)

# From a Julia SparseMatrixCSC
using SparseArrays
S = sprand(100, 100, 0.1)
A = PetscMat(petsclib, MPI.COMM_SELF, S)

# A different number of nonzeros per row: one value per row, here for 3 rows
nnz = petsclib.PetscInt[2, 3, 2]
A = PetscMat(petsclib, num_rows, num_cols, nnz)
```

### Dense Matrices

```julia
# Wrap a Julia matrix (no copy)
julia_mat = rand(10, 10)
A = PetscMat(petsclib, julia_mat)
```

### From DM Objects

```julia
# A matrix with the sparsity pattern of the DM
A = PetscMat(dm)
```

### Matrix Shell (Matrix-Free)

```julia
# A shell matrix whose multiply is mult_function(y, x), filling y
A = PETSc.MatShell(mult_function, petsclib, MPI.COMM_SELF, local_rows, local_cols)

# Also with the transpose, the diagonal (for pc_type = jacobi) and z = y + Ax
A = PETSc.MatShell(mult_function, petsclib, MPI.COMM_SELF, local_rows, local_cols;
                   mult_transpose = (y, x) -> ..., diagonal = d -> ..., mult_add = (z, x, y) -> ...)
```

With `mult_transpose`, `transpose(A) * x` and `A' * x` work on the shell.

## Setting Values

```julia
# One entry, with 1-based indices
A[i, j] = value

# Many entries, with PETSc's 0-based indices (hence the `_0b` names).
# A matrix `values` is the block; a vector is read row by row.
PETSc.set_values!(A, rows_0b, cols_0b, values; mode = PETSc.INSERT_VALUES)

# The same call with `MatStencil` rows and columns, for stencil-based assembly
PETSc.set_values!(A, stencils_0b, stencils_0b, values; mode = PETSc.INSERT_VALUES)
```

## Assembly

Assemble a matrix after setting values:

```julia
A[1, 1] = 2.0
A[1, 2] = -1.0
# ...
PETSc.assemble!(A)
```

## Common Operations

```julia
size(A)                    # (rows, cols)
PETSc.ownership_range(A)   # the 1-based rows owned by this process
PETSc.setup!(A)            # MatSetUp
PETSc.destroy!(A)          # free it
```

A `PetscMat` (and a `MatShell`) is an `AbstractMatrix` of the library's scalar type. `A[i, j]` is one C call and reaches only the rows this rank owns; PETSc raises an error for any other row.

`A == B` compares the entries as Julia matrices do: an entry stored in only one of the two counts as zero, so an explicitly stored zero makes no difference, and `NaN != NaN`. It is collective. [`PETSc.equal(A, B)`](@ref PETSc.equal) is PETSc's own `MatEqual`, which is faster but also compares which entries are stored. `A ≈ B` compares Frobenius norms, as for Julia matrices. `collect(A)` and `Matrix(A)` give every rank the whole matrix as a dense `Matrix`, so every rank must call them and each needs memory for all entries. `sum(A)` uses `MatGetRowSum`. `hash(A)` throws, so key a `Dict` of matrices with an `IdDict`. `mapreduce`, and so `sum(f, A)`, `prod`, `maximum`, `minimum`, `extrema`, `count`, `any` and `all`, read only the stored entries of each rank's rows and count `f(0)` for the rest, as for a sparse Julia matrix; they are collective.

An assembled `PetscMat` supports `copy(A)`, `copyto!(B, A)`, `A + B`, `A - B`, `-A`, `α * A` and `A * B` (through `MatMatMult`). Each returns a new matrix and is collective; `A ± B` has the union of the two nonzero patterns. On more than one rank the result has no finalizer, so call `destroy!` on it on every rank.

`A * x` with a `PetscVec` returns a new `PetscVec`. With a Julia vector it is one `MatMult` and returns a `Vector`; it is also collective, and every rank passes the whole `x` and gets the whole product.

## Functions

```@autodocs
Modules = [PETSc]
Pages   = ["mat/mat.jl", "mat/indexing.jl", "mat/assembly.jl", "mat/linalg.jl", "mat/shell.jl"]
```
