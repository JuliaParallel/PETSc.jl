# Low-Level Interface (LibPETSc)

PETSc.jl gives you two ways to call PETSc:

1. **High-level interface**: Julia wrappers that manage memory, use 1-based indexing and support Julia syntax such as `A[1,2] = 3.0`.
2. **Low-level interface** (`LibPETSc`): direct wrappers of most of the PETSc C API.

This section covers the low-level interface.

## When to Use the Low-Level Interface

Use `LibPETSc` when:

- you need PETSc functionality the high-level interface doesn't wrap
- you're porting PETSc C or Fortran code to Julia
- you need full control over how PETSc objects are created and configured
- you want advanced or experimental PETSc features

For common tasks (creating vectors and matrices, solving linear systems), use the high-level interface.

## Basic Usage Pattern

The low-level interface follows the PETSc C API closely. Every function takes a `petsclib` as its first argument:

```julia
using PETSc

# The library instance for Float64 scalars and Int64 indices
petsclib = PETSc.getlib()

# Initialize PETSc; this also initializes MPI if needed
PETSc.initialize(petsclib)

# Create and use PETSc objects
vec = LibPETSc.VecCreate(petsclib, LibPETSc.PETSC_COMM_SELF)
LibPETSc.VecSetSizes(petsclib, vec, 10, 10)
LibPETSc.VecSetType(petsclib, vec, "seq")  # Set vector type
LibPETSc.VecSetFromOptions(petsclib, vec)

# Work with the vector
LibPETSc.VecSet(petsclib, vec, 1.0)
println("Vector size: ", LibPETSc.VecGetSize(petsclib, vec))

# Clean up
LibPETSc.VecDestroy(petsclib, vec)
PETSc.finalize(petsclib)
```

## Key Concepts

### 1. The `petsclib` Parameter

Every low-level function takes a `petsclib` instance. It selects the PETSc library build to call, which fixes the scalar and integer types (for example Float64 vs Float32, Int32 vs Int64):

```julia
# Library from the prebuilt PETSc binaries: Float64 scalars, Int64 indices
petsclib = PETSc.getlib()

# Access the scalar and integer types
PetscScalar = petsclib.PetscScalar  # The floating-point type (e.g., Float64)
PetscInt = petsclib.PetscInt        # The integer type (e.g., Int64)
PetscReal = petsclib.PetscReal      # The real type (real part of PetscScalar)
```

To use your own PETSc build instead of the prebuilt binaries, see [Using a custom PETSc build](@ref).

**Requirements for custom builds:**
- The library must be built as a shared library (`libpetsc.so` / `.dylib`).
- `PetscScalar` and `PetscInt` must match how your PETSc was configured.
- Your PETSc must be linked against the same MPI that `MPI.jl` uses.
- `[PETSc.petsclibs...]` lists the available libraries.

```@docs
PETSc.LibPETSc
PETSc.LibPETSc.petsclibs
PETSc.LibPETSc.getlib
```

### 2. Zero-Based Indexing

The low-level interface uses 0-based indices (the C convention); the high-level interface uses Julia's 1-based indices:

```julia
# Low-level (0-based)
indices = PetscInt[0, 1, 2]  # First three elements
LibPETSc.VecSetValues(petsclib, vec, 3, indices, values, LibPETSc.INSERT_VALUES)

# High-level (1-based)
vec[1] = value  # First element
```

### 3. Error Handling

The wrappers check PETSc's error code and throw a `LibPETSc.PetscError` when it is nonzero. Outputs come back as return values (for example `VecCreate` returns the new vector), not through `Ref` arguments.

When you `ccall` a PETSc function yourself, wrap the call in `@chk` to get the same check:

```julia
using PETSc.LibPETSc: @chk

@chk ccall((:VecSet, petsclib.petsc_library), LibPETSc.PetscErrorCode,
           (LibPETSc.CVec, PetscScalar), vec, 2.0)
```

### 4. String-valued types

PETSc "string enums" such as `PCType`, `KSPType` or `MatType` are C strings (`typedef const char *PCType`). Every wrapper that takes one accepts a Julia `String`, and every `XGetType` returns a `String`. The registered names are available as constants in `LibPETSc`, so both spellings below are equivalent:

```julia
LibPETSc.MatSetType(petsclib, mat, "seqaij")
LibPETSc.MatSetType(petsclib, mat, LibPETSc.MATSEQAIJ)

LibPETSc.KSPSetType(petsclib, ksp, LibPETSc.KSPGMRES)
LibPETSc.PCSetType(petsclib, pc, LibPETSc.PCILU)
LibPETSc.DMSetType(petsclib, dm, LibPETSc.DMPLEX)
LibPETSc.PetscViewerSetType(petsclib, viewer, LibPETSc.PETSCVIEWERASCII)

LibPETSc.KSPGetType(petsclib, ksp) == LibPETSc.KSPGMRES   # true
```

### 5. Memory Management

Objects created with a `Create` function must be destroyed with the matching `Destroy` function:

```julia
# Create
mat = LibPETSc.MatCreate(petsclib, MPI.COMM_WORLD)
LibPETSc.MatSetSizes(petsclib, mat, m_local, n_local, m_global, n_global)

# ... use mat ...

# Destroy when done
LibPETSc.MatDestroy(petsclib, mat)
```

Objects made by the high-level constructors on a single-process communicator get a finalizer that destroys them. Objects from `LibPETSc` `Create` calls don't.

`PETSc.destroy!` works on every handle, including the ones with no high-level layer (`IS`, `AO`, `PF`, `Tao`). Unlike the raw `Destroy` call, it does nothing on a borrowed handle (see `PETSc.owns`), and it is safe to call twice or after a `finalize`/`initialize` cycle. `length(is)` is an index set's global size.

Some functions hand back memory PETSc allocated and say the caller frees it with `PetscFree()`. `PetscFree` is a C macro; `LibPETSc.PetscFree(petsclib, ptr)` does the same from Julia. `DMCreateFieldIS` and `ISColoringGetIS` (with `PETSC_OWN_POINTER`) copy what they return into Julia `Vector`s and free the C arrays themselves.

```@docs
PETSc.destroy!(::PETSc.LibPETSc.AbstractIS)
PETSc.destroy!(::PETSc.LibPETSc.AbstractAO)
PETSc.destroy!(::PETSc.LibPETSc.AbstractPF)
PETSc.destroy!(::PETSc.LibPETSc.AbstractTao)
Base.length(::PETSc.LibPETSc.AbstractIS)
PETSc.LibPETSc.PetscFree
```

The `Get...Array` functions return a `PetscArray` that points into PETSc's storage. Pass it back to the matching `Restore...Array` function when you are done with it.

```@docs
PETSc.LibPETSc.PetscArray
```

### 6. Assembly

After setting values in a vector or matrix, assemble it:

```julia
# Set values
LibPETSc.VecSetValues(petsclib, vec, n, indices, values, LibPETSc.INSERT_VALUES)

# Assemble
LibPETSc.VecAssemblyBegin(petsclib, vec)
LibPETSc.VecAssemblyEnd(petsclib, vec)
```

## Common Patterns

### Creating and Filling a Vector

```julia
petsclib = PETSc.getlib()
PetscInt = petsclib.PetscInt
PetscScalar = petsclib.PetscScalar

# Create vector
vec = LibPETSc.VecCreate(petsclib, MPI.COMM_SELF)
LibPETSc.VecSetSizes(petsclib, vec, 10, 10)
LibPETSc.VecSetType(petsclib, vec, "seq")  # Set vector type
LibPETSc.VecSetFromOptions(petsclib, vec)

# Set values (0-based indices!)
indices = PetscInt[0, 1, 2, 3, 4]
values = PetscScalar[1.0, 2.0, 3.0, 4.0, 5.0]
LibPETSc.VecSetValues(petsclib, vec, 5, indices, values, LibPETSc.INSERT_VALUES)

# Assemble
LibPETSc.VecAssemblyBegin(petsclib, vec)
LibPETSc.VecAssemblyEnd(petsclib, vec)

# View (print to stdout)
LibPETSc.VecView(petsclib, vec, C_NULL)

# Clean up
LibPETSc.VecDestroy(petsclib, vec)
```

### Creating a Sparse Matrix

```julia
# Create matrix
mat = LibPETSc.MatCreate(petsclib, MPI.COMM_SELF)
LibPETSc.MatSetSizes(petsclib, mat, 5, 5, 5, 5)
LibPETSc.MatSetType(petsclib, mat, "seqaij")
LibPETSc.MatSetUp(petsclib, mat)

# Set values (0-based indexing!)
row = PetscInt[0]
cols = PetscInt[0, 1]
vals = PetscScalar[2.0, -1.0]
LibPETSc.MatSetValues(petsclib, mat, 1, row, 2, cols, vals, LibPETSc.INSERT_VALUES)

# Assemble
LibPETSc.MatAssemblyBegin(petsclib, mat, LibPETSc.MAT_FINAL_ASSEMBLY)
LibPETSc.MatAssemblyEnd(petsclib, mat, LibPETSc.MAT_FINAL_ASSEMBLY)

# View
LibPETSc.MatView(petsclib, mat, C_NULL)

# Clean up
LibPETSc.MatDestroy(petsclib, mat)
```

### Solving a Linear System

```julia
# Create KSP solver
ksp = LibPETSc.KSPCreate(petsclib, MPI.COMM_SELF)
LibPETSc.KSPSetOperators(petsclib, ksp, mat, mat)
LibPETSc.KSPSetFromOptions(petsclib, ksp)

# Solve Ax = b
LibPETSc.KSPSolve(petsclib, ksp, b, x)

# Get convergence info
reason = LibPETSc.KSPGetConvergedReason(petsclib, ksp)

iterations = LibPETSc.KSPGetIterationNumber(petsclib, ksp)

println("Converged in $(iterations) iterations, reason: $(reason)")

# Clean up
LibPETSc.KSPDestroy(petsclib, ksp)
```

## Mixing High-Level and Low-Level Interfaces

Both interfaces use the same handle types, one per PETSc class: `PetscVec`, `PetscMat`, `KSP`, `SNES`, `PetscDM` and so on. `PetscVec(petsclib, 10)` and `LibPETSc.VecCreate` both return a `PetscVec`, so you can pass high-level objects to `LibPETSc` functions directly.

Each handle holds the C pointer in its `ptr` field. In a `ccall`, a handle converts to its C pointer by itself. The C pointer types used in `ccall` signatures (`LibPETSc.CVec`, `LibPETSc.CMat`, `LibPETSc.CDM`, `LibPETSc.CKSP`, `LibPETSc.CSNES`, ...) are aliases of `Ptr{Cvoid}`. The number types depend on the `petsclib`: `PetscInt` is `Int32` or `Int64`, `PetscScalar` is `Float64`, `Float32`, `ComplexF64` and so on, and `PetscReal` is the real part of `PetscScalar`.

```julia
# Create with high-level interface
vec_high = PetscVec(petsclib, 10)

# Use with low-level interface
LibPETSc.VecSet(petsclib, vec_high, 5.0)
LibPETSc.VecView(petsclib, vec_high, C_NULL)
```

## Finding Functions

To find a function:

1. **Check the PETSc manual**: https://petsc.org/release/docs/
2. **Use Julia's help system**: type `?LibPETSc.FunctionName`
3. **Browse the documentation**: see the reference pages for each PETSc class (Vec, Mat, KSP, etc.)
4. **Autocomplete**: in the REPL, type `LibPETSc.Vec` and press Tab to see all Vec functions

## Reference Pages

Low-level functions by class (the sidebar lists the remaining classes):

- [Vec (Vectors)](vec.md)
- [Mat (Matrices)](mat.md)
- [KSP (Linear Solvers)](ksp.md)
- [PC (Preconditioners)](pc.md)
- [SNES (Nonlinear Solvers)](snes.md)
- [TS (Time Stepping)](ts.md)
- [Tao (Optimization)](tao.md)

## Getting Help

If you run into problems:

1. Check the [PETSc documentation](https://petsc.org/release/docs/)
2. Review the [examples](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples)
3. Ask on [Julia Discourse](https://discourse.julialang.org/) with the `petsc` tag
4. Open an issue on [GitHub](https://github.com/JuliaParallel/PETSc.jl/issues)
