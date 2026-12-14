# PC (Preconditioners) - Low-level Interface

A PC preconditions a linear system so that an iterative KSP solver converges in fewer iterations.

## Overview

A preconditioner P approximates A, so that the system P⁻¹Ax = P⁻¹b is easier to solve iteratively than Ax = b. PETSc provides:

- **Basic methods**: Jacobi, block Jacobi, SOR, ILU(k), ICC(k)
- **Multigrid**: algebraic multigrid (GAMG, HYPRE BoomerAMG) and geometric multigrid (MG)
- **Domain decomposition**: additive Schwarz (ASM), block Jacobi with local solves
- **Direct solvers**: LU and Cholesky, built in or through external packages such as MUMPS, SuperLU_DIST and UMFPACK
- **Block preconditioners**: field split and composite preconditioners for coupled systems
- **Matrix-free**: shell preconditioners with a user-supplied apply function

A PC can be used on its own or through the KSP that owns it.

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# A small operator and vectors to apply the preconditioner to
A = PetscMat(petsclib, [2.0 -1.0; -1.0 2.0])
x_vec = PetscVec(petsclib, [1.0, 1.0])
y_vec = PetscVec(petsclib, zeros(2))

# Create a PC object
pc = LibPETSc.PCCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

# Set the preconditioner type (a String or one of the LibPETSc.PC* constants)
LibPETSc.PCSetType(petsclib, pc, LibPETSc.PCILU)

# Set the operator matrix (PCSetUp needs it)
LibPETSc.PCSetOperators(petsclib, pc, A, A)

# Configure preconditioner-specific options
# For ILU: set fill level
LibPETSc.PCFactorSetLevels(petsclib, pc, 2)

# Set options from command line/options database
LibPETSc.PCSetFromOptions(petsclib, pc)

# Set up the preconditioner
LibPETSc.PCSetUp(petsclib, pc)

# Apply the preconditioner: y = P⁻¹ x
LibPETSc.PCApply(petsclib, pc, x_vec, y_vec)

# Cleanup
LibPETSc.PCDestroy(petsclib, pc)
PETSc.destroy!(A); PETSc.destroy!(x_vec); PETSc.destroy!(y_vec)

PETSc.finalize(petsclib)
```

## Integration with KSP

Usually you configure the PC that a KSP owns:

```julia
# Create KSP and get its PC (owned by the KSP)
ksp = LibPETSc.KSPCreate(petsclib, LibPETSc.PETSC_COMM_SELF)
pc = LibPETSc.KSPGetPC(petsclib, ksp)

# Configure the preconditioner
LibPETSc.PCSetType(petsclib, pc, "gamg")

# For GAMG, set additional options
LibPETSc.PCGAMGSetType(petsclib, pc, LibPETSc.PCGAMGAGG)
LibPETSc.PCGAMGSetNlevels(petsclib, pc, 10)
```

## Common Preconditioner Types

Available through `PCSetType`:

### Direct Solvers
- `PCLU`: LU factorization
- `PCCHOLESKY`: Cholesky factorization (symmetric positive definite)
- `PCQR`: QR factorization

### Incomplete Factorizations
- `PCILU`: incomplete LU factorization
- `PCICC`: incomplete Cholesky factorization
- Set the fill level with `PCFactorSetLevels`

### Iterative/Relaxation Methods
- `PCJACOBI`: Jacobi (diagonal scaling)
- `PCSOR`: successive over-relaxation
- `PCPBJACOBI`: point-block Jacobi
- `PCBJACOBI`: block Jacobi with local solves

### Multigrid Methods
- `PCMG`: geometric multigrid
- `PCGAMG`: algebraic multigrid (built into PETSc)
- `PCHYPRE`: HYPRE preconditioners (BoomerAMG, ParaSails, etc.)
- `PCML`: ML algebraic multigrid (Trilinos); needs a PETSc built with ML

### Domain Decomposition
- `PCASM`: additive Schwarz method
- `PCGASM`: generalized additive Schwarz
- `PCBDDC`: balancing domain decomposition by constraints

### Block Preconditioners
- `PCFIELDSPLIT`: field split for coupled systems
- `PCLSC`: least-squares commutators (for saddle-point problems)
- `PCCOMPOSITE`: combine several preconditioners

### Special Purpose
- `PCSHELL`: user-defined shell preconditioner
- `PCNONE`: no preconditioning (identity)
- `PCKSP`: use another KSP as the preconditioner
- `PCREDISTRIBUTE`: redistribute the matrix for better load balance

## Multigrid Configuration

For geometric multigrid (PCMG):
```julia
LibPETSc.PCSetType(petsclib, pc, LibPETSc.PCMG)
LibPETSc.PCMGSetLevels(petsclib, pc, nlevels, C_NULL)  # C_NULL: one communicator for all levels
# Set up grid hierarchy, smoothers, coarse solver
```

For algebraic multigrid (PCGAMG):
```julia
LibPETSc.PCSetType(petsclib, pc, LibPETSc.PCGAMG)
LibPETSc.PCGAMGSetType(petsclib, pc, LibPETSc.PCGAMGAGG)  # Aggregation
LibPETSc.PCGAMGSetNSmooths(petsclib, pc, 1)
LibPETSc.PCGAMGSetThreshold(petsclib, pc, [0.0], 1)
```

## Field Split for Coupled Systems

For systems with several fields (e.g., velocity and pressure):
```julia
LibPETSc.PCSetType(petsclib, pc, LibPETSc.PCFIELDSPLIT)
LibPETSc.PCFieldSplitSetType(petsclib, pc, LibPETSc.PC_COMPOSITE_SCHUR)

# Define fields using index sets
# LibPETSc.PCFieldSplitSetIS(petsclib, pc, "velocity", velocity_is)
# LibPETSc.PCFieldSplitSetIS(petsclib, pc, "pressure", pressure_is)
```

## External Solver Packages

After choosing `PCLU` or `PCCHOLESKY`, `PCFactorSetMatSolverType` selects the package that factors the matrix. The prebuilt `Float64` binaries include MUMPS, SuperLU_DIST and the SuiteSparse solvers (UMFPACK, CHOLMOD, KLU). Other packages, such as MKL Pardiso or STRUMPACK, need a [custom PETSc build](@ref "Using a custom PETSc build").

## Performance Considerations

- **Jacobi/Block Jacobi**: cheap to apply, but iteration counts grow quickly with problem size
- **ILU/ICC**: work for moderately hard problems; set the fill with `PCFactorSetLevels`
- **AMG**: suited to elliptic PDEs; builds the coarse grids from the matrix
- **Direct solvers**: robust, but memory use grows fast for large 3D problems
- **Field split**: the usual choice for coupled multiphysics problems

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/PC_wrappers.jl"]
Order   = [:function]
```
