# Tao (Optimization) - Low-level Interface

Tao has no high-level interface in PETSc.jl beyond the `Tao` handle and `destroy!`: call the `LibPETSc.Tao*` functions below directly.

Tao (Toolkit for Advanced Optimization) solves optimization problems: unconstrained, bound-constrained and constrained minimization.

## Overview

Tao provides:
- **Unconstrained**: nonlinear conjugate gradient (CG), limited-memory quasi-Newton (LMVM), Newton line search and trust-region methods, Nelder-Mead
- **Bound-constrained**: bound-constrained versions of these (BLMVM, BNCG, BNLS, BNTR, BNTL), TRON, GPCG
- **Constrained**: augmented Lagrangian (ALMM), interior point methods (IPM, PDIPM)
- **Least-squares**: regularized Gauss-Newton (BRGN), POUNDERS
- **Complementarity**: semismooth (SSILS, SSFLS) and active-set (ASILS, ASFLS) methods
- **PDE-constrained**: linearly constrained augmented Lagrangian (LCL)

A Tao object runs the optimization loop, the line search and the convergence tests, with the same calls for every algorithm.

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a Tao object
tao = LibPETSc.TaoCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

# Set the optimization algorithm (e.g., LMVM, BLMVM, NLS)
LibPETSc.TaoSetType(petsclib, tao, "lmvm")

# Set the objective function and gradient
# LibPETSc.TaoSetObjective(petsclib, tao, objective_function_ptr, C_NULL)
# LibPETSc.TaoSetGradient(petsclib, tao, g_vec, gradient_function_ptr, C_NULL)

# For bound-constrained problems, set variable bounds
# LibPETSc.TaoSetVariableBounds(petsclib, tao, lower_bound_vec, upper_bound_vec)

# Set convergence tolerances
LibPETSc.TaoSetTolerances(petsclib, tao, 1e-8, 1e-8, 1e-8)

# Set maximum iterations
LibPETSc.TaoSetMaximumIterations(petsclib, tao, 1000)

# Set options from command line/options database
LibPETSc.TaoSetFromOptions(petsclib, tao)

# Set initial guess
# LibPETSc.TaoSetSolution(petsclib, tao, initial_vec)

# Solve the optimization problem
# LibPETSc.TaoSolve(petsclib, tao)

# Get solution information
reason = LibPETSc.TaoGetConvergedReason(petsclib, tao)
iter = LibPETSc.TaoGetIterationNumber(petsclib, tao)

println("Tao reason: $(reason), iterations: $(iter)")

# Cleanup
LibPETSc.TaoDestroy(petsclib, tao)

PETSc.finalize(petsclib)
```

## Common Workflow

1. **Create and configure Tao**: `TaoCreate`, `TaoSetType`
2. **Define objective**: `TaoSetObjective`, `TaoSetGradient`, optionally `TaoSetHessian`
3. **Set constraints** (if any): `TaoSetVariableBounds`, `TaoSetConstraints`
4. **Configure solver**: `TaoSetTolerances`, `TaoSetMaximumIterations`
5. **Set initial guess**: `TaoSetSolution`
6. **Solve**: `TaoSolve`
7. **Retrieve solution**: `TaoGetSolution`, `TaoGetConvergedReason`

## Optimization Algorithms

Available through `TaoSetType`:
- **Unconstrained**:
  - `TAOLMVM`: Limited-memory variable metric (quasi-Newton)
  - `TAOCG`: Conjugate gradient methods
  - `TAONM`: Nelder-Mead simplex method
  - `TAONLS`: Newton line search
  - `TAONTL`: Newton trust-region with line search

- **Bound-constrained**:
  - `TAOBLMVM`: Bound-constrained limited-memory variable metric
  - `TAOBNCG`: Bound-constrained conjugate gradient
  - `TAOBQNLS`: Bound-constrained quasi-Newton line search
  - `TAOBNTL`: Bound-constrained Newton trust-region
  - `TAOTRON`: trust-region Newton method

- **Constrained**:
  - `TAOALMM`: Augmented Lagrangian multiplier method
  - `TAOIPM`: Interior point method
  - `TAOPDIPM`: Primal-dual interior point method

- **Least-squares**:
  - `TAOPOUNDERS`: POUNDERs model-based method
  - `TAOBRGN`: Bounded regularized Gauss-Newton

- **Complementarity**:
  - `TAOSSILS`, `TAOSSFLS`: semismooth methods
  - `TAOASILS`, `TAOASFLS`: active-set methods

The types built on an LMVM matrix (`lmvm`, `blmvm`, `bncg`, `bqnls`, `bqnkls`, `bntl` and `bntr`) fail after a `PETSc.finalize`/`PETSc.initialize` cycle in which a `KSP` was created: PETSc 3.25 forgets the LMVM matrix types at `PetscFinalize` and has no public way to register them again, so `TaoSetType` throws with "Unknown Mat type given: lmvmbfgs". Initialize once per Julia session, or restart Julia. `cg`, `nm`, `nls`, `ntr`, `ntl` and `tron` are not affected.

## Convergence Criteria

`TaoSetTolerances(petsclib, tao, gatol, grtol, gttol)` sets the gradient tests. Tao stops when any of them holds:
- ‖g(x)‖ ≤ gatol
- ‖g(x)‖ / |f(x)| ≤ grtol
- ‖g(x)‖ / ‖g(x₀)‖ ≤ gttol

It also stops at the iteration limit (`TaoSetMaximumIterations`) or when f drops below the bound set with `TaoSetFunctionLowerBound`. `TaoSetConstraintTolerances` sets the tolerances on the constraint residual.

## Hessian Options

For second-order methods:
- **Exact Hessian**: provide it with `TaoSetHessian`
- **Finite-difference approximation**: `TaoDefaultComputeHessian` or the matrix-free `TaoDefaultComputeHessianMFFD`
- **Quasi-Newton approximation**: the LMVM methods build one from gradients

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/Tao_wrappers.jl"]
Order   = [:function]
```

## Tao Add-ons

The `TaoLineSearch`, `TaoTerm` and `TaoMonitor` functions:

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/Tao_addons_wrappers.jl"]
Order   = [:function]
```
