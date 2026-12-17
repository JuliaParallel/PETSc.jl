# Getting started

- [1. Solving a linear system of equations](#1-solving-a-linear-system-of-equations)
- [2. Nonlinear example](#2-nonlinear-example)
- [3. Next steps](#3-next-steps)

### 1. Solving a linear system of equations

Consider the 1D Laplace equation:
```math
\begin{aligned}
{\partial^2 T \over \partial x^2}  = 0, T(0) = 1, T(1) = 11
\end{aligned}
```

```jldoctest getting_started
julia> using PETSc

julia> petsclib = PETSc.petsclibs[1];

julia> PETSc.initialize(petsclib, log_view=false)
```
With `log_view=true` (default `false`), PETSc prints a performance summary of the run when you call `PETSc.finalize(petsclib)`.

Define the number of grid points and their spacing:
```jldoctest getting_started
julia> n   =  11;

julia> Δx  =  1. / (n - 1);
```

Create the matrix and set its coefficients:
```jldoctest getting_started
julia> nnz =  ones(Int64,n); nnz[2:n-1] .= 3;

julia> A   =  PETSc.PetscMat(petsclib,n,n,nnz);

julia> for i=2:n-1
           A[i,i-1] =  1/Δx^2
           A[i,i  ] = -2/Δx^2
           A[i,i+1] =  1/Δx^2
       end

julia> A[1,1]=1; A[n,n]=1;  # boundary conditions (Dirichlet)

julia> PETSc.assemble!(A);  # Assemble the matrix
```
This is a sequential matrix (on one process):
```jldoctest getting_started
julia> A
PETSc seqaij Mat of size (11, 11)
```
The right-hand side `rhs` is a Julia vector:
```jldoctest getting_started
julia> rhs = zeros(n); rhs[1]=1; rhs[11]=11;
```

A `KSP` object is the linear solver for `A`:
```jldoctest getting_started
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="jacobi");
```
Any PETSc command-line option can be passed as a keyword.

Solve the system with `\`:
```jldoctest getting_started
julia> sol = ksp\rhs;

julia> sol ≈ 1:11
true
```
With `ksp_monitor=true`, PETSc prints the residual norm at each iteration:
```julia
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="jacobi", ksp_monitor=true);
julia> sol = ksp\rhs
  0 KSP Residual norm 1.104536101719e+01
  1 KSP Residual norm 4.939635614091e+00
  2 KSP Residual norm 2.410295378065e+00
  3 KSP Residual norm 1.462993806273e+00
  4 KSP Residual norm 1.004123728835e+00
  5 KSP Residual norm 7.700861485629e-01
  6 KSP Residual norm 6.165623662013e-01
  7 KSP Residual norm 4.972507567923e-01
  8 KSP Residual norm 4.074986825669e-01
  9 KSP Residual norm 3.398492183940e-01
 10 KSP Residual norm 3.283015493450e-15
11-element Vector{Float64}:
  1.0
  2.000000000000001
  3.0000000000000013
  4.000000000000001
  5.000000000000002
  6.0
  7.0000000000000036
  8.000000000000002
  9.000000000000004
 10.000000000000002
 11.0
```
The `KSP` type defaults to an iterative solver. To see which solver and preconditioner it uses, add `ksp_view=true`:

```julia
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="jacobi", ksp_monitor=true, ksp_view=true)
```
PETSc then prints, when it solves:
```julia
KSP Object: 1 MPI process
  type: gmres
    restart=30, using classical (unmodified) Gram-Schmidt orthogonalization with no iterative refinement
    happy breakdown tolerance=1e-30
  maximum iterations=10000, initial guess is zero
  tolerances: relative=1e-08, absolute=1e-50, divergence=10000.
  left preconditioning
  using PRECONDITIONED norm type for convergence test
PC Object: 1 MPI process
  type: jacobi
    type DIAGONAL
  linear system matrix, which is also used to construct the preconditioner:
  Mat Object: 1 MPI process
    type: seqaij
    rows=11, cols=11
    total: nonzeros=29, allocated nonzeros=29
    total number of mallocs used during MatSetValues calls=0
      not using I-node routines
```
So this is GMRES with a Jacobi preconditioner. Options select the solver at run time, so the same system can be solved with a direct solver:
```julia
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="lu", ksp_monitor=true, ksp_view=true, ksp_type="preonly");
julia> sol = ksp\rhs;
  0 KSP Residual norm 1.104536101719e+01
  1 KSP Residual norm 2.846442092393e-13
KSP Object: 1 MPI process
  type: preonly
  maximum iterations=10000, initial guess is zero
  tolerances: relative=1e-05, absolute=1e-50, divergence=10000.
  left preconditioning
  not checking for convergence
PC Object: 1 MPI process
  type: lu
    out-of-place factorization
    tolerance for zero pivot 2.22045e-14
    matrix ordering: nd
    factor fill ratio given 5., needed 1.31034
      Factored matrix:
        Mat Object: 1 MPI process
          type: seqaij
          rows=11, cols=11
          package used to perform factorization: petsc
          total: nonzeros=38, allocated nonzeros=38
            not using I-node routines
  linear system matrix, which is also used to construct the preconditioner:
  Mat Object: 1 MPI process
    type: seqaij
    rows=11, cols=11
    total: nonzeros=29, allocated nonzeros=29
    total number of mallocs used during MatSetValues calls=0
      not using I-node routines
```
which converges in one iteration.

To plot the solution:
```julia
julia> using Plots
julia> plot(0:Δx:1,sol, ylabel="solution",xlabel="x")
```

![linear_solution](../assets/img/linear_KSP_solution.png)


A matrix alone doesn't tell PETSc how the problem was discretized (here, finite differences on a 1D grid). PETSc uses that information to distribute the problem over processes and to set up multigrid preconditioners, and its `DM` objects carry it: `DMDA` for collocated finite differences, `DMStag` for staggered finite differences, `DMPlex` for unstructured finite element and finite volume meshes, and `DMForest` for adaptive mesh refinement. Use a `DM` where you can. The [examples](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples) and [tests](https://github.com/JuliaParallel/PETSc.jl/tree/main/test) of `PETSc.jl` show how.

### 2. Nonlinear example
Solve the coupled nonlinear system
```math
\begin{aligned}
x^2 + x y  &= 3 \\
x y + y^2  &= 6
\end{aligned}
```
for ``x`` and ``y``, written as a residual vector ``r``:
```math
r = \binom{ x^2 + x y  - 3} {x y + y^2  - 6}
```

Initialize PETSc:
```jldoctest getting_started
julia> using PETSc, MPI

julia> petsclib = PETSc.petsclibs[1];

julia> PETSc.initialize(petsclib, log_view=false)

julia> PetscScalar = petsclib.PetscScalar;
```
The residual function computes ``r``:
```jldoctest getting_started
julia> function Residual!(rx, snes, x)
           rx[1] = x[1]^2 + x[1] * x[2] - 3
           rx[2] = x[1] * x[2] + x[2]^2 - 6
       end;
```

The Jacobian is
```math
J =
\begin{pmatrix}
\frac{\partial r_1}{ \partial x} & \frac{\partial r_1}{ \partial y}  \\
\frac{\partial r_2}{ \partial x} & \frac{\partial r_2}{ \partial y}  \\
\end{pmatrix}
=
\begin{pmatrix}
2x + y & x  \\
y & x + 2y  \\
\end{pmatrix}
```
In Julia, this is:
```jldoctest getting_started
julia> function updateJ!(J, snes, x)
           J[1, 1] = 2x[1] + x[2]
           J[1, 2] = x[1]
           J[2, 1] = x[2]
           J[2, 2] = x[1] + 2x[2]
           PETSc.assemble!(J)
       end;
```
Create the nonlinear solver (`SNES`) and give it the residual and Jacobian functions:
```jldoctest getting_started
julia> snes = PETSc.SNES(petsclib,MPI.COMM_SELF; ksp_rtol=1e-4, pc_type="none");

julia> r = PETSc.PetscVec(petsclib, zeros(PetscScalar, 2));

julia> PETSc.set_function!(Residual!, snes, r);

julia> J = zeros(2,2);

julia> PJ = PETSc.PetscMat(petsclib,J);

julia> PETSc.set_snes_jacobian!(updateJ!, snes, PJ);
```

Solve from the initial guess ``(2, 3)``:
```jldoctest getting_started
julia> x = PETSc.PetscVec(petsclib, [2.0, 3.0]);

julia> b = PETSc.PetscVec(petsclib, [0.0, 0.0]);

julia> PETSc.solve!(x, snes, b);

julia> isapprox(x[:], [1, 2]; atol = 1e-6)
true
```
which recovers the analytical solution ``(x=1, y=2)``.

Finally, finalize PETSc:
```jldoctest getting_started
julia> PETSc.finalize(petsclib)
```


### 3. Next steps
These examples go further:
1. [laplacian.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/basics/laplacian.jl) - serial Laplacian built from a Julia sparse matrix.
2. [dmda_laplacian.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/dmda_laplacian.jl) - 2D Laplacian with Dirichlet boundary conditions on a `DMDA`, with command lines for several solvers, including multigrid.
3. [ex50.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex50.jl) - 2D parallel `DMDA` Laplacian with Neumann boundary conditions, which needs the null space removed.
4. [snes_ex2.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/basics/snes_ex2.jl) - 1D Laplacian with a nonlinear term, solved by Newton's method. The Jacobian is hand-coded, or computed by automatic differentiation with `-ad_jacobian`.
5. [bratu.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/bratu.jl) - 1D/2D/3D Poisson equation with nonlinear terms, solved in parallel with a `DMDA`, a `SNES` and a hand-coded Jacobian.
6. [porosity_waves.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/porosity_waves.jl) - 1D, 2D or 3D MPI-parallel example of two coupled nonlinear PDEs on a `DMDA`, with a finite-difference Jacobian from a coloring of the stencil.
7. [dmstag_stokes.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmstag/dmstag_stokes.jl) - 2D Stokes flow on a staggered grid (`DMStag`) with a Schur-complement fieldsplit and multigrid; walked through in [Stokes flow on a DMStag](dmstag_stokes.md).

The examples are grouped by topic in [`examples/`](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples): `basics`, `dmda`, `dmstag`, `dmplex` and `ts`.

The [test](https://github.com/JuliaParallel/PETSc.jl/tree/main/test) directory has more usage examples; CI runs it on every commit.

The [Low-level interface](../lowlevel/intro.md) section of the manual covers the direct wrappers of the PETSc C API.
