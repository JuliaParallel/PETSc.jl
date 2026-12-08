# Getting started

- [1. Solving a linear system of equations](#1-solving-a-linear-system-of-equations)
- [2. Nonlinear example](#2-nonlinear-example)
- [3. Next steps](#3-next-steps)

### 1. Solving a linear system of equations

Lets consider the following elliptic equation:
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
Note that if you initialize the PETSc library with the option `log_view=true` you will get a detailed overview of your simulation once you close the library with `PETSc.finalize(petsclib)` (note that it's set to `false` by default). 
Next, lets define the number of gridpoints and the spacing between them with:
```jldoctest getting_started
julia> n   =  11;

julia> Δx  =  1. / (n - 1);
```

Let's first define the matrix with coefficients:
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
This creates a sequential matrix (on one processor):
```jldoctest getting_started
julia> A
PETSc seqaij Mat of size (11, 11)
```
Now, lets define the right-hand-size vector `rhs` as a julia vector:
```jldoctest getting_started
julia> rhs = zeros(n); rhs[1]=1; rhs[11]=11;
```

Next, we define the linear solver for the matrix `A`, which is done by setting a `KSP` solver: 
```jldoctest getting_started
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="jacobi");
```
Note that you can specify all PETSc command-line options as keywords here.

Solving the system of equations is simple:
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
This solves the system of equations with the default (iterative) solver of PETSc. You can find out what is being used by adding the `ksp_view=true` option to the `ksp` object:

```julia
julia> ksp = PETSc.KSP(A; ksp_rtol=1e-8, pc_type="jacobi", ksp_monitor=true, ksp_view=true)
```
which will tell you:
```julia
KSP Object: 1 MPI process
  type: gmres
    restart=30, using Classical (unmodified) Gram-Schmidt Orthogonalization with no iterative refinement
    happy breakdown tolerance 1e-30
  maximum iterations=10000, initial guess is zero
  tolerances: relative=1e-08, absolute=1e-50, divergence=10000.
  left preconditioning
  using PRECONDITIONED norm type for convergence test
PC Object: 1 MPI process
  type: jacobi
    type DIAGONAL
  linear system matrix = precond matrix:
  Mat Object: 1 MPI process
    type: seqaij
    rows=11, cols=11
    total: nonzeros=29, allocated nonzeros=29
    total number of mallocs used during MatSetValues calls=0
      not using I-node routines
```      
So we are using a `gmres` solver with a `jacobi` preconditioner.
The power of PETSc is that you can change the solver on the fly.
We can solve the same system with a direct solver, using:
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
  using NONE norm type for convergence test
PC Object: 1 MPI process
  type: lu
    out-of-place factorization
    tolerance for zero pivot 2.22045e-14
    matrix ordering: nd
    factor fill ratio given 5., needed 1.31034
      Factored matrix follows:
        Mat Object: 1 MPI process
          type: seqaij
          rows=11, cols=11
          package used to perform factorization: petsc
          total: nonzeros=38, allocated nonzeros=38
            not using I-node routines
  linear system matrix = precond matrix:
  Mat Object: 1 MPI process
    type: seqaij
    rows=11, cols=11
    total: nonzeros=29, allocated nonzeros=29
    total number of mallocs used during MatSetValues calls=0
      not using I-node routines
```
which converges, as expected, in 1 iteration.

And since we are using julia, plotting the solution can be done with
```julia
julia> using Plots
julia> plot(0:Δx:1,sol, ylabel="solution",xlabel="x")
```

![linear_solution](../assets/img/linear_KSP_solution.png)


Note that in general, one knows more about the equations than just the matrix entries. In this case, for example, we use a finite difference discretization to solve the equation. We could also have used a finite element code to do the same. 
This is important information that helps PETSc to distribute the problem over several processors, or to setup multigrid preconditioners etc.
PETSc uses the `DM` infrastructure for such cases. `DMDA` is for (collocated) finite differences, `DMStag` for staggered finite differences, `DMPlex` for finite element/finite volume discretisations and `DMForest` for adaptive mesh refinement problems.
If possible, use this infrastructure as it simplifies your life. Have a look at the [examples](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples) or [tests](https://github.com/JuliaParallel/PETSc.jl/tree/main/test) of `PETSc.jl`.

### 2. Nonlinear example
Let's solve the coupled system of nonlinear equations: 
```math
\begin{aligned}
x^2 + x y  &= 3 \\
x y + y^2  &= 6
\end{aligned}
```
for ``x`` and ``y``, which can be written in terms of a residual vector ``r``:
```math
r = \binom{ x^2 + x y  - 3} {x y + y^2  - 6}
```

We start by initializing PETSc:
```jldoctest getting_started
julia> using PETSc, MPI

julia> petsclib = PETSc.petsclibs[1];

julia> PETSc.initialize(petsclib, log_view=false)

julia> PetscScalar = petsclib.PetscScalar;
```
In order to solve this, we need to provide a residual function that computes ``r``:
```jldoctest getting_started
julia> function Residual!(rx, snes, x)
           rx[1] = x[1]^2 + x[1] * x[2] - 3
           rx[2] = x[1] * x[2] + x[2]^2 - 6
       end;
```

In addition, we need to provide the Jacobian:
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
In order to solve this using the PETSc nonlinear equation solvers, you first define the `SNES` solver together with the jacobian and residual functions as 
```jldoctest getting_started
julia> snes = PETSc.SNES(petsclib,MPI.COMM_SELF; ksp_rtol=1e-4, pc_type="none");

julia> r = PETSc.PetscVec(petsclib, zeros(PetscScalar, 2));

julia> PETSc.set_function!(Residual!, snes, r);

julia> J = zeros(2,2);

julia> PJ = PETSc.PetscMat(petsclib,J);

julia> PETSc.set_snes_jacobian!(updateJ!, snes, PJ);
```

You can solve this as:
```jldoctest getting_started
julia> x = PETSc.PetscVec(petsclib, [2.0, 3.0]);

julia> b = PETSc.PetscVec(petsclib, [0.0, 0.0]);

julia> PETSc.solve!(x, snes, b);

julia> isapprox(x[:], [1, 2]; atol = 1e-6)
true
```
which indeed recovers the analytical solution ``(x=1, y=2)``.

If we are done, finalize it with:
```jldoctest getting_started
julia> PETSc.finalize(petsclib)
```


### 3. Next steps 
Now that you have the basics, you can start playing with some more complete examples.
Here some suggestions:
1. [laplacian.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/basics/laplacian.jl) - simple (non-parallel) laplacian example using Julia sparse matrixes
2. [dmda_laplacian.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/dmda_laplacian.jl) - 2D laplacian example with Dirichlet boundary conditions using the `DMDA` framework. Examples are given on how to run it with various (multigrid) solvers.
3. [ex50.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/ex50.jl) - 2D parallel `DMDA` laplacian example with Neumann boundary conditions, which requires the nullspace to be removed.  
4. [snes_ex2.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/basics/snes_ex2.jl) - 1D laplacian with a nonlinear term, solved by Newton's method; the jacobian is hand-coded, or derived by automatic differentiation with `-ad_jacobian`.
5. [Liouville_Bratu_Gelfand.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/Liouville_Bratu_Gelfand.jl) - 1D/2D/3D poisson equation with nonlinear terms. Shows how to combine `DMDA` with `SNES` solvers and solve them in parallel, if you have a jacobian.
6. [porosity_waves.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmda/porosity_waves.jl) 1-D, 2-D or 3-D MPI-parallel example of 2 coupled nonlinear PDEs on a `DMDA`, with a finite-difference Jacobian from a coloring of the stencil.
7. [dmstag_stokes.jl](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmstag/dmstag_stokes.jl) - 2D Stokes flow on a staggered grid (`DMStag`) with a Schur-complement fieldsplit and multigrid; walked through in [Stokes flow on a DMStag](dmstag_stokes.md).

The examples are grouped by topic in [`examples/`](https://github.com/JuliaParallel/PETSc.jl/tree/main/examples): `basics`, `dmda`, `dmstag`, `dmplex` and `ts`.

Working through those examples should give you a fair idea of how to use PETSc. 

If you have further questions, please have a look at the [test](https://github.com/JuliaParallel/PETSc.jl/tree/main/test) directory; this is run automatically every time we make a new commit, and we do our best to keep it working.

Furthermore, the left menu gives additional instructions on how to use the low-level interface.
