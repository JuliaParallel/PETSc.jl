# DMPlex (Unstructured Meshes + FEM)

DMPlex manages unstructured meshes. With PetscFE and PetscDS it covers the finite element workflow: mesh creation, field discretization, residual and Jacobian assembly from pointwise callbacks, boundary conditions, VTK output and Lagrangian mesh advection.

## Overview

The typical workflow is:

1. **Create a mesh**: from a Gmsh file or as a built-in box mesh.
2. **Set up finite elements**: velocity, pressure, auxiliary fields.
3. **Define the PetscDS**: attach pointwise residual/Jacobian callbacks.
4. **Set boundary conditions**: Dirichlet via `add_boundary!`.
5. **Configure SNES**: attach the FEM assembly and the null spaces.
6. **Time loop**: solve, update history fields, write VTK.

A worked example is [`examples/dmplex/ex62b.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex62b.jl) (2D/3D Stokes with Maxwell viscoelasticity and power-law rheology); [`ex62b_sinking.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex62b_sinking.jl) lets its inclusion sink on a mesh that moves with the flow.

---

## Creating a Mesh

### From a Gmsh file

```julia
using PETSc, MPI, LinearAlgebra
MPI.Init()
petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib)

dm = PETSc.DMPlex(petsclib, MPI.COMM_WORLD; dm_plex_filename = "mesh.msh")
```

Any option `DMSetFromOptions` reads can be passed as a keyword argument, such as `dm_refine = N` (uniform refinement) or `dm_plex_dim = D` (the mesh dimension).

### Box mesh (built-in)

```julia
dm = PETSc.DMPlex(petsclib, MPI.COMM_WORLD, 2, true, [10, 10])
#                                            ^dim  ^simplex  ^faces
```

`simplex = true` gives triangles (2D) or tetrahedra (3D); `false` gives quadrilaterals or hexahedra.

---

## Finite Element Setup

### Creating FE spaces

```julia
dim     = ndims(dm)
simplex = PETSc.issimplex(dm)

# P2 velocity (dim components, degree 2)
fe_vel = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, simplex;
                                  degree = 2, prefix = "vel_")

# Discontinuous P1 pressure (1 component, degree 1)
opts = PETSc.PetscOptions(petsclib; pres_petscdualspace_lagrange_continuity = 0)
fe_pres = PETSc.with_options(opts) do
    PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex;
                            degree = 1, prefix = "pres_")
end

# Lagrange P1 (explicit degree, no PetscOptions lookup)
fe_p1 = PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, dim, simplex, 1)

# Copy quadrature rule from velocity to pressure for consistency
PETSc.copy_quadrature!(fe_pres, fe_vel)
```

### Attaching FE spaces to the DM

```julia
PETSc.set_field!(dm, 0, fe_vel)    # field 0 = velocity
PETSc.set_field!(dm, 1, fe_pres)   # field 1 = pressure
PETSc.create_ds!(dm)               # finalize the PetscDS
```

### Naming objects

```julia
PETSc.set_name!(fe_vel, "velocity")
PETSc.set_name!(dm, "stokes")
```

---

## Pointwise Callbacks

PETSc's FEM assembly calls C function pointers at each quadrature point. Four macros (`@simple_fn`, `@residual_fn`, `@jacobian_fn`, `@bd_fn`) build these `@cfunction` wrappers from Julia functions. Their first argument is the library (or its type), which sets the C types; it is evaluated when the macro expands, so it must be a global defined before the macro call.

### `@simple_fn`: boundary / exact-solution functions

Signature: `f(t, x, u, ctx)`, where `x` is the coordinate vector and `u` the output vector.

```julia
function bg_vel(t, x, u, ctx)
    u[1] = x[1] * 0.1    # Vx = exx * x
    u[2] = x[2] * (-0.1) # Vy = eyy * y
end
const bg_vel_ptr = PETSc.@simple_fn(petsclib, bg_vel)
```

### `@residual_fn`: f0 / f1 residual and post-processing functions

Signature: the PETSc pointwise signature, `dim_`, `Nf`, `NfAux`, `uOff`, `uOff_x`, `u`, `u_t`, `u_x`, `aOff`, `aOff_x`, `a`, `a_t`, `a_x`, `t`, `x`, `nC`, `cst`, `out`. The macro's third argument is the number of output components.

```julia
function f0_p(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
              aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, f0)
    f0[1] = 0.0
    for d in 0:dim_-1; f0[1] -= u_x[d*dim_+d+1]; end
end
const f0_p_ptr = PETSc.@residual_fn(petsclib, f0_p, 1)
```

### `@jacobian_fn`: g0/g1/g2/g3 Jacobian functions

Same signature as `@residual_fn`, with an extra `utShift` argument before `x`.

```julia
function g1_pu(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
               aOff, aOff_x, a, a_t, a_x, t, utShift, x, nC, cst, g1)
    for d in 0:dim_-1; g1[d*dim_+d+1] = -1.0; end
end
const g1_pu_ptr = PETSc.@jacobian_fn(petsclib, g1_pu, dim_*dim_)
```

!!! note "Automatic differentiation"
    A Jacobian callback can differentiate the residual's flux with ForwardDiff. The `g3_uu` of `examples/shared/inclusion_stokes.jl` (used by `ex62b.jl`) does this for a power-law Maxwell stress:
    ```julia
    τ(∇u) = deviatoric_stress(strain_rate(∇u, dim), τ_old, c, phase)
    J = ForwardDiff.jacobian(τ, [u_x[k] for k in 1:dim*dim])
    ```

---

## PetscDS: Residuals, Jacobians, and Constants

```julia
ds = PETSc.ds(dm)

# Residual callbacks (f0 = volume source, f1 = flux)
PETSc.set_residual!(ds, 0, f0_u_ptr, f1_u_ptr)   # momentum
PETSc.set_residual!(ds, 1, f0_p_ptr, C_NULL)       # continuity

# Jacobian blocks (fieldI, fieldJ, g0, g1, g2, g3)
PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
PETSc.set_jacobian!(ds, 0, 1, C_NULL, C_NULL, g2_up_ptr, C_NULL)
PETSc.set_jacobian!(ds, 1, 0, C_NULL, g1_pu_ptr, C_NULL, C_NULL)

# Preconditioner Jacobian (can differ from the true Jacobian)
PETSc.set_jacobian_preconditioner!(ds, 1, 1, g0_pp_ptr, C_NULL, C_NULL, C_NULL)

# Exact solution (for manufactured solution tests / Dirichlet BCs)
PETSc.set_exact_solution!(ds, 0, exact_vel_ptr)
PETSc.set_exact_solution!(ds, 1, exact_pres_ptr)

# Constants (read by all callbacks as the `cst` argument)
PETSc.set_constants!(ds, [mu, rho, gravity, dt])
```

---

## Boundary Conditions

```julia
# Get the boundary label (created by Gmsh or DMPlexCreateBoxMesh)
label = PETSc.label(dm, "Face Sets")

# Dirichlet (essential) BC on velocity (field 0), boundary tag 1
PETSc.add_boundary!(dm,
    LibPETSc.DM_BC_ESSENTIAL, "wall", label,
    PetscInt[1],    # boundary tag values
    0,              # field index
    PetscInt[],     # components (empty = all)
    exact_vel_ptr)
```

To give each wall of a box mesh its own boundary label, split the `"marker"` label with `DMCreateLabel`, `DMGetStratumIS` and `DMLabelInsertIS`, as `create_split_boundary_labels!` in examples/dmplex/ex69.jl does.

---

## Auxiliary Fields

Auxiliary fields carry per-cell data (a phase, a history stress) that callbacks read from the `a` and `aOff` arguments.

```julia
# Clone the primary DM and set up DG-P0 auxiliary fields
dm_aux = PETSc.clone(dm)

fe_phase = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex;
                                    degree = 0, prefix = "phase_")
fe_tau   = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim*dim, simplex;
                                    degree = 0, prefix = "tau_")
PETSc.set_field!(dm_aux, 0, fe_phase)
PETSc.set_field!(dm_aux, 1, fe_tau)
PETSc.create_ds!(dm_aux)

aux = PETSc.global_vec(dm_aux)
# ... fill aux, e.g. with PETSc.project_function! ...

# Attach a local vector, with its ghost values, so that callbacks see it as `a`
aux_local = PETSc.global_to_local!(PETSc.local_vec(dm_aux), dm_aux, aux)
PETSc.set_auxiliary_vec!(dm, aux_local)
```

---

## Projection and L² Norms

```julia
# Project exact functions onto a DM vector (initialization / BCs)
PETSc.project_function!(u, dm, 0.0, [vel_fn_ptr, pres_fn_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)

# Project residual-style callbacks onto a DM vector (post-processing)
PETSc.project_field!(out_vec, dm_out, t, u, [copy_vel_ptr, copy_pres_ptr, compute_tau_3x3_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)

# L² error vs. exact solution
err = PETSc.l2diff(dm, t, [exact_vel_ptr, exact_pres_ptr], nothing, u)
```

---

## SNES Integration and Null Spaces

```julia
# Wire FEM residual/Jacobian assembly into the SNES
PETSc.set_snes_local_fem!(dm)

# The constant pressure (field 1) is the null space of the Jacobian and of the
# pressure block of a fieldsplit
PETSc.set_constant_nullspace!(dm, 1)

# Attach constant null space directly to the pressure FE
PETSc.compose_constant_nullspace!(fe_pres)

# Propagate the discretization and the null space to coarser MG levels
let cdm = PETSc.coarse_dm(dm)
    while convert(Ptr{Cvoid}, cdm) != C_NULL
        PETSc.copy_disc!(cdm, dm)
        PETSc.set_constant_nullspace!(cdm, 1)
        cdm = PETSc.coarse_dm(cdm)
    end
end
```

---

## VTK Output

```julia
# Write a vector to a VTU file, one file for all ranks
PETSc.save_vtk(out_vec, "solution.vtu")

# Mark tensor fields so ParaView shows them as tensors (examples/shared/vtk_tensor.jl)
include("vtk_tensor.jl")
vtk_merge_tensor(fname, "strainrate", "tau")
```

`save_vtk` opens a `PetscViewerVTK` and calls `VecView`. In parallel PETSc gathers every rank's piece into one file.
PETSc writes a field with more than 3 components as separate scalar arrays. `vtk_merge_tensor` merges each named field back into one 9-component array and lists it as a tensor, so that ParaView shows 3 × 3 tensors. It rewrites the file, so call it on one rank only. It is part of the examples, not of PETSc.jl.

### Writing a ParaView PVD animation file

A `.pvd` file lists the `.vtu` file of every step with its time, so ParaView plays them as an animation. `examples/dmplex/ex62b_sinking.jl` writes it with:

```julia
function write_pvd(file, entries)
    dir = dirname(abspath(file))
    open(file, "w") do io
        println(io, """<?xml version="1.0"?>""")
        println(io, """<VTKFile type="Collection" version="0.1">""")
        println(io, "  <Collection>")
        for (t, vtu) in entries
            timestep = round(t; sigdigits = 10)
            println(io, """    <DataSet timestep="$timestep" file="$(relpath(vtu, dir))"/>""")
        end
        println(io, "  </Collection>")
        println(io, "</VTKFile>")
    end
end
```

Call it after every step, with `entries` the `(t, path)` pairs of the files written so far, so the collection can be opened while the run goes on.

---

## Lagrangian Mesh Advection

For moving-mesh simulations, move the vertices by Δt times the velocity there and hand the coordinates back to the DM:

```julia
# The velocity at the vertices: its P1 (Q1) interpolant
dm_p1 = PETSc.clone(dm)
PETSc.set_field!(dm_p1, 0, PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, dim, simplex, 1))
PETSc.create_ds!(dm_p1)
vel_p1, vel_p1_local = PETSc.global_vec(dm_p1), PETSc.local_vec(dm_p1)
PETSc.project_field!(vel_p1, dm_p1, 0.0, u, [copy_vel_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
PETSc.global_to_local!(vel_p1_local, dm_p1, vel_p1)

# x ← x + Δt v. The local coordinates and the local P1 vector both hold dim values per
# vertex in point order. DMSetCoordinatesLocal drops the DM's stale global coordinates;
# clones of dm keep their own reference and need the call too.
coords = LibPETSc.DMGetCoordinatesLocal(petsclib, dm)
LibPETSc.VecAXPY(petsclib, coords, dt, vel_p1_local)
LibPETSc.DMSetCoordinatesLocal(petsclib, dm, coords)
```

!!! warning "Mesh distortion"
    Pure Lagrangian advection distorts the mesh over time, and the solver converges more slowly. With background deformation (`-sol bg` in `ex62b.jl`) the mesh does not need to move. A long run with large displacements, such as many steps of `ex62b_sinking.jl`, needs periodic remeshing.

---

## Examples

Each example checks its own result and exits with an error when the check fails.
The header of each file lists the equations, the options and the oracle.
The examples read their own parameters (`-N`, `-dim`, `-sol` and the like) from PETSc's options database with `get(PETSc.global_options(petsclib), key, default)`, so PETSc's list of unused options at the end of a run shows only options nothing read, such as a misspelled one.

| Example | Problem | Oracle of the default run |
|---------|---------|---------------------------|
| [`ex12.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex12.jl) | −∇·(κ∇u) = f, κ = 1 + y or 1 + u (ex12.c) | L² order 2 for P1, u = \|x\|² exact for degree ≥ 2 |
| [`ex17.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex17.jl) | linear elasticity (ex17.c), CG with GAMG and the rigid-body modes | L² order 2 for Q1 on `elas_quad`; `elas_quad` exact for k ≥ 2, `elas_axial_disp` exact for any k |
| [`ex62.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex62.jl) | isoviscous Stokes, Taylor–Hood (ex62.c) | L² orders 3 (velocity) and 2 (pressure); the quadratic solution exact |
| [`ex69.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex69.jl) | variable-viscosity Stokes, the SolKx benchmark (ex69.c) | L² orders k + 1 (velocity) and k (pressure) against the exact SolKx solution |

```bash
julia --project=examples examples/dmplex/ex12.jl -coeff nonlinear -dim 3 -N 4
julia --project=examples examples/dmplex/ex17.jl -sol_type elas_trig -displacement_petscspace_degree 2
julia --project=examples examples/dmplex/ex62.jl -sol quadratic -dim 3 -N 2
julia --project=examples examples/dmplex/ex69.jl -m 1 -n 2 -B 3 -cells 8
mpiexec -n 4 julia --project=examples examples/dmplex/ex69.jl -cells 8
```

The mesh size of `ex69.jl` is `-cells`: PETSc option names ignore case, so `-N` would also read SolKx's wavenumber `-n`.
The Stokes examples default to GMRES with a full Schur-complement fieldsplit and LU on both blocks; any `-ksp_type` or `-pc_type` on the command line replaces it.
`ex62.jl` shows geometric multigrid with Galerkin coarse operators on the velocity block:

```bash
julia --project=examples examples/dmplex/ex62.jl -dm_refine_hierarchy 2 -ksp_type fgmres -pc_use_amat \
    -pc_type fieldsplit -pc_fieldsplit_type schur -pc_fieldsplit_schur_fact_type full \
    -fieldsplit_velocity_pc_type mg -fieldsplit_velocity_pc_mg_galerkin \
    -fieldsplit_pressure_ksp_rtol 1e-10 -fieldsplit_pressure_pc_type jacobi
```

With `-gpu cuda` or `-gpu hip`, `ex12.jl` and `ex17.jl` keep the Vecs, the Mat and the linear solve on the device; the assembly runs on the CPU, since the pointwise functions are Julia callbacks.

---

## Examples: Stokes Flow (ex62b.jl)

[`examples/dmplex/ex62b.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex62b.jl) solves the incompressible Stokes equations on (−1, 1)² or (−1, 1)³ with a circular or spherical inclusion that Gmsh meshes into quadrilaterals or hexahedra.
The matrix and the inclusion each have a power-law creep law with cutoffs, a density and a shear modulus; the stress is the Maxwell stress after one backward Euler step, τ = 2η_ve ε(u) + r τ_old.
The phase and τ_old are cell values of an auxiliary field.
The model (rheology, mesh, auxiliary field) is in `examples/shared/inclusion_stokes.jl`, which [`ex62b_sinking.jl`](https://github.com/JuliaParallel/PETSc.jl/blob/main/examples/dmplex/ex62b_sinking.jl) shares: there a dense inclusion sinks under gravity, with no slip on the walls, and the mesh moves with the flow.
The discretization is Q2 velocity with discontinuous P1 pressure.
The header of the file lists the equations, the options and the oracles.

Each run checks itself:

| `-sol` | Problem | Oracle |
|--------|---------|--------|
| `trig` (default) | manufactured solution of ex62, uniform viscosity | L² orders 3 (velocity) and 2 (pressure) on the Gmsh mesh refined once and twice |
| `bg` | pure shear on the walls, uniform material | τ_II = 2η ε_II (1 − r^k) in every cell after k steps, for any `n` and `G` |

```bash
julia --project=examples examples/dmplex/ex62b.jl -refine 2
julia --project=examples examples/dmplex/ex62b.jl -sol bg -n_bg 3 -G_bg 1 -dt 0.1 -nsteps 10
mpiexec -n 4 julia --project=examples examples/dmplex/ex62b.jl -dim 3 -mesh_h 0.5 -sol bg
julia --project=examples examples/dmplex/ex62b_sinking.jl -dt 0.01 -nsteps 20 -vtk_output sinking.vtu
```

In ex62b_sinking.jl, which checks that the inclusion's center moves down at every step, `-vtk_output` writes velocity, pressure and τ (a 3 × 3 tensor) at the vertices, and τ_II and the phase per cell, one `.vtu` file per step and a `.pvd` collection for ParaView.
The default solver is GMRES with a full Schur-complement fieldsplit and LU on both blocks; any `-ksp_type` or `-pc_type` on the command line replaces it.
For larger problems, algebraic multigrid on the velocity block:

```bash
-pc_use_amat -pc_type fieldsplit -pc_fieldsplit_type schur
-pc_fieldsplit_schur_factorization_type full -pc_fieldsplit_schur_precondition a11
-fieldsplit_velocity_ksp_type cg -fieldsplit_velocity_pc_type gamg
-fieldsplit_pressure_ksp_type preonly -fieldsplit_pressure_pc_type jacobi
-ksp_type fgmres -ksp_rtol 1e-6 -snes_rtol 1e-6
```

For MPI launch commands on cluster schedulers, see [Running on HPC Systems](@ref).

---

## API Reference

```@autodocs
Modules = [PETSc]
Pages   = ["dm/plex/plex.jl", "dm/dt/ds.jl", "dm/dt/fe.jl", "dm/dt/pointwise.jl", "dm/fields.jl", "dm/label.jl", "sys/viewer.jl", "mat/nullspace.jl"]
```
