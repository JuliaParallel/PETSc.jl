# INCLUDE IN MPI TEST
#=
  ex62b.jl: Stokes flow past an inclusion, with power-law and Maxwell rheology,
  on a Gmsh mesh with PetscFE

    −∇·(τ − pI) = f,   ∇·u = 0   on Ω = (−1, 1)^dim
  with a circular (3D: spherical) inclusion of radius R at the origin; Gmsh
  meshes the inclusion edge. The matrix (phase 1) and the inclusion (phase 2)
  each have a creep law, a density and a shear modulus:
    η    = 1/(1/η_pl + 1/η_max) + η_min,   η_pl = η₀ (ε_II/ε₀)^(1/n − 1)
    τ    = 2η_ve ε(u) + r τ_old,   η_ve = η/(1 + De),   r = De/(1 + De),   De = η/(GΔt)
  with ε_II = √(½ ε:ε). τ is the Maxwell stress after one backward Euler step
  from τ_old; G = Inf gives a viscous fluid. τ_old and the phase are cell values
  (DG0) of an auxiliary field. -sol selects the problem:
    trig   f = −μΔu_e + ∇p_e with ex62's trig solution, u = u_e on the walls;
           needs a uniform linear viscous fluid of viscosity μ
    bg     f = 0, u = (ε̇_xx x, ε̇_yy y[, ε̇_zz z]) on the walls (pure shear)
    grav   f = −ρ g ŷ (−ẑ in 3D), no slip; the mesh moves with the flow
           (x ← x + Δt u at the vertices) and carries phase and τ_old along
  The pressure is fixed up to a constant, the Jacobian's null space.

  Discretization: Q2 velocity and discontinuous P1 pressure on the quadrilaterals
  (3D: hexahedra) Gmsh gets by splitting each triangle (tetrahedron). P1 is built
  on the reference cell, so on non-parallelogram cells the pressure and the
  velocity gradient lose an order (Arnold, Boffi and Falk, 2002,
  doi:10.1090/S0025-5718-02-01439-4); uniform -dm_refine makes the cells
  parallelograms in the limit and restores the order. Newton, with the Jacobian of
  τ(∇u) by ForwardDiff; GMRES with a full Schur-complement fieldsplit, LU on both
  blocks (MUMPS on the 3D velocity block), the pressure mass matrix scaled by
  1/η_ve as Schur preconditioner.

  Oracles:
    trig  Q2/P1disc converges as O(h³) in L² for the velocity and O(h²) for the
          pressure (Brezzi and Fortin, 1991). The script solves on the Gmsh
          mesh refined -dm_refine and -dm_refine + 1 times and checks both orders.
    bg    in a uniform material the flow is the boundary flow everywhere, and
          after k steps τ_II = 2η ε_II (1 − r^k) in every cell, for any n and G.
          The script checks that to 1e-8.
    grav  none: the script prints the flow and the stress.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62b.jl -dm_refine 2
    julia --project dmplex/ex62b.jl -sol bg -n_bg 3 -G_bg 1 -dt 0.1 -nsteps 10
    julia --project dmplex/ex62b.jl -sol grav -rho_inclusion 2 -mu_inclusion 100 \
        -G_bg 10 -dt 0.01 -nsteps 20 -vtk_output sinking.vtu
    mpiexec -n 4 julia --project dmplex/ex62b.jl -dim 3 -mesh_h 0.5 -sol bg
  Material options: -mu, -eps0_bg, -n_bg, -eta_min_bg, -eta_max_bg, -rho_bg, -G_bg
  for the matrix, the same with _inclusion (-mu_inclusion) for the inclusion,
  which takes the matrix value when left out.
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc
import ForwardDiff
import Gmsh: gmsh

include("vtk_tensor.jl")

# Command-line arguments when run as a script; none when included (tests, REPL)
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? collect(String, ARGS) : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx per field; for the momentum equation
# f0 = −f and f1 = τ − pI, for the mass equation f0 = −∇·u. Gradients are
# component-major, u_x[c*dim + d + 1] = ∂u_c/∂x_d (0-based c, d). The auxiliary
# field a holds the phase, then τ_old (dim² components). The constants are
# η₀, ε₀, n, η_min, η_max, ρ, G of the matrix, the same of the inclusion, g, Δt.
const LAW = (:η₀, :ε₀, :n, :η_min, :η_max, :ρ, :G)
material(c, phase, k) = c[length(LAW)*(phase-1)+k]
gravity(c) = c[2length(LAW)+1]
timestep(c) = c[2length(LAW)+2]

phase_of(a, aOff) = round(Int, real(a[aOff[1]+1]))
old_stress(a, aOff, dim) = [real(a[aOff[2]+k]) for k in 1:dim*dim]
# ε = ½(∇u + ∇uᵀ)
strain_rate(u_x, dim) = [(u_x[i*dim+j+1] + u_x[j*dim+i+1]) / 2 for i in 0:dim-1 for j in 0:dim-1]

# η_ve and r of one backward Euler step of the Maxwell model, with the creep law at ε_II
function maxwell_factors(ε, c, phase)
    η₀, ε₀, n, η_min, η_max, _, G = ntuple(k -> material(c, phase, k), length(LAW))
    # ε_II = √(½ ε:ε), regularized so that ∂η/∂ε stays finite at ε = 0
    εII = sqrt(sum(abs2, ε) / 2 + (1e-30 * ε₀)^2)
    η = 1 / (1 / (η₀ * (εII / ε₀)^(1 / n - 1)) + 1 / η_max) + η_min
    De = η / (G * timestep(c))
    return η / (1 + De), De / (1 + De)
end

# τ = 2η_ve ε + r τ_old
function deviatoric_stress(ε, τ_old, c, phase)
    η_ve, r = maxwell_factors(ε, c, phase)
    return 2η_ve .* ε .+ r .* τ_old
end

# Exact trig solution of ex62, which has mean pressure 0 on Ω
function trig_u(t, x, u, ctx)
    dim = length(x)
    u[1] = (dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)
    for d in 2:dim
        u[d] = -π * cos(π * x[1]) * x[d]
    end
    return
end
trig_p(t, x, p, ctx) = (p[1] = sum(sin(2π * xd) for xd in x); nothing)

# Boundary flow of -sol bg: u_d = ε̇_d x_d, with Σ ε̇_d = 0
const PURE_SHEAR = Ref((1.0, -1.0, 0.0))
pure_shear_u(t, x, u, ctx) = (u .= PURE_SHEAR[][1:length(u)] .* x; nothing)

# f0 = −f = μΔu_e − ∇p_e
function f0_trig_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    μ = material(c, 1, 1)
    f0[1] = -μ * π^2 * ((dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)) - 2π * cos(2π * x[1])
    for d in 2:dim
        f0[d] = μ * π^3 * cos(π * x[1]) * x[d] - 2π * cos(2π * x[d])
    end
    return
end

f0_zero_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0) = (fill!(f0, 0); nothing)

# f0 = −f = ρg ŷ (3D: ẑ)
function f0_gravity_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    fill!(f0, 0)
    f0[dim] = material(c, phase_of(a, aOff), 6) * gravity(c)
    return
end

# f1 = τ − pI
function f1_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    τ = deviatoric_stress(strain_rate(u_x, dim), old_stress(a, aOff, dim), c, phase_of(a, aOff))
    p = u[uOff[2]+1]
    for i in 0:dim-1, j in 0:dim-1
        f1[i*dim+j+1] = τ[i*dim+j+1] - (i == j ? p : 0)
    end
    return
end

# f0 = −∇·u
function f0_p(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = -sum(u_x[d*dim+d+1] for d in 0:dim-1)
    return
end

# ∂f1_ij/∂(∂u_k/∂x_l) = ∂τ_ij/∂(∂u_k/∂x_l), ε(u) and the creep law differentiated together
function g3_uu(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    τ_old, phase = old_stress(a, aOff, dim), phase_of(a, aOff)
    J = ForwardDiff.jacobian(g -> deviatoric_stress(strain_rate(g, dim), τ_old, c, phase), [u_x[k] for k in 1:dim*dim])
    for i in 0:dim-1, j in 0:dim-1, k in 0:dim-1, l in 0:dim-1
        g3[((i*dim+k)*dim+j)*dim+l+1] = J[i*dim+j+1, k*dim+l+1]
    end
    return
end

# ∂f1/∂p = −I and ∂f0_p/∂∇u = −I
function minus_identity(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g)
    fill!(g, 0)
    for d in 0:dim-1
        g[d*dim+d+1] = -1
    end
    return
end

# Pressure block of the preconditioner: the mass matrix scaled by 1/η_ve
function g0_pp(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g0)
    g0[1] = 1 / maxwell_factors(strain_rate(u_x, dim), c, phase_of(a, aOff))[1]
    return
end

# The next auxiliary field: the phase, and τ = 2η_ve ε(u) + r τ_old of the step just solved
keep_phase(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out) = (out[1] = a[aOff[1]+1]; nothing)
function next_stress(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, τ)
    τ .= deviatoric_stress(strain_rate(u_x, dim), old_stress(a, aOff, dim), c, phase_of(a, aOff))
    return
end

# Output fields: velocity, pressure, τ as a 3 × 3 tensor (zero padded in 2D), τ_II
out_pressure(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, p) = (p[1] = u[uOff[2]+1]; nothing)
function out_stress(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out)
    τ = old_stress(a, aOff, dim)
    fill!(out, 0)
    for i in 0:dim-1, j in 0:dim-1
        out[3i+j+1] = τ[i*dim+j+1]
    end
    return
end
out_τII(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out) = (out[1] = sqrt(sum(abs2, old_stress(a, aOff, dim)) / 2); nothing)

copy_velocity(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, v) = (v .= u[1:dim]; nothing)
zero_fn(t, x, u, ctx) = (fill!(u, 0); nothing)
one_fn(t, x, u, ctx) = (fill!(u, 1); nothing)

# Integrand of ∫p dx on the pressure-only subDM
function pressure_density(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    obj[1] = u[uOff[1]+1]
    return
end

const trig_u_ptr           = PETSc.@simple_fn(petsclib, trig_u)
const trig_p_ptr           = PETSc.@simple_fn(petsclib, trig_p)
const pure_shear_u_ptr     = PETSc.@simple_fn(petsclib, pure_shear_u)
const zero_fn_ptr          = PETSc.@simple_fn(petsclib, zero_fn)
const one_fn_ptr           = PETSc.@simple_fn(petsclib, one_fn)
const f0_trig_u_ptr        = PETSc.@residual_fn(petsclib, f0_trig_u, dim_)
const f0_zero_u_ptr        = PETSc.@residual_fn(petsclib, f0_zero_u, dim_)
const f0_gravity_u_ptr     = PETSc.@residual_fn(petsclib, f0_gravity_u, dim_)
const f1_u_ptr             = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const f0_p_ptr             = PETSc.@residual_fn(petsclib, f0_p, 1)
const g3_uu_ptr            = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const minus_identity_ptr   = PETSc.@jacobian_fn(petsclib, minus_identity, dim_ * dim_)
const g0_pp_ptr            = PETSc.@jacobian_fn(petsclib, g0_pp, 1)
const keep_phase_ptr       = PETSc.@residual_fn(petsclib, keep_phase, 1)
const next_stress_ptr      = PETSc.@residual_fn(petsclib, next_stress, dim_ * dim_)
const out_pressure_ptr     = PETSc.@residual_fn(petsclib, out_pressure, 1)
const out_stress_ptr       = PETSc.@residual_fn(petsclib, out_stress, 9)
const out_τII_ptr          = PETSc.@residual_fn(petsclib, out_τII, 1)
const copy_velocity_ptr    = PETSc.@residual_fn(petsclib, copy_velocity, dim_)
const pressure_density_ptr = PETSc.@residual_fn(petsclib, pressure_density, 1)

# (momentum f0, boundary velocity, exact pressure or nothing) of each problem
const PROBLEMS = Dict(
    "trig" => (f0_trig_u_ptr, trig_u_ptr, trig_p_ptr),
    "bg"   => (f0_zero_u_ptr, pure_shear_u_ptr, nothing),
    "grav" => (f0_gravity_u_ptr, zero_fn_ptr, nothing),
)

# ============================================================================
#   Mesh
# ============================================================================
# Ω = (−1, 1)^dim with a disk (ball) of radius R at the origin, written by Gmsh
# to `file`. Physical groups: cells 1 matrix, 2 inclusion; faces 3 outer walls.
# PETSc reads them as the labels "Cell Sets" and "Face Sets". `h` is the element
# size, `h_inclusion` the one on the inclusion edge, before Gmsh splits every
# triangle into 3 quadrilaterals (tetrahedron into 4 hexahedra).
function inclusion_mesh(file; dim, h, h_inclusion, R)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    box = dim == 2 ? occ.addRectangle(-1, -1, 0, 2, 2) : occ.addBox(-1, -1, -1, 2, 2, 2)
    ball = dim == 2 ? occ.addDisk(0, 0, 0, R, R) : occ.addSphere(0, 0, 0, R)
    occ.fragment([(dim, box)], [(dim, ball)])
    occ.synchronize()

    # The inclusion is the smaller of the two regions, its edge the face both share
    volumes = sort([(occ.getMass(dim, tag), tag) for (_, tag) in gmsh.model.getEntities(dim)])
    gmsh.model.addPhysicalGroup(dim, [volumes[2][2]], 1, "matrix")
    gmsh.model.addPhysicalGroup(dim, [volumes[1][2]], 2, "inclusion")
    faces = gmsh.model.getEntities(dim - 1)
    shared(tag) = length(gmsh.model.getAdjacencies(dim - 1, tag)[1]) == 2
    gmsh.model.addPhysicalGroup(dim - 1, [tag for (_, tag) in faces if !shared(tag)], 3, "walls")
    edge = [(dim - 1, tag) for (_, tag) in faces if shared(tag)]

    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), h)
    gmsh.model.mesh.setSize(gmsh.model.getBoundary(edge, false, false, true), h_inclusion)
    gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", dim == 2 ? 1 : 2)
    # New nodes on the inclusion edge stay on the straight edges: moved onto the
    # sphere, they invert hexahedra next to it
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    gmsh.model.mesh.generate(dim)
    gmsh.write(file)
    gmsh.finalize()
    return file
end

# Rank 0 writes the mesh; DMPlex reads it there and distributes it
function load_inclusion_mesh(comm; dim, h, h_inclusion, R, opts...)
    file = MPI.Comm_rank(comm) == 0 ? inclusion_mesh(tempname() * ".msh"; dim, h, h_inclusion, R) : ""
    file = MPI.bcast(file, 0, comm)
    dm = PETSc.DMPlex(petsclib, comm; dm_plex_filename = file, opts...)
    MPI.Comm_rank(comm) == 0 && rm(file)
    PETSc.issimplex(dm) && error("Gmsh wrote simplices; Q2/P1disc needs quadrilaterals or hexahedra")
    return dm
end

# ============================================================================
#   Discretization
# ============================================================================
# Discontinuous Lagrange FE: P_degree on quadrilaterals and hexahedra, not Q_degree
function discontinuous_fe(dim, ncomp, degree, prefix)
    opts = PETSc.PetscOptions(petsclib; Symbol(prefix, "petscdualspace_lagrange_continuity") => 0,
        Symbol(prefix, "petscspace_poly_tensor") => 0)
    fe = PETSc.with_options(opts) do
        PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, ncomp, false; degree, prefix)
    end
    PETSc.destroy!(opts)
    return fe
end

# A clone of `dm` with the given FEs as fields, sharing the quadrature of `fe_q`
function clone_with_fields(dm, fe_q, fes)
    new = PETSc.clone(dm)
    for (k, fe) in enumerate(fes)
        PETSc.copy_quadrature!(fe, fe_q)
        PETSc.set_field!(new, k - 1, fe)
        PETSc.destroy!(fe)
    end
    PETSc.create_ds!(new)
    return new
end

# The constant pressure, as the null space PETSc attaches to each matrix it
# creates from the DM. `field` is the pressure's index in `dm`. Signature of
# DMSetNullSpaceConstructor.
function pressure_nullspace(dmp::Ptr{Cvoid}, ::PetscInt, field::PetscInt, nsp::Ptr{LibPETSc.CMatNullSpace})::Cint
    dm = LibPETSc.PetscDM{typeof(petsclib)}(dmp)
    v = PETSc.global_vec(dm)
    funcs = fill(zero_fn_ptr, field + 1)
    funcs[field+1] = one_fn_ptr
    PETSc.project_function!(v, dm, 0.0, funcs; mode = LibPETSc.INSERT_ALL_VALUES)
    LibPETSc.VecNormalize(petsclib, v)
    sp = PETSc.mat_nullspace_create(petsclib, PETSc.comm(dm), (v,))
    PETSc.destroy!(v)
    # PETSc takes over the null space, which keeps its own reference to v
    sp.own = false
    unsafe_store!(nsp, sp.ptr)
    return 0
end
const pressure_nullspace_ptr = @cfunction(pressure_nullspace, Cint, (Ptr{Cvoid}, PetscInt, PetscInt, Ptr{LibPETSc.CMatNullSpace}))

# Velocity and pressure fields, residuals, Jacobians and the Dirichlet condition on `dm`
function set_stokes!(dm, dim, constants, f0_u, u_b; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, false; degree = vel_degree, prefix = "vel_")
    fe_p = discontinuous_fe(dim, 1, pres_degree, "pres_")
    PETSc.copy_quadrature!(fe_p, fe_u)
    PETSc.set_name!(fe_u, "velocity")
    PETSc.set_name!(fe_p, "pressure")
    PETSc.set_field!(dm, 0, fe_u)
    PETSc.set_field!(dm, 1, fe_p)
    PETSc.create_ds!(dm)

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, constants)
    PETSc.set_residual!(ds, 0, f0_u, f1_u_ptr)
    PETSc.set_residual!(ds, 1, f0_p_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian!(ds, 0, 1, C_NULL, C_NULL, minus_identity_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 1, 0, C_NULL, minus_identity_ptr, C_NULL, C_NULL)
    PETSc.set_jacobian_preconditioner!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian_preconditioner!(ds, 1, 1, g0_pp_ptr, C_NULL, C_NULL, C_NULL)

    PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "walls", PETSc.label(dm, "Face Sets"), [3], 0, Int[], u_b)
    LibPETSc.DMSetNullSpaceConstructor(petsclib, dm, 1, pressure_nullspace_ptr)
    return fe_u
end

# Phase 2 on the cells of Gmsh's group 2, phase 1 elsewhere, and τ_old = 0
function initial_aux!(aux, dm_aux)
    section = LibPETSc.DMGetLocalSection(petsclib, dm_aux)
    label = PETSc.label(dm_aux, "Cell Sets")
    first_cell, end_cell = LibPETSc.DMPlexGetHeightStratum(petsclib, dm_aux, 0)
    PETSc.with_local_array!(aux) do a
        fill!(a, 0)
        for cell in first_cell:end_cell-1
            offset = LibPETSc.PetscSectionGetFieldOffset(petsclib, section, cell, 0)
            a[offset+1] = LibPETSc.DMLabelGetValue(petsclib, label, cell) == 2 ? 2 : 1
        end
    end
    return aux
end

# L² error of field `field` of `u`, on the subDM of that field. The pressure is
# first shifted to mean 0, as p_e has; a nodal shift shifts a Lagrange function.
function field_l2diff!(u, dm, field, exact, volume)
    is, sub = LibPETSc.DMCreateSubDM(petsclib, dm, 1, PetscInt[field])
    usub = LibPETSc.VecGetSubVector(petsclib, u, is)
    if field == 1
        LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(sub).ptr, 0, pressure_density_ptr)
        mean = LibPETSc.DMPlexComputeIntegralFEM(petsclib, sub, usub, C_NULL) / volume
        PETSc.with_local_array!(a -> a .-= mean, usub)
    end
    err = PETSc.l2diff(sub, 0.0, [exact], nothing, usub)
    LibPETSc.VecRestoreSubVector(petsclib, u, is, usub)
    foreach(PETSc.destroy!, (is, sub))
    return err
end

# Smallest and largest τ_II over the cells; each cell holds [phase, τ (dim²)]
function stress_range(aux, dim, comm)
    τII = PETSc.with_local_array!(aux; write = false) do a
        [sqrt(sum(abs2, cell[2:end]) / 2) for cell in eachcol(reshape(a, 1 + dim^2, :))]
    end
    # init: a rank may own no cells
    return MPI.Allreduce(minimum(τII; init = Inf), min, comm), MPI.Allreduce(maximum(τII; init = -Inf), max, comm)
end

# x ← x + Δt u at the vertices of `dm` and of the DMs that share its mesh. The
# velocity at the vertices is its Q1 interpolant, whose local layout is the
# local coordinate layout: dim values per vertex, in point order.
function advect_mesh!(dms, dm_q1, v_q1, v_q1_local, u, Δt)
    PETSc.project_field!(v_q1, dm_q1, 0.0, u, [copy_velocity_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.global_to_local!(v_q1_local, dm_q1, v_q1)
    x = LibPETSc.DMGetCoordinatesLocal(petsclib, first(dms))
    length(x) == length(v_q1_local) || error("vertex velocity and coordinates differ in layout")
    LibPETSc.VecAXPY(petsclib, x, Δt, v_q1_local)
    foreach(dm -> LibPETSc.DMSetCoordinatesLocal(petsclib, dm, x), dms)
    return
end

# ParaView collection of the .vtu files written so far, `entries` of (t, path)
function write_pvd(file, entries)
    open(file, "w") do io
        println(io, """<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>""")
        for (t, vtu) in entries
            println(io, """    <DataSet timestep="$(round(t; sigdigits = 10))" file="$(relpath(vtu, dirname(abspath(file))))"/>""")
        end
        println(io, "  </Collection>\n</VTKFile>")
    end
end

# ============================================================================
#   Solve
# ============================================================================
toint(n) = n isa Integer ? Int(n) : parse(Int, n)
tofloat(v) = v isa Real ? Float64(v) : parse(Float64, v)

# GMRES with a full Schur-complement fieldsplit, LU on the velocity block and on
# the 1/η_ve-scaled pressure mass matrix. Applied only when neither -ksp_type nor
# -pc_type is given, so a run that picks its own solver gets exactly that.
const SCHUR_LU = (
    pc_use_amat                            = nothing,
    pc_type                                = "fieldsplit",
    pc_fieldsplit_type                     = "schur",
    pc_fieldsplit_schur_factorization_type = "full",
    pc_fieldsplit_schur_precondition       = "a11",
    fieldsplit_velocity_pc_type            = "lu",
    fieldsplit_pressure_ksp_rtol           = "1e-10",
    fieldsplit_pressure_pc_type            = "lu",
    ksp_rtol                               = "1e-10",
    snes_rtol                              = "1e-10",
)
# In 3D the velocity block goes to MUMPS, whose ordering factors a Q2 block in a
# fraction of the time of PETSc's LU; in 2D PETSc's LU is the faster
function solver_options(opts, dim)
    (haskey(opts, :pc_type) || haskey(opts, :ksp_type)) && return opts
    lu = dim == 3 ? (; fieldsplit_velocity_pc_factor_mat_solver_type = "mumps") : (;)
    return merge(SCHUR_LU, lu, opts)
end

# Option names of the material constants, in the order of LAW, with the
# default of the matrix. An inclusion constant left out takes the matrix value.
const MATERIAL_OPTIONS = (
    (:mu, :mu_inclusion, 1.0), (:eps0_bg, :eps0_inclusion, 1.0), (:n_bg, :n_inclusion, 1.0),
    (:eta_min_bg, :eta_min_inclusion, 0.0), (:eta_max_bg, :eta_max_inclusion, Inf),
    (:rho_bg, :rho_inclusion, 1.0), (:G_bg, :G_inclusion, Inf),
)

# Material constants of both phases, from the options
function material_constants(opts)
    matrix    = [tofloat(get(opts, name, default)) for (name, _, default) in MATERIAL_OPTIONS]
    inclusion = [tofloat(get(opts, name, m)) for ((_, name, _), m) in zip(MATERIAL_OPTIONS, matrix)]
    for (η₀, ε₀, n, η_min, η_max, ρ, G) in (matrix, inclusion)
        0 <  η₀    <  Inf || throw(ArgumentError("-mu must be positive and finite, got $η₀"))
        0 <  ε₀    <  Inf || throw(ArgumentError("-eps0 must be positive and finite, got $ε₀"))
        0 <  n     <  Inf || throw(ArgumentError("-n must be positive and finite, got $n"))
        0 <= η_min <  Inf || throw(ArgumentError("-eta_min must be non-negative and finite, got $η_min"))
        0 <  η_max <= Inf || throw(ArgumentError("-eta_max must be positive, got $η_max"))
        0 <= ρ     <  Inf || throw(ArgumentError("-rho must be non-negative and finite, got $ρ"))
        0 <  G     <= Inf || throw(ArgumentError("-G must be positive, got $G"))
    end
    return matrix, inclusion
end

uniform(matrix, inclusion) = matrix[1:5] == inclusion[1:5] && matrix[7] == inclusion[7]
linear_viscous(law) = law[3] == 1 && law[4] == 0 && law[5] == Inf && law[7] == Inf

"""
    solve_ex62b(; dim = 2, sol = "trig", mesh_h = 0.25, mesh_h_inclusion = mesh_h / 2, R = 0.3,
                exx_bg = 1, eyy_bg = -1, gravity = 1, dt = 1, nsteps = 1,
                vel_degree = 2, pres_degree = 1, vtk_output = nothing, opts...)

Take `nsteps` steps of `dt`; `opts` are the material options (see the header)
and PETSc options for the mesh and the solver. Returns `(; L2_u, L2_p, iterations, τII)`:
the L² errors of velocity and pressure (NaN for bg and grav), the Newton iterations
of each step, and the smallest and largest τ_II over the cells after the last step.
"""
function solve_ex62b(; dim = 2, sol = "trig", mesh_h = 0.25, mesh_h_inclusion = nothing, R = 0.3,
        exx_bg = 1, eyy_bg = -1, gravity = 1, dt = 1, nsteps = 1,
        vel_degree = 2, pres_degree = 1, vtk_output = nothing, opts...)
    dim, nsteps = toint(dim), toint(nsteps)
    h, R, g, Δt = tofloat(mesh_h), tofloat(R), tofloat(gravity), tofloat(dt)
    h_inclusion = mesh_h_inclusion === nothing ? h / 2 : tofloat(mesh_h_inclusion)
    rates = (tofloat(exx_bg), tofloat(eyy_bg), -tofloat(exx_bg) - tofloat(eyy_bg))
    matrix, inclusion = material_constants(opts)
    dim in (2, 3)          || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(PROBLEMS, sol)  || throw(ArgumentError("-sol takes trig, bg or grav, got $sol"))
    0 < R < 1              || throw(ArgumentError("-R must lie in (0, 1), got $R"))
    0 < Δt < Inf           || throw(ArgumentError("-dt must be positive and finite, got $Δt"))
    0 < nsteps             || throw(ArgumentError("-nsteps must be positive, got $nsteps"))
    dim == 3 || rates[3] == 0 || throw(ArgumentError("in 2D -eyy_bg must be -exx_bg for ∇·u = 0, got $(rates[2])"))
    sol == "trig" && !(uniform(matrix, inclusion) && linear_viscous(matrix)) &&
        throw(ArgumentError("-sol trig needs one linear viscous fluid: set only -mu"))
    PURE_SHEAR[] = rates
    comm = MPI.COMM_WORLD
    opts = solver_options(NamedTuple(opts), dim)

    # Mesh, Stokes problem, and the auxiliary field [phase, τ_old] on a clone
    dm = load_inclusion_mesh(comm; dim, h, h_inclusion, R, opts...)
    f0_u, u_b, p_e = PROBLEMS[sol]
    fe_u = set_stokes!(dm, dim, [matrix; inclusion; g; Δt], f0_u, u_b; vel_degree = toint(vel_degree), pres_degree = toint(pres_degree))
    dm_aux = clone_with_fields(dm, fe_u, (discontinuous_fe(dim, 1, 0, "phase_"), discontinuous_fe(dim, dim^2, 0, "tau_")))
    aux, aux_next = initial_aux!(PETSc.local_vec(dm_aux), dm_aux), PETSc.global_vec(dm_aux)
    foreach(d -> PETSc.set_auxiliary_vec!(d, aux), (dm, dm_aux))

    # Vertex velocity for moving the mesh, and the output fields
    dm_q1 = clone_with_fields(dm, fe_u, (PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, dim, false, 1),))
    v_q1, v_q1_local = PETSc.global_vec(dm_q1), PETSc.local_vec(dm_q1)
    fes_out = (PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, ncomp, false, 1) for ncomp in (dim, 1, 9))
    fes_out = (fes_out..., discontinuous_fe(dim, 1, 0, "tau_ii_"), discontinuous_fe(dim, 1, 0, "phase_"))
    foreach(PETSc.set_name!, fes_out, ("velocity", "pressure", "tau", "tau_II", "phase"))
    dm_out = clone_with_fields(dm, fe_u, fes_out)
    PETSc.set_auxiliary_vec!(dm_out, aux)
    PETSc.destroy!(fe_u)

    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    u = PETSc.global_vec(dm)
    iterations, pvd = Int[], Tuple{Float64,String}[]
    rank0 = MPI.Comm_rank(comm) == 0
    for step in 1:nsteps
        PETSc.solve!(u, snes)
        push!(iterations, PETSc.iteration_number(snes))

        # τ_old ← τ of this step
        PETSc.project_field!(aux_next, dm_aux, 0.0, u, [keep_phase_ptr, next_stress_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
        PETSc.global_to_local!(aux, dm_aux, aux_next)

        if vtk_output !== nothing
            file = nsteps == 1 ? string(vtk_output) : string(splitext(string(vtk_output))[1], "_", lpad(step, 4, '0'), ".vtu")
            write_output(dm_out, u, file, dim)
            rank0 && (push!(pvd, (step * Δt, abspath(file))); write_pvd(splitext(string(vtk_output))[1] * ".pvd", pvd))
        end
        sol == "grav" && advect_mesh!((dm, dm_aux, dm_q1, dm_out), dm_q1, v_q1, v_q1_local, u, Δt)
        τII = stress_range(aux, dim, comm)
        rank0 && @printf("step %d: %d Newton iterations, τ_II in [%.6g, %.6g]\n", step, iterations[end], τII...)
    end

    volume = 2.0^dim
    L2_u = p_e === nothing ? NaN : field_l2diff!(u, dm, 0, u_b, volume)
    L2_p = p_e === nothing ? NaN : field_l2diff!(u, dm, 1, p_e, volume)
    τII = stress_range(aux, dim, comm)
    foreach(PETSc.destroy!, (u, snes, aux, aux_next, v_q1, v_q1_local, dm_out, dm_q1, dm_aux, dm))
    return (; L2_u, L2_p, iterations, τII)
end

# Write velocity, pressure and τ at the vertices, τ_II and the phase per cell, to `file`
function write_output(dm_out, u, file, dim)
    out = PETSc.global_vec(dm_out)
    PETSc.set_name!(out, "")
    PETSc.project_field!(out, dm_out, 0.0, u, [copy_velocity_ptr, out_pressure_ptr, out_stress_ptr, out_τII_ptr, keep_phase_ptr];
        mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.save_vtk(out, file)
    PETSc.destroy!(out)
    MPI.Comm_rank(PETSc.comm(dm_out)) == 0 && vtk_merge_tensor(file, "tau")
    return
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    params = (;
        dim              = toint(get(db, :dim, 2)),
        sol              = get(db, :sol, "trig"),
        mesh_h           = get(db, :mesh_h, 0.25),
        mesh_h_inclusion = get(db, :mesh_h_inclusion, nothing),
        R                = get(db, :R, 0.3),
        exx_bg           = tofloat(get(db, :exx_bg, 1.0)),
        eyy_bg           = tofloat(get(db, :eyy_bg, -1.0)),
        gravity          = get(db, :gravity, 1.0),
        dt               = tofloat(get(db, :dt, 1.0)),
        nsteps           = toint(get(db, :nsteps, 1)),
        vel_degree       = get(db, :vel_degree, 2),
        pres_degree      = get(db, :pres_degree, 1),
        vtk_output       = get(db, :vtk_output, nothing),
    )
    sol = params.sol
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    if sol == "trig"
        # Without -dm_refine, the Gmsh mesh refined once and twice
        refine = toint(get(db, :dm_refine, 1))
        coarse = solve_ex62b(; opts..., params..., dm_refine = refine)
        fine = solve_ex62b(; opts..., params..., dm_refine = refine + 1)
        order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
        rank0 && @printf("L2 error u %.3e → %.3e, p %.3e → %.3e\n", coarse.L2_u, fine.L2_u, coarse.L2_p, fine.L2_p)
        rank0 && @printf("observed order u %.2f (expected 3), p %.2f (expected 2)\n", order_u, order_p)
        order_u > 2.7 || error("ex62b: velocity L2 error converges with order $order_u, expected 3")
        order_p > 1.7 || error("ex62b: pressure L2 error converges with order $order_p, expected 2")
    else
        result = solve_ex62b(; opts..., params...)
        matrix, inclusion = material_constants(opts)
        if sol == "bg" && uniform(matrix, inclusion)
            # Backward Euler Maxwell in a uniform flow: τ_II = 2η ε_II (1 − r^k), r = η/(η + GΔt)
            η₀, ε₀, n, η_min, η_max, _, G = matrix
            k, Δt, exx, eyy, dim = params.nsteps, params.dt, params.exx_bg, params.eyy_bg, params.dim
            εII = sqrt((exx^2 + eyy^2 + (dim == 3 ? (exx + eyy)^2 : 0.0)) / 2)
            η = 1 / (1 / (η₀ * (εII / ε₀)^(1 / n - 1)) + 1 / η_max) + η_min
            r = η / (η + G * Δt)
            expected = 2η * εII * (1 - r^k)
            rank0 && @printf("τ_II expected %.10g\n", expected)
            all(abs.(result.τII .- expected) .< 1e-8 * expected) ||
                error("ex62b: τ_II in $(result.τII), expected $expected in every cell")
        else
            rank0 && println("no oracle for -sol $sol with two materials")
        end
    end
    PETSc.finalize(petsclib)
end
