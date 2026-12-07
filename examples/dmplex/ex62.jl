# INCLUDE IN MPI TEST
#=
  ex62.jl: isoviscous Stokes flow on the unit square or cube with PetscFE
  Port of PETSc snes/tutorials/ex62.c

    −∇·(2μ ε(u)) + ∇p = f,   ∇·u = 0,   u = u_e on the boundary
  with manufactured solutions (-sol quadratic or trig):
    quadratic  u_e = (x² + y², 2x² − 2xy),  p_e = x + y − 1
               (3D: (2x² + y² + z², 2x² − 2xy, 2x² − 2xz),  p_e = x + y + z − 3/2)
    trig       u_e = (sin πx + sin πy, −π cos(πx) y),  p_e = sin 2πx + sin 2πy
               (3D: (2 sin πx + sin πy + sin πz, −π cos(πx) y, −π cos(πx) z), p_e = Σ sin 2πx_d)
  and f = −μΔu_e + ∇p_e. The pressure is fixed up to a constant: the constant
  pressure is the Jacobian's null space, and both p_e and the reported p have mean 0.
  Taylor–Hood elements, P2/P1 on triangles (2D) or Q2/Q1 on hexahedra (3D); Newton,
  with GMRES and a full Schur-complement fieldsplit (LU on both blocks, the
  pressure mass matrix scaled by 1/μ as Schur preconditioner).

  Oracle: the quadratic solution lies in the element space, so it is reproduced to
  solver tolerance. For trig, Taylor–Hood converges as O(h³) for the velocity and
  O(h²) for the pressure in L² (Brezzi and Fortin, 1991). The default run solves
  trig on N and 2N cells per side and checks both orders.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62.jl -sol quadratic -dim 3 -N 2
    mpiexec -n 4 julia --project dmplex/ex62.jl -N 8
    # Geometric multigrid (Galerkin coarse operators) on the velocity block
    julia --project dmplex/ex62.jl -dm_refine_hierarchy 2 -ksp_type fgmres -pc_use_amat \
        -pc_type fieldsplit -pc_fieldsplit_type schur -pc_fieldsplit_schur_fact_type full \
        -fieldsplit_velocity_pc_type mg -fieldsplit_velocity_pc_mg_galerkin \
        -fieldsplit_pressure_ksp_rtol 1e-10 -fieldsplit_pressure_pc_type jacobi
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# Command-line arguments when run as a script; none when included (tests, REPL)
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? collect(String, ARGS) : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx per field; for the momentum equation
# f0 = −f and f1 = 2μ ε(u) − pI, for the mass equation f0 = −∇·u. Field 0 is the
# velocity, field 1 the pressure: u[uOff[2]+1] is p. Gradients are component-major,
# u_x[c*dim + d + 1] = ∂u_c/∂x_d (0-based c, d). The constant is c = [μ].
function quadratic_u(t, x, u, ctx)
    dim = length(x)
    u[1] = (dim - 1) * x[1]^2 + sum(x[d]^2 for d in 2:dim)
    for d in 2:dim
        u[d] = 2x[1]^2 - 2x[1] * x[d]
    end
    return
end
quadratic_p(t, x, p, ctx) = (p[1] = sum(x) - length(x) / 2; nothing)

function trig_u(t, x, u, ctx)
    dim = length(x)
    u[1] = (dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)
    for d in 2:dim
        u[d] = -π * cos(π * x[1]) * x[d]
    end
    return
end
trig_p(t, x, p, ctx) = (p[1] = sum(sin(2π * xd) for xd in x); nothing)

# f0 = −f = μΔu_e − ∇p_e, with Δu_e = (4(dim − 1), 4, …, 4) and ∇p_e = 1
function f0_quadratic_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    μ = c[1]
    fill!(f0, 4μ - 1)
    f0[1] = 4μ * (dim - 1) - 1
    return
end

# f0 = −f = μΔu_e − ∇p_e
function f0_trig_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    μ = c[1]
    f0[1] = -μ * π^2 * ((dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)) - 2π * cos(2π * x[1])
    for d in 2:dim
        f0[d] = μ * π^3 * cos(π * x[1]) * x[d] - 2π * cos(2π * x[d])
    end
    return
end

# f1 = 2μ ε(u) − pI
function f1_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    μ, p = c[1], u[uOff[2]+1]
    for i in 0:dim-1, j in 0:dim-1
        f1[i*dim+j+1] = μ * (u_x[i*dim+j+1] + u_x[j*dim+i+1]) - (i == j ? p : 0)
    end
    return
end

# f0 = −∇·u
function f0_p(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = -sum(u_x[d*dim+d+1] for d in 0:dim-1)
    return
end

# ∂f1/∂∇u: μ(δ_ik δ_jl + δ_il δ_jk)
function g3_uu(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    μ = c[1]
    fill!(g3, 0)
    for i in 0:dim-1, j in 0:dim-1
        g3[((i*dim+i)*dim+j)*dim+j+1] += μ
        g3[((i*dim+j)*dim+j)*dim+i+1] += μ
    end
    return
end

# ∂f1/∂p = −I
function g2_up(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g2)
    fill!(g2, 0)
    for d in 0:dim-1
        g2[d*dim+d+1] = -1
    end
    return
end

# ∂f0_p/∂∇u = −I
function g1_pu(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g1)
    fill!(g1, 0)
    for d in 0:dim-1
        g1[d*dim+d+1] = -1
    end
    return
end

# Pressure block of the preconditioner: the mass matrix scaled by 1/μ, spectrally
# equivalent to the Schur complement
function g0_pp(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g0)
    g0[1] = 1 / c[1]
    return
end

zero_fn(t, x, u, ctx) = (fill!(u, 0); nothing)
one_fn(t, x, u, ctx) = (fill!(u, 1); nothing)

# Integrand of ∫p dx on the pressure-only subDM
function pressure_density(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    obj[1] = u[uOff[1]+1]
    return
end

const quadratic_u_ptr    = PETSc.@simple_fn(petsclib, quadratic_u)
const quadratic_p_ptr    = PETSc.@simple_fn(petsclib, quadratic_p)
const trig_u_ptr         = PETSc.@simple_fn(petsclib, trig_u)
const trig_p_ptr         = PETSc.@simple_fn(petsclib, trig_p)
const zero_fn_ptr        = PETSc.@simple_fn(petsclib, zero_fn)
const one_fn_ptr         = PETSc.@simple_fn(petsclib, one_fn)
const f0_quadratic_u_ptr = PETSc.@residual_fn(petsclib, f0_quadratic_u, dim_)
const f0_trig_u_ptr      = PETSc.@residual_fn(petsclib, f0_trig_u, dim_)
const f1_u_ptr           = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const f0_p_ptr           = PETSc.@residual_fn(petsclib, f0_p, 1)
const g3_uu_ptr          = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const g2_up_ptr          = PETSc.@jacobian_fn(petsclib, g2_up, dim_ * dim_)
const g1_pu_ptr          = PETSc.@jacobian_fn(petsclib, g1_pu, dim_ * dim_)
const g0_pp_ptr          = PETSc.@jacobian_fn(petsclib, g0_pp, 1)
const pressure_density_ptr = PETSc.@residual_fn(petsclib, pressure_density, 1)

# (momentum f0, exact velocity, exact pressure) of each solution
const SOLUTIONS = Dict(
    "quadratic" => (f0_quadratic_u_ptr, quadratic_u_ptr, quadratic_p_ptr),
    "trig"      => (f0_trig_u_ptr, trig_u_ptr, trig_p_ptr),
)

# ============================================================================
#   Discretization
# ============================================================================
# The constant pressure, as the null space PETSc attaches to each matrix it
# creates from the DM, the Jacobian and the pressure block of a fieldsplit.
# `field` is the pressure's index in `dm`: 1 on the full DM, 0 on the pressure-only
# subDM. Signature of DMSetNullSpaceConstructor.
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
function set_stokes!(dm, dim, simplex, μ, f0_u, u_e, p_e; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, simplex; degree = vel_degree, prefix = "vel_")
    fe_p = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex; degree = pres_degree, prefix = "pres_")
    PETSc.copy_quadrature!(fe_p, fe_u)
    PETSc.set_name!(fe_u, "velocity")
    PETSc.set_name!(fe_p, "pressure")
    PETSc.set_field!(dm, 0, fe_u)
    PETSc.set_field!(dm, 1, fe_p)
    PETSc.create_ds!(dm)
    foreach(PETSc.destroy!, (fe_u, fe_p))

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, [μ])
    PETSc.set_residual!(ds, 0, f0_u, f1_u_ptr)
    PETSc.set_residual!(ds, 1, f0_p_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian!(ds, 0, 1, C_NULL, C_NULL, g2_up_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 1, 0, C_NULL, g1_pu_ptr, C_NULL, C_NULL)
    PETSc.set_jacobian_preconditioner!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian_preconditioner!(ds, 1, 1, g0_pp_ptr, C_NULL, C_NULL, C_NULL)
    PETSc.set_exact_solution!(ds, 0, u_e)
    PETSc.set_exact_solution!(ds, 1, p_e)

    # The box mesh marks every boundary face with value 1 of the label "marker"
    PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "wall", PETSc.label(dm, "marker"), [1], 0, Int[], u_e)
    LibPETSc.DMSetNullSpaceConstructor(petsclib, dm, 1, pressure_nullspace_ptr)
    return dm
end

# L² error of field `field` of `u`, computed on the subDM of that field. The
# pressure is first shifted to mean 0, as p_e has: the null space leaves its
# constant undetermined. A nodal shift shifts a Lagrange function (|Ω| = 1).
function field_l2diff!(u, dm, field, exact)
    is, sub = LibPETSc.DMCreateSubDM(petsclib, dm, 1, PetscInt[field])
    usub = LibPETSc.VecGetSubVector(petsclib, u, is)
    if field == 1
        LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(sub).ptr, 0, pressure_density_ptr)
        c = LibPETSc.DMPlexComputeIntegralFEM(petsclib, sub, usub, C_NULL)
        PETSc.with_local_array!(a -> a .-= c, usub)
    end
    err = PETSc.l2diff(sub, 0.0, [exact], nothing, usub)
    LibPETSc.VecRestoreSubVector(petsclib, u, is, usub)
    foreach(PETSc.destroy!, (is, sub))
    return err
end

# ============================================================================
#   Solve
# ============================================================================
toint(n) = n isa Integer ? Int(n) : parse(Int, n)
tofloat(v) = v isa Real ? Float64(v) : parse(Float64, v)

# GMRES with a full Schur-complement fieldsplit, LU on the velocity block and on
# the 1/μ-scaled pressure mass matrix. Applied only when neither -ksp_type nor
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
)
solver_options(opts) = haskey(opts, :pc_type) || haskey(opts, :ksp_type) ? opts : merge(SCHUR_LU, opts)

"""
    solve_ex62(; dim = 2, N = 4, simplex = dim == 2, sol = "trig", μ = 1, vel_degree = 2, pres_degree = 1, opts...)

Solve with `N` cells per side; `opts` are PETSc options for the mesh and the solver.
Returns `(; L2_u, L2_p, iterations, h)`, the L² errors of velocity and pressure.
"""
function solve_ex62(; dim = 2, N = 4, simplex = toint(dim) == 2, sol = "trig", μ = 1, vel_degree = 2, pres_degree = 1, opts...)
    dim, N = toint(dim), toint(N)
    simplex = simplex isa Bool ? simplex : toint(simplex) != 0
    μ = tofloat(μ)
    dim in (2, 3) || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(SOLUTIONS, sol) || throw(ArgumentError("-sol takes quadratic or trig, got $sol"))
    0 < μ < Inf || throw(ArgumentError("-mu must be positive and finite, got $μ"))
    comm = MPI.COMM_WORLD
    opts = solver_options(NamedTuple(opts))

    f0_u, u_e, p_e = SOLUTIONS[sol]
    dm = PETSc.DMPlex(petsclib, comm, dim, simplex, fill(N, dim); opts...)
    set_stokes!(dm, dim, simplex, μ, f0_u, u_e, p_e; vel_degree = toint(vel_degree), pres_degree = toint(pres_degree))

    # The coarse levels of -dm_refine_hierarchy (geometric multigrid) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        PETSc.copy_disc!(cdm, dm)
        LibPETSc.DMSetNullSpaceConstructor(petsclib, cdm, 1, pressure_nullspace_ptr)
        cdm = PETSc.coarse_dm(cdm)
    end

    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    u = PETSc.global_vec(dm)
    PETSc.solve!(u, snes)
    iterations = PETSc.iteration_number(snes)
    L2_u = field_l2diff!(u, dm, 0, u_e)
    L2_p = field_l2diff!(u, dm, 1, p_e)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2_u, L2_p, iterations, h = 1 / N)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    dim = toint(get(db, :dim, 2))
    params = (;
        dim,
        N           = toint(get(db, :N, 4)),
        simplex     = get(db, :simplex, dim == 2),
        sol         = get(db, :sol, "trig"),
        μ           = get(db, :mu, 1.0),
        vel_degree  = get(db, :vel_petscspace_degree, 2),
        pres_degree = get(db, :pres_petscspace_degree, 1),
    )
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    coarse = solve_ex62(; params..., opts...)
    rank0 && @printf("N = %3d: %d Newton iterations, L2 error u %.3e, p %.3e\n", params.N, coarse.iterations, coarse.L2_u, coarse.L2_p)
    if params.sol == "quadratic"
        max(coarse.L2_u, coarse.L2_p) < 1e-8 || error("ex62: Taylor-Hood must reproduce the quadratic solution, L2 errors $(coarse.L2_u), $(coarse.L2_p)")
    else
        fine = solve_ex62(; params..., opts..., N = 2params.N)
        order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
        rank0 && @printf("N = %3d: %d Newton iterations, L2 error u %.3e, p %.3e\n", 2params.N, fine.iterations, fine.L2_u, fine.L2_p)
        rank0 && @printf("observed order u %.2f (expected 3), p %.2f (expected 2)\n", order_u, order_p)
        2.7 < order_u < 3.4 || error("ex62: velocity L2 error converges with order $order_u, expected 3")
        1.7 < order_p < 2.5 || error("ex62: pressure L2 error converges with order $order_p, expected 2")
    end
    PETSc.finalize(petsclib)
end
