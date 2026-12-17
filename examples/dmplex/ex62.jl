# INCLUDE IN MPI TEST
#=
  ex62.jl: isoviscous Stokes flow on the unit square or cube with PetscFE.
  Port of PETSc snes/tutorials/ex62.c.

    −∇·(2μ ε(u)) + ∇p = f,   ∇·u = 0,   u = u_e on the boundary

  f = −μΔu_e + ∇p_e for one of two manufactured solutions (-sol):
    quadratic  u_e = (x² + y², 2x² − 2xy),  p_e = x + y − 1
               (3D: (2x² + y² + z², 2x² − 2xy, 2x² − 2xz),  p_e = x + y + z − 3/2)
    trig       u_e = (sin πx + sin πy, −π cos(πx) y),  p_e = sin 2πx + sin 2πy
               (3D: (2 sin πx + sin πy + sin πz, −π cos(πx) y, −π cos(πx) z), p_e = Σ sin 2πx_d)
  The constant pressure is the Jacobian's null space; p_e and the computed p are
  compared with zero mean.

  Taylor–Hood elements, P2/P1 on triangles (2D) or Q2/Q1 on hexahedra (3D).
  Newton, then GMRES with a full Schur fieldsplit: LU on both blocks, and the
  pressure mass matrix scaled by 1/μ for the Schur complement.

  The quadratic solution is in the element space and must come out exact. For
  trig the L² errors must fall as h³ (velocity) and h² (pressure) from N to 2N
  cells (Brezzi and Fortin, 1991).

  Usage (from the examples/ directory):
    julia --project dmplex/ex62.jl -sol quadratic -dim 3 -N 2
    mpiexec -n 4 julia --project dmplex/ex62.jl -N 8

  Geometric multigrid with Galerkin coarse operators on the velocity block:

    julia --project dmplex/ex62.jl -dm_refine_hierarchy 2 -ksp_type fgmres -pc_use_amat \
        -pc_type fieldsplit -pc_fieldsplit_type schur -pc_fieldsplit_schur_fact_type full \
        -fieldsplit_velocity_pc_type mg -fieldsplit_velocity_pc_mg_galerkin \
        -fieldsplit_pressure_ksp_rtol 1e-10 -fieldsplit_pressure_pc_type jacobi
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

include(joinpath(@__DIR__, "..", "shared", "stokes_fe.jl"))

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx per field. The momentum equation has
# f0 = −f and f1 = 2μ ε(u) − pI, with μ = c[1]; the mass equation is in stokes_fe.jl.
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
    u₁ = (dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)
    f0[1] = -μ * π^2 * u₁ - 2π * cos(2π * x[1])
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

# Weight 1/μ of the pressure mass matrix in the preconditioner
function g0_pp(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g0)
    g0[1] = 1 / c[1]
    return
end

const quadratic_u_ptr    = PETSc.@simple_fn(petsclib, quadratic_u)
const quadratic_p_ptr    = PETSc.@simple_fn(petsclib, quadratic_p)
const trig_u_ptr         = PETSc.@simple_fn(petsclib, trig_u)
const trig_p_ptr         = PETSc.@simple_fn(petsclib, trig_p)
const f0_quadratic_u_ptr = PETSc.@residual_fn(petsclib, f0_quadratic_u, dim_)
const f0_trig_u_ptr      = PETSc.@residual_fn(petsclib, f0_trig_u, dim_)
const f1_u_ptr           = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const g3_uu_ptr          = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const g0_pp_ptr          = PETSc.@jacobian_fn(petsclib, g0_pp, 1)

# (momentum f0, exact velocity, exact pressure) of each solution
const SOLUTIONS = Dict(
    "quadratic" => (f0_quadratic_u_ptr, quadratic_u_ptr, quadratic_p_ptr),
    "trig"      => (f0_trig_u_ptr, trig_u_ptr, trig_p_ptr),
)

# ============================================================================
#   Discretization
# ============================================================================
# Velocity and pressure fields, residuals, Jacobians and the Dirichlet condition on `dm`
function set_stokes!(dm, dim, simplex, μ, f0_u, u_e, p_e; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, simplex;
                                   degree = vel_degree, prefix = "vel_")
    fe_p = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex;
                                   degree = pres_degree, prefix = "pres_")
    set_stokes_fields!(dm, fe_u, fe_p)
    foreach(PETSc.destroy!, (fe_u, fe_p))

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, [μ])
    set_stokes_ds!(ds, f0_u, f1_u_ptr, g3_uu_ptr, g0_pp_ptr)
    PETSc.set_exact_solution!(ds, 0, u_e)
    PETSc.set_exact_solution!(ds, 1, p_e)

    # The box mesh marks every boundary face with value 1 of the label "marker"
    marker = PETSc.label(dm, "marker")
    PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "wall", marker, [1], 0, Int[], u_e)
    PETSc.set_constant_nullspace!(dm, 1)
    return dm
end

# ============================================================================
#   Solve
# ============================================================================
# L² errors of velocity and pressure with N cells per side
function solve_ex62(; dim         = get(db, :dim, 2),
                      N           = get(db, :N, 4),
                      simplex     = get(db, :simplex, dim == 2),
                      sol         = get(db, :sol, "trig"),
                      μ           = get(db, :mu, 1.0),
                      vel_degree  = get(db, :vel_petscspace_degree, 2),
                      pres_degree = get(db, :pres_petscspace_degree, 1),
                      opts...)
    dim in (2, 3)          || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(SOLUTIONS, sol) || throw(ArgumentError("-sol takes quadratic or trig, got $sol"))
    0 < μ < Inf            || throw(ArgumentError("-mu must be positive and finite, got $μ"))
    comm = MPI.COMM_WORLD

    f0_u, u_e, p_e = SOLUTIONS[sol]
    dm = PETSc.DMPlex(petsclib, comm, dim, simplex, fill(N, dim); opts...)
    set_stokes!(dm, dim, simplex, μ, f0_u, u_e, p_e; vel_degree, pres_degree)

    # The coarse levels of -dm_refine_hierarchy (geometric multigrid) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        PETSc.copy_disc!(cdm, dm)
        PETSc.set_constant_nullspace!(cdm, 1)
        cdm = PETSc.coarse_dm(cdm)
    end

    snes = PETSc.SNES(petsclib, comm; solver_options(opts)...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    u = PETSc.global_vec(dm)

    PETSc.solve!(u, snes)
    niter = PETSc.iteration_number(snes)
    L2_u  = field_l2diff!(u, dm, 0, u_e)
    L2_p  = field_l2diff!(u, dm, 1, p_e)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2_u, L2_p, niter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = get(db, :N, 4)
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    report(N, r) = @printf("N = %3d: %d Newton iterations, L2 error u %.3e, p %.3e\n",
                           N, r.niter, r.L2_u, r.L2_p)

    coarse = solve_ex62()
    rank0 && report(N, coarse)

    if get(db, :sol, "trig") == "quadratic"
        max(coarse.L2_u, coarse.L2_p) < 1e-8 ||
            error("Taylor-Hood must reproduce the quadratic solution, " *
                  "L2 errors $(coarse.L2_u), $(coarse.L2_p)")
    else
        fine = solve_ex62(; N = 2N)
        rank0 && report(2N, fine)
        order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
        rank0 && @printf("observed order u %.2f (expected 3), p %.2f (expected 2)\n",
                         order_u, order_p)
        2.7 < order_u < 3.4 || error("velocity L2 error converges with order $order_u, expected 3")
        1.7 < order_p < 2.5 || error("pressure L2 error converges with order $order_p, expected 2")
    end

    PETSc.finalize(petsclib)
end
