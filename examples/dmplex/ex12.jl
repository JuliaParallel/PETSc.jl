# INCLUDE IN MPI TEST
#=
  ex12.jl: −∇·(κ∇u) = f on the unit square or cube with PetscFE.
  Port of PETSc snes/tutorials/ex12.c, its field and nonlinear coefficients.

  The exact solution is u_e = |x|², with κ = 1 + y (-coeff field) or κ = 1 + u
  (-coeff nonlinear) and f = −∇·(κ∇u_e):
    field:      f = −(2d + 2) y − 2d
    nonlinear:  f = −(2d + 4)|x|² − 2d
  On the boundary either u = u_e (-bc dirichlet) or the flux κ∇u_e·n
  (-bc neumann, field only). With Neumann conditions u is only known up to a
  constant, which we remove before comparing.

  Lagrange elements of degree -petscspace_degree (P on triangles in 2D, Q on
  hexahedra in 3D), Newton with the assembled Jacobian. The pointwise functions
  are Julia callbacks, so assembly runs on the CPU; with -gpu only the Vecs, the
  Mat and the linear solve live on the device.

  u_e is quadratic: degree 1 must converge as h² in L² (N and 2N cells per
  side), and degree ≥ 2 must reproduce it to solver tolerance.

  Usage (from the examples/ directory):
    julia --project dmplex/ex12.jl -dim 2 -N 16 -coeff nonlinear
    julia --project dmplex/ex12.jl -bc neumann -petscspace_degree 2
    mpiexec -n 4 julia --project dmplex/ex12.jl -dim 3 -N 8 -pc_type gamg
    julia --project dmplex/ex12.jl -coeff nonlinear -dm_refine_hierarchy 2 \
        -snes_type fas -fas_levels_snes_type newtonls -fas_coarse_pc_type lu
    julia --project dmplex/ex12.jl -gpu cuda -N 64 -pc_type gamg
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

# Defines gpu, backend and gpu_options() from -gpu
include(joinpath(@__DIR__, "..", "shared", "gpu.jl"))

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v f0 + ∇v·f1 dx, so f0 = −f and f1 = κ∇u
u_exact(t, x, u, ctx) = (u[1] = sum(abs2, x); nothing)

# f0 = −f = ∇·(κ∇u_e) with κ = 1 + y
function f0_field(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = (2dim + 2) * x[2] + 2dim
    return
end

function f1_field(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    κ = 1 + x[2]
    for d in 1:dim
        f1[d] = κ * u_x[d]
    end
    return
end

# ∂f1/∂∇u = κ I
function g3_field(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    fill!(g3, 0)
    for d in 1:dim
        g3[(d-1)*dim+d] = 1 + x[2]
    end
    return
end

# Boundary term of the weak form: f0_bd = −κ∇u_e·n = −(1 + y) 2x·n
function f0_bd_field(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, n, nc, c, f0)
    f0[1] = -(1 + x[2]) * 2 * sum(x[d] * n[d] for d in 1:dim)
    return
end

# f0 = −f = ∇·((1 + u_e)∇u_e) = |∇u_e|² + (1 + u_e)Δu_e
function f0_nonlinear(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = (2dim + 4) * sum(abs2, x) + 2dim
    return
end

function f1_nonlinear(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    κ = 1 + u[uOff[1]+1]
    for d in 1:dim
        f1[d] = κ * u_x[d]
    end
    return
end

# ∂f1/∂u = ∇u (since ∂κ/∂u = 1)
function g2_nonlinear(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g2)
    for d in 1:dim
        g2[d] = u_x[d]
    end
    return
end

# ∂f1/∂∇u = κ I
function g3_nonlinear(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    fill!(g3, 0)
    for d in 1:dim
        g3[(d-1)*dim+d] = 1 + u[uOff[1]+1]
    end
    return
end

# Integrand of ∫(u − u_e) dx, the constant a pure-Neumann solution is off by
function offset_density(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    obj[1] = u[uOff[1]+1] - sum(abs2, x)
    return
end

const u_exact_ptr        = PETSc.@simple_fn(petsclib, u_exact)
const f0_field_ptr       = PETSc.@residual_fn(petsclib, f0_field, 1)
const f1_field_ptr       = PETSc.@residual_fn(petsclib, f1_field, dim_)
const g3_field_ptr       = PETSc.@jacobian_fn(petsclib, g3_field, dim_ * dim_)
const f0_bd_field_ptr    = PETSc.@bd_fn(petsclib, f0_bd_field, 1)
const f0_nonlinear_ptr   = PETSc.@residual_fn(petsclib, f0_nonlinear, 1)
const f1_nonlinear_ptr   = PETSc.@residual_fn(petsclib, f1_nonlinear, dim_)
const g2_nonlinear_ptr   = PETSc.@jacobian_fn(petsclib, g2_nonlinear, dim_)
const g3_nonlinear_ptr   = PETSc.@jacobian_fn(petsclib, g3_nonlinear, dim_ * dim_)
const offset_density_ptr = PETSc.@residual_fn(petsclib, offset_density, 1)

# ============================================================================
#   Discretization
# ============================================================================
# Residual, Jacobian and boundary condition of the chosen problem on `dm`
function set_problem!(dm, coeff, bc)
    ds = PETSc.ds(dm)
    if coeff == "field"
        PETSc.set_residual!(ds, 0, f0_field_ptr, f1_field_ptr)
        PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_field_ptr)
    else
        PETSc.set_residual!(ds, 0, f0_nonlinear_ptr, f1_nonlinear_ptr)
        PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, g2_nonlinear_ptr, g3_nonlinear_ptr)
    end
    PETSc.set_exact_solution!(ds, 0, u_exact_ptr)

    # The box mesh marks every boundary face with value 1 of the label "marker"
    marker = PETSc.label(dm, "marker")
    if bc == "dirichlet"
        PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "wall", marker, [1], 0, Int[],
                            u_exact_ptr)
    else
        PETSc.add_natural_boundary!(dm, ds, "flux", marker, 1, 0, f0_bd_field_ptr)
    end
    return dm
end

# Subtract c = ∫(u − u_e) dx (|Ω| = 1), the constant a pure-Neumann problem
# leaves free. Lagrange basis functions sum to 1, so shifting the nodal values
# shifts u by the same amount.
function remove_offset!(u, dm)
    LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(dm).ptr, 0, offset_density_ptr)
    c = only(LibPETSc.DMPlexComputeIntegralFEM(petsclib, dm, u, C_NULL))
    PETSc.with_local_array!(a -> a .-= c, u)
    return u
end

# ============================================================================
#   Solve
# ============================================================================
# L² error against u_e on a box mesh of N cells per side
function solve_ex12(; dim    = get(db, :dim, 2),
                      N      = get(db, :N, 8),
                      degree = get(db, :petscspace_degree, 1),
                      coeff  = get(db, :coeff, "field"),
                      bc     = get(db, :bc, "dirichlet"),
                      opts...)
    dim in (2, 3)                   || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    coeff in ("field", "nonlinear") || throw(ArgumentError("-coeff: field or nonlinear, got $coeff"))
    bc in ("dirichlet", "neumann")  || throw(ArgumentError("-bc: dirichlet or neumann, got $bc"))

    # With κ = 1 + u the Neumann Jacobian is singular along 1/(1 + u), not the constants
    if (coeff, bc) == ("nonlinear", "neumann")
        throw(ArgumentError("-bc neumann needs -coeff field"))
    end
    comm = MPI.COMM_WORLD

    # Triangles in 2D; hexahedra in 3D, as PETSc_jll has no tetrahedral mesher
    simplex = dim == 2
    dm      = PETSc.DMPlex(petsclib, comm, dim, simplex, fill(N, dim); opts..., gpu_options()...)
    fe      = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex; degree)
    PETSc.set_name!(fe, "u")
    PETSc.set_field!(dm, 0, fe)
    PETSc.create_ds!(dm)
    set_problem!(dm, coeff, bc)
    PETSc.destroy!(fe)

    # The coarse levels of -dm_refine_hierarchy (multigrid, FAS) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        PETSc.copy_disc!(cdm, dm)
        cdm = PETSc.coarse_dm(cdm)
    end

    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    u = PETSc.global_vec(dm)

    # The Jacobian exists only after setup; it holds its own reference to the null space
    if bc == "neumann"
        nullspace = PETSc.mat_nullspace_create(petsclib, comm; has_const = true)
        PETSc.setup!(snes)
        PETSc.set_jacobian_nullspace!(snes, nullspace)
        PETSc.destroy!(nullspace)
    end

    # Zero initial guess; the assembly inserts the Dirichlet values
    PETSc.solve!(u, snes)
    niter = PETSc.iteration_number(snes)

    bc == "neumann" && remove_offset!(u, dm)
    L2 = PETSc.l2diff(dm, 0.0, [u_exact_ptr], nothing, u)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2, niter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N, degree = get(db, :N, 8), get(db, :petscspace_degree, 1)
    coarse, fine = solve_ex12(), solve_ex12(; N = 2N)
    order = log2(coarse.L2 / fine.L2)

    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        @printf("N = %3d: L2 error %.3e, %d Newton iterations\n", N, coarse.L2, coarse.niter)
        @printf("N = %3d: L2 error %.3e, %d Newton iterations\n", 2N, fine.L2, fine.niter)
        degree == 1 && @printf("observed order %.2f, expected 2\n", order)
    end

    if degree == 1
        1.8 < order < 2.3 || error("L2 error converges with order $order, expected 2")
    else
        fine.L2 < 1e-8 || error("degree $degree must reproduce u = |x|², L2 error $(fine.L2)")
    end

    PETSc.finalize(petsclib)
end
