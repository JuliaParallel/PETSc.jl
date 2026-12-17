# INCLUDE IN MPI TEST
#=
  ex69.jl: the SolKx variable-viscosity Stokes benchmark on the unit square with
  PetscFE. Port of PETSc snes/tutorials/ex69.c.

    −∇·(2η ε(u)) + ∇p = f,   ∇·u = 0,   η = exp(2Bx),   f = (0, −ρ)

  with ρ = −sin(mπy) cos(nπx) and free slip on every wall (zero normal velocity
  and shear traction). The pressure is defined up to a constant. The exact
  solution (Zhong, 1996) is in ../shared/ex69_exact.jl. ex69.c's forcing is
  −sin(nπy) cos(mπx), which only matches SolKx for m = n; here m is the
  wavenumber in y, as in SolKx.

  Q2/Q1 Taylor–Hood on quadrilaterals by default. Newton, then GMRES with a full
  Schur fieldsplit: LU on the velocity block, and the pressure mass matrix
  scaled by 1/η for the Schur complement.

  With velocity degree k and pressure degree k − 1 the L² errors must fall as
  h^(k+1) and h^k from N to 2N cells per side (N is -cells, default 4), the
  rates ex69.c's q2q1_conv and q1p0_conv tests list.

  Usage (from the examples/ directory):
    julia --project dmplex/ex69.jl -m 1 -n 2 -B 3 -cells 8
    julia --project dmplex/ex69.jl -vel_petscspace_degree 1 -pres_petscspace_degree 0
    mpiexec -n 4 julia --project dmplex/ex69.jl -cells 8
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

include(joinpath(@__DIR__, "..", "shared", "ex69_exact.jl"))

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
# Momentum: f0 = −f and f1 = 2η ε(u) − pI. The constants are c = [m, n, B].
η(x, B) = exp(2B * x[1])

# f0 = −f = (0, ρ)
function f0_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    m, n = c[1], c[2]
    f0[1] = 0
    f0[2] = -sin(m * π * x[2]) * cos(n * π * x[1])
    return
end

# f1 = 2η ε(u) − pI
function f1_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    ηx, p = η(x, c[3]), u[uOff[2]+1]
    for i in 0:dim-1, j in 0:dim-1
        f1[i*dim+j+1] = ηx * (u_x[i*dim+j+1] + u_x[j*dim+i+1]) - (i == j ? p : 0)
    end
    return
end

# ∂f1/∂∇u: η(δ_ik δ_jl + δ_il δ_jk)
function g3_uu(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    ηx = η(x, c[3])
    fill!(g3, 0)
    for i in 0:dim-1, j in 0:dim-1
        g3[((i*dim+i)*dim+j)*dim+j+1] += ηx
        g3[((i*dim+j)*dim+j)*dim+i+1] += ηx
    end
    return
end

# Weight 1/η of the pressure mass matrix in the preconditioner
function g0_pp(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g0)
    g0[1] = 1 / η(x, c[3])
    return
end

# (m, n, B) of the current solve, for the exact solution: unlike the residual
# and Jacobian, PETSc's point functions get no constants
const SOLKX = Ref((m = 1.0, n = 1, B = 1.0))

function exact_u(t, x, u, ctx)
    vx, vy, _ = SolKxSolution(x, SOLKX[]...)
    u[1], u[2] = vx, vy
    return
end
function exact_p(t, x, p, ctx)
    _, _, p[1] = SolKxSolution(x, SOLKX[]...)
    return
end

# Integrand of ∫(p − p_e) dx on the pressure-only subDM, the pressure offset of field_l2diff!
function pressure_offset(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    _, _, p_e = SolKxSolution(x, SOLKX[]...)
    obj[1] = u[uOff[1]+1] - p_e
    return
end

const exact_u_ptr         = PETSc.@simple_fn(petsclib, exact_u)
const exact_p_ptr         = PETSc.@simple_fn(petsclib, exact_p)
const f0_u_ptr            = PETSc.@residual_fn(petsclib, f0_u, dim_)
const f1_u_ptr            = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const g3_uu_ptr           = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const g0_pp_ptr           = PETSc.@jacobian_fn(petsclib, g0_pp, 1)
const pressure_offset_ptr = PETSc.@residual_fn(petsclib, pressure_offset, 1)

# ============================================================================
#   Discretization
# ============================================================================
# With -dm_plex_separate_marker the box mesh marks its walls 1 to 4 (bottom,
# right, top, left) in the label "marker", one value per point. A corner node
# belongs to two walls, so each wall gets its own label.
const WALLS = ("markerBottom", "markerRight", "markerTop", "markerLeft")
function create_split_boundary_labels!(dm)
    for (id, name) in enumerate(WALLS)
        LibPETSc.DMCreateLabel(petsclib, dm, name)
        is = LibPETSc.DMGetStratumIS(petsclib, dm, "marker", PetscInt(id))
        is.ptr == C_NULL && continue
        LibPETSc.DMLabelInsertIS(petsclib, PETSc.label(dm, name), is, PetscInt(1))
        LibPETSc.ISDestroy(petsclib, is)
    end
    return dm
end

# Velocity and pressure fields, residuals, Jacobians and free slip on `dm`
function set_stokes!(dm, simplex, m, n, B; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, 2, 2, simplex;
                                   degree = vel_degree, prefix = "vel_")
    fe_p = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, 2, 1, simplex;
                                   degree = pres_degree, prefix = "pres_")
    set_stokes_fields!(dm, fe_u, fe_p)
    foreach(PETSc.destroy!, (fe_u, fe_p))

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, [m, n, B])
    set_stokes_ds!(ds, f0_u_ptr, f1_u_ptr, g3_uu_ptr, g0_pp_ptr)
    PETSc.set_exact_solution!(ds, 0, exact_u_ptr)
    PETSc.set_exact_solution!(ds, 1, exact_p_ptr)

    # Free slip: the normal velocity component (0-based) is set to the exact one,
    # which is zero on the walls; the shear traction is the natural condition
    for (wall, component) in zip(WALLS, (1, 0, 1, 0))
        PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, wall, PETSc.label(dm, wall), [1], 0,
                            [component], exact_u_ptr)
    end
    PETSc.set_constant_nullspace!(dm, 1)
    return dm
end

# ============================================================================
#   Solve
# ============================================================================
# L² errors of velocity and pressure with N cells per side
function solve_ex69(; N           = get(db, :cells, 4),
                      simplex     = get(db, :simplex, false),
                      m           = get(db, :m, 1.0),
                      n           = get(db, :n, 1),
                      B           = get(db, :B, 1.0),
                      vel_degree  = get(db, :vel_petscspace_degree, 2),
                      pres_degree = get(db, :pres_petscspace_degree, 1),
                      opts...)
    0 < N  || throw(ArgumentError("-cells must be positive, got $N"))
    B != 0 || throw(ArgumentError("-B must be nonzero: the SolKx solution is singular at B = 0"))

    SOLKX[] = (; m, n, B)
    comm    = MPI.COMM_WORLD

    dm = PETSc.DMPlex(petsclib, comm; dm_plex_dim = 2, dm_plex_simplex = Int(simplex),
                      dm_plex_box_faces = "$N,$N", dm_plex_separate_marker = true, opts...)
    create_split_boundary_labels!(dm)
    set_stokes!(dm, simplex, m, n, B; vel_degree, pres_degree)

    # The coarse levels of -dm_refine_hierarchy (geometric multigrid) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        create_split_boundary_labels!(cdm)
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
    L2_u  = field_l2diff!(u, dm, 0, exact_u_ptr)
    L2_p  = field_l2diff!(u, dm, 1, exact_p_ptr; offset = pressure_offset_ptr)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2_u, L2_p, niter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N          = get(db, :cells, 4)
    expected_u = get(db, :vel_petscspace_degree, 2) + 1
    expected_p = get(db, :pres_petscspace_degree, 1) + 1
    rank0      = MPI.Comm_rank(MPI.COMM_WORLD) == 0

    coarse, fine     = solve_ex69(), solve_ex69(; N = 2N)
    order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)

    if rank0
        for (k, r) in ((N, coarse), (2N, fine))
            @printf("N = %3d: %d Newton iterations, L2 error u %.3e, p %.3e\n",
                    k, r.niter, r.L2_u, r.L2_p)
        end
        @printf("observed order u %.2f (expected %d), p %.2f (expected %d)\n",
                order_u, expected_u, order_p, expected_p)
    end

    order_u > expected_u - 0.3 ||
        error("velocity L2 error converges with order $order_u, expected $expected_u")
    order_p > expected_p - 0.3 ||
        error("pressure L2 error converges with order $order_p, expected $expected_p")

    PETSc.finalize(petsclib)
end
