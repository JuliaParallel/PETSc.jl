# INCLUDE IN MPI TEST
#=
  ex69.jl: variable-viscosity Stokes flow on the unit square with PetscFE
  Port of PETSc snes/tutorials/ex69.c, the SolKx benchmark

    −∇·(2η ε(u)) + ∇p = f,   ∇·u = 0,   η = exp(2Bx),   f = (0, −ρ)
  with density ρ = −sin(mπy) cos(nπx) and free slip on every wall: the normal
  velocity is zero and the shear traction vanishes. The pressure is fixed up to
  a constant, which is the Jacobian's null space. The exact solution (Zhong,
  1996) is in ex69_exact.jl.
  ex69.c sets the forcing to −sin(nπy) cos(mπx), which matches SolKx only for
  m = n; here m is the wavenumber in y, as in SolKx.

  Default discretization: Q2/Q1 Taylor–Hood on quadrilaterals. Newton, with GMRES
  and a full Schur-complement fieldsplit: LU on the velocity block, and the
  pressure mass matrix scaled by 1/η as Schur preconditioner.

  Oracle: with velocity degree k and pressure degree k − 1, the L² errors
  converge as O(h^(k+1)) for the velocity and O(h^k) for the pressure (ex69.c's
  q2q1_conv and q1p0_conv tests list the same rates). The default run solves on
  N and 2N cells per side (N from -cells, default 4) and checks both orders.

  Usage (from the examples/ directory):
    julia --project dmplex/ex69.jl -m 1 -n 2 -B 3
    julia --project dmplex/ex69.jl -vel_petscspace_degree 1 -pres_petscspace_degree 0
    mpiexec -n 4 julia --project dmplex/ex69.jl -cells 8
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

include("ex69_exact.jl")

# Command-line arguments when run as a script; none when included (tests, REPL)
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? collect(String, ARGS) : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx per field; for the momentum equation
# f0 = −f and f1 = 2η ε(u) − pI, for the mass equation f0 = −∇·u. Field 0 is the
# velocity, field 1 the pressure: u[uOff[2]+1] is p. Gradients are component-major,
# u_x[c*dim + d + 1] = ∂u_c/∂x_d (0-based c, d). The constants are c = [m, n, B].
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

# f0 = −∇·u
function f0_p(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = -sum(u_x[d*dim+d+1] for d in 0:dim-1)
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

# Pressure block of the preconditioner: the mass matrix scaled by 1/η, spectrally
# equivalent to the Schur complement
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
exact_p(t, x, p, ctx) = (p[1] = SolKxSolution(x, SOLKX[]...)[3]; nothing)
zero_fn(t, x, u, ctx) = (fill!(u, 0); nothing)
one_fn(t, x, u, ctx) = (fill!(u, 1); nothing)

# Integrand of ∫(p − p_e) dx on the pressure-only subDM
function pressure_offset(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    obj[1] = u[uOff[1]+1] - SolKxSolution(x, SOLKX[]...)[3]
    return
end

const exact_u_ptr         = PETSc.@simple_fn(petsclib, exact_u)
const exact_p_ptr         = PETSc.@simple_fn(petsclib, exact_p)
const zero_fn_ptr         = PETSc.@simple_fn(petsclib, zero_fn)
const one_fn_ptr          = PETSc.@simple_fn(petsclib, one_fn)
const f0_u_ptr            = PETSc.@residual_fn(petsclib, f0_u, dim_)
const f1_u_ptr            = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const f0_p_ptr            = PETSc.@residual_fn(petsclib, f0_p, 1)
const g3_uu_ptr           = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const g2_up_ptr           = PETSc.@jacobian_fn(petsclib, g2_up, dim_ * dim_)
const g1_pu_ptr           = PETSc.@jacobian_fn(petsclib, g1_pu, dim_ * dim_)
const g0_pp_ptr           = PETSc.@jacobian_fn(petsclib, g0_pp, 1)
const pressure_offset_ptr = PETSc.@residual_fn(petsclib, pressure_offset, 1)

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

# With -dm_plex_separate_marker the box mesh marks its walls 1 to 4 (bottom,
# right, top, left) in the label "marker", one value per point. A corner node
# belongs to two walls, so each wall gets its own label.
const WALLS = ("markerBottom", "markerRight", "markerTop", "markerLeft")
function create_split_boundary_labels!(dm)
    for (id, name) in enumerate(WALLS)
        LibPETSc.DMCreateLabel(petsclib, dm, name)
        is = LibPETSc.DMGetStratumIS(petsclib, dm, "marker", PetscInt(id))
        is.ptr == C_NULL && continue
        LibPETSc.DMLabelInsertIS(petsclib, LibPETSc.DMGetLabel(petsclib, dm, name), is, PetscInt(1))
        LibPETSc.ISDestroy(petsclib, is)
    end
    return dm
end

# Velocity and pressure fields, residuals, Jacobians and free slip on `dm`
function set_stokes!(dm, simplex, m, n, B; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, 2, 2, simplex; degree = vel_degree, prefix = "vel_")
    fe_p = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, 2, 1, simplex; degree = pres_degree, prefix = "pres_")
    PETSc.copy_quadrature!(fe_p, fe_u)
    PETSc.set_name!(fe_u, "velocity")
    PETSc.set_name!(fe_p, "pressure")
    PETSc.set_field!(dm, 0, fe_u)
    PETSc.set_field!(dm, 1, fe_p)
    PETSc.create_ds!(dm)
    foreach(PETSc.destroy!, (fe_u, fe_p))

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, [m, n, B])
    PETSc.set_residual!(ds, 0, f0_u_ptr, f1_u_ptr)
    PETSc.set_residual!(ds, 1, f0_p_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian!(ds, 0, 1, C_NULL, C_NULL, g2_up_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 1, 0, C_NULL, g1_pu_ptr, C_NULL, C_NULL)
    PETSc.set_jacobian_preconditioner!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu_ptr)
    PETSc.set_jacobian_preconditioner!(ds, 1, 1, g0_pp_ptr, C_NULL, C_NULL, C_NULL)
    PETSc.set_exact_solution!(ds, 0, exact_u_ptr)
    PETSc.set_exact_solution!(ds, 1, exact_p_ptr)

    # Free slip: the normal velocity component (0-based) is set to the exact one,
    # which is zero on the walls; the shear traction is the natural condition
    for (wall, component) in zip(WALLS, (1, 0, 1, 0))
        PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, wall, PETSc.label(dm, wall), [1], 0, [component], exact_u_ptr)
    end
    LibPETSc.DMSetNullSpaceConstructor(petsclib, dm, 1, pressure_nullspace_ptr)
    return dm
end

# L² error of field `field` of `u`, computed on the subDM of that field. The
# pressure is first shifted by the mean of p − p_e: the null space leaves its
# constant undetermined. A nodal shift shifts a Lagrange function (|Ω| = 1).
function field_l2diff!(u, dm, field, exact)
    is, sub = LibPETSc.DMCreateSubDM(petsclib, dm, 1, PetscInt[field])
    usub = LibPETSc.VecGetSubVector(petsclib, u, is)
    if field == 1
        LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(sub).ptr, 0, pressure_offset_ptr)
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
# the 1/η-scaled pressure mass matrix. Applied only when neither -ksp_type nor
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
    solve_ex69(; N = 4, simplex = false, m = 1, n = 1, B = 1, vel_degree = 2, pres_degree = 1, opts...)

Solve SolKx with `N` cells per side; `opts` are PETSc options for the mesh and the solver.
Returns `(; L2_u, L2_p, iterations, h)`, the L² errors of velocity and pressure.
"""
function solve_ex69(; N = 4, simplex = false, m = 1, n = 1, B = 1, vel_degree = 2, pres_degree = 1, opts...)
    N = toint(N)
    simplex = simplex isa Bool ? simplex : toint(simplex) != 0
    m, n, B = tofloat(m), toint(n), tofloat(B)
    0 < N || throw(ArgumentError("-cells must be positive, got $N"))
    SOLKX[] = (; m, n, B)
    comm = MPI.COMM_WORLD
    opts = solver_options(NamedTuple(opts))

    dm = PETSc.DMPlex(petsclib, comm; dm_plex_dim = 2, dm_plex_simplex = Int(simplex),
        dm_plex_box_faces = "$N,$N", dm_plex_separate_marker = nothing, opts...)
    create_split_boundary_labels!(dm)
    set_stokes!(dm, simplex, m, n, B; vel_degree = toint(vel_degree), pres_degree = toint(pres_degree))

    # The coarse levels of -dm_refine_hierarchy (geometric multigrid) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        create_split_boundary_labels!(cdm)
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
    L2_u = field_l2diff!(u, dm, 0, exact_u_ptr)
    L2_p = field_l2diff!(u, dm, 1, exact_p_ptr)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2_u, L2_p, iterations, h = 1 / N)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    # Options left off the command line take the defaults of `solve_ex69`
    params = (;
        N           = toint(get(db, :cells, 4)),
        simplex     = get(db, :simplex, false),
        m           = get(db, :m, 1.0),
        n           = get(db, :n, 1),
        B           = get(db, :B, 1.0),
        vel_degree  = toint(get(db, :vel_petscspace_degree, 2)),
        pres_degree = toint(get(db, :pres_petscspace_degree, 1)),
    )
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    coarse = solve_ex69(; params..., opts...)
    fine = solve_ex69(; params..., opts..., N = 2params.N)
    order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
    expected_u, expected_p = params.vel_degree + 1, params.pres_degree + 1
    for r in (coarse, fine)
        rank0 && @printf("N = %3d: %d Newton iterations, L2 error u %.3e, p %.3e\n", round(Int, 1 / r.h), r.iterations, r.L2_u, r.L2_p)
    end
    rank0 && @printf("observed order u %.2f (expected %d), p %.2f (expected %d)\n", order_u, expected_u, order_p, expected_p)
    order_u > expected_u - 0.3 || error("ex69: velocity L2 error converges with order $order_u, expected $expected_u")
    order_p > expected_p - 0.3 || error("ex69: pressure L2 error converges with order $order_p, expected $expected_p")
    PETSc.finalize(petsclib)
end
