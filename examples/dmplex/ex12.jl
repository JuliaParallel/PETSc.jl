# INCLUDE IN MPI TEST
#=
  ex12.jl: −∇·(κ∇u) = f on the unit square or cube with PetscFE
  Port of PETSc snes/tutorials/ex12.c (its field and nonlinear coefficients)

  κ = 1 + y (-coeff field) or κ = 1 + u (-coeff nonlinear), and f = −∇·(κ∇u_e)
  for the exact solution u_e = |x|²:
    field:      f = −(2d + 2) y − 2d
    nonlinear:  f = −(2d + 4)|x|² − 2d
  The boundary condition is u = u_e (-bc dirichlet) or the flux κ∇u_e·n on
  every face (-bc neumann, field coefficient only; u is then known up to a
  constant, which is removed before comparing).
  Lagrange elements (P on triangles in 2D, Q on hexahedra in 3D) of degree
  -petscspace_degree (default 1), Newton with the assembled Jacobian.
  The assembly runs on the CPU (the pointwise functions are Julia callbacks);
  with -gpu only the Vecs, the Mat and the linear solve live on the device.

  Oracle: u_e is quadratic, so degree ≥ 2 reproduces it to solver tolerance and
  degree 1 converges as O(h²) in L². The default run solves on N and 2N cells
  per side and checks that order.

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

# Command-line arguments when run as a script; none when included (tests, REPL)
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? collect(String, ARGS) : String[]

# ============================================================================
#   GPU selection (-gpu cuda or -gpu hip)
# ============================================================================
# Rank number within its node, to give each rank of a node its own GPU
function node_rank()
    MPI.Initialized() || MPI.Init()
    node = MPI.Comm_split_type(MPI.COMM_WORLD, MPI.COMM_TYPE_SHARED, 0)
    r = MPI.Comm_rank(node)
    MPI.free(node)
    return r
end

const gpu = get(PETSc.parse_options(cli), :gpu, "none")
if gpu == "cuda"
    using CUDA
elseif gpu == "hip"
    using AMDGPU
elseif gpu != "none"
    error("-gpu takes cuda or hip, got $gpu")
end

# The DM gets device Vec and Mat types; PETSc uses the GPU selected here, so
# this comes before PETSc.initialize
if gpu == "cuda"
    CUDA.device!(node_rank() % length(CUDA.devices()))
    const gpu_options = (; dm_vec_type = "cuda", dm_mat_type = "aijcusparse")
elseif gpu == "hip"
    AMDGPU.device!(AMDGPU.devices()[node_rank() % length(AMDGPU.devices()) + 1])
    const gpu_options = (; dm_vec_type = "hip", dm_mat_type = "aijhipsparse")
else
    const gpu_options = (;)
end

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v f0 + ∇v·f1 dx, so f0 = −f and f1 = κ∇u.
# Each pointwise function gets the field values u, gradients u_x (component-major)
# and the point x; uOff[1] is the offset of the only field.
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
        PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "wall", marker, [1], 0, Int[], u_exact_ptr)
    else
        PETSc.add_natural_boundary!(dm, ds, "flux", marker, 1, 0, f0_bd_field_ptr)
    end
    return dm
end

# Shift u by the constant c = ∫(u − u_e) dx / |Ω| (|Ω| = 1), which a pure-Neumann
# problem leaves undetermined. A nodal shift shifts a Lagrange function.
function remove_offset!(u, dm)
    LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(dm).ptr, 0, offset_density_ptr)
    c = LibPETSc.DMPlexComputeIntegralFEM(petsclib, dm, u, C_NULL)
    PETSc.with_local_array!(a -> a .-= c, u)
    return u
end

# ============================================================================
#   Solve
# ============================================================================
toint(n) = n isa Integer ? Int(n) : parse(Int, n)

"""
    solve_ex12(; dim = 2, N = 8, degree = 1, coeff = "field", bc = "dirichlet", opts...)

Solve the problem on a box mesh with `N` cells per side and Lagrange elements of degree `degree`.
`opts` are PETSc options for the mesh and the solver; sizes may be strings, as on the command line.
Returns `(; L2, iterations, h)`, with `L2` the L² error against u_e = |x|².
"""
function solve_ex12(; dim = 2, N = 8, degree = 1, coeff = "field", bc = "dirichlet", opts...)
    dim, N, degree = toint(dim), toint(N), toint(degree)
    dim in (2, 3) || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    coeff in ("field", "nonlinear") || throw(ArgumentError("-coeff takes field or nonlinear, got $coeff"))
    bc in ("dirichlet", "neumann") || throw(ArgumentError("-bc takes dirichlet or neumann, got $bc"))
    # with κ = 1 + u the Neumann Jacobian is singular along 1/(1 + u), not the constants
    (coeff, bc) == ("nonlinear", "neumann") && throw(ArgumentError("-bc neumann needs -coeff field"))
    comm = MPI.COMM_WORLD
    opts = (; opts..., gpu_options...)

    # Triangles in 2D; hexahedra in 3D, as PETSc_jll has no tetrahedral mesher
    simplex = dim == 2
    dm = PETSc.DMPlex(petsclib, comm, dim, simplex, fill(N, dim); opts...)
    fe = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, 1, simplex; degree)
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
    nullspace = PETSc.mat_nullspace_create(petsclib, comm; has_const = true)
    if bc == "neumann"
        # The Jacobian exists only after setup
        PETSc.setup!(snes)
        PETSc.set_jacobian_nullspace!(snes, nullspace)
    end

    # Zero initial guess; the assembly inserts the Dirichlet values
    PETSc.solve!(u, snes)
    iterations = PETSc.iteration_number(snes)

    bc == "neumann" && remove_offset!(u, dm)
    L2 = PETSc.l2diff(dm, 0.0, [u_exact_ptr], nothing, u)

    foreach(PETSc.destroy!, (nullspace, u, snes, dm))
    return (; L2, iterations, h = 1 / N)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    params = (;
        dim    = get(db, :dim, 2),
        N      = toint(get(db, :N, 8)),
        degree = toint(get(db, :petscspace_degree, 1)),
        coeff  = get(db, :coeff, "field"),
        bc     = get(db, :bc, "dirichlet"),
    )
    coarse = solve_ex12(; params..., opts...)
    fine   = solve_ex12(; params..., opts..., N = 2params.N)
    order  = log2(coarse.L2 / fine.L2)
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        @printf("N = %3d: L2 error %.3e, %d Newton iterations\n", params.N, coarse.L2, coarse.iterations)
        @printf("N = %3d: L2 error %.3e, %d Newton iterations\n", 2params.N, fine.L2, fine.iterations)
        params.degree == 1 && @printf("observed order %.2f (expected 2)\n", order)
    end
    if params.degree == 1
        1.8 < order < 2.3 || error("ex12: L2 error converges with order $order, expected 2")
    else
        fine.L2 < 1e-8 || error("ex12: degree $(params.degree) must reproduce u = |x|², L2 error $(fine.L2)")
    end
    PETSc.finalize(petsclib)
end
