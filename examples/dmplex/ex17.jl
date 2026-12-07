# INCLUDE IN MPI TEST
#=
  ex17.jl: linear elasticity −∇·σ(u) = f on the unit square or cube with PetscFE
  Port of PETSc snes/tutorials/ex17.c

  σ = 2μ ε(u) + λ (∇·u) I with ε = ½(∇u + ∇uᵀ). Problems (-sol_type):
    elas_quad         u = (x², y² − 2xy, z² − 2yz), Dirichlet on every face
    elas_trig         u = (sin 2πx, sin 2πy − 2xy, sin 2πz − 2yz), Dirichlet
    elas_axial_disp   uniaxial stress σ_xx = −N: traction −N on x = 1, roller
                      supports on x = 0, y = 0 (and z = 0); plane strain in 2D
  Q_k Lagrange elements on quadrilaterals or hexahedra (k = -displacement_petscspace_degree,
  default 1), CG with algebraic multigrid (GAMG) given the rigid-body modes as near-null space.
  The assembly runs on the CPU (the pointwise functions are Julia callbacks);
  with -gpu only the Vecs, the Mat and the solve with GAMG live on the device.

  Check: degree k converges as O(h^(k+1)) in L² for the trig solution, the
  quadratic one is exact for k ≥ 2 and the linear axial one for every k. The
  default run solves elas_quad with Q1 on N and 2N cells per side and checks order 2.

  Options: -dim 2|3, -N cells per side, -sol_type, -mu shear modulus (default 1),
  -lambda Lamé's first parameter (default 1), -N_traction N (default −1, a pull).

  Usage (from the examples/ directory):
    julia --project dmplex/ex17.jl -sol_type elas_trig -displacement_petscspace_degree 2
    mpiexec -n 4 julia --project dmplex/ex17.jl -dim 3 -N 8 -sol_type elas_axial_disp
    julia --project dmplex/ex17.jl -gpu hip -dim 3 -N 32
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

# -gpu cuda or -gpu hip: defines gpu, backend and gpu_options
include(joinpath(@__DIR__, "..", "gpu.jl"))

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx with f0 = −f and f1 = σ.
# Gradients are component-major: u_x[c*dim + d + 1] = ∂u_c/∂x_d (0-based c, d).
# The constants are c = [μ, λ, N]; the exact solutions read them from MATERIAL.
const MATERIAL = Ref((μ = 1.0, λ = 1.0, N = -1.0))

zero_u(t, x, u, ctx) = (fill!(u, 0); nothing)

function quadratic_u(t, x, u, ctx)
    u[1] = x[1]^2
    for c in 2:length(x)
        u[c] = x[c]^2 - 2 * x[c-1] * x[c]
    end
    return
end

function trig_u(t, x, u, ctx)
    u[1] = sin(2π * x[1])
    for c in 2:length(x)
        u[c] = sin(2π * x[c]) - 2 * x[c-1] * x[c]
    end
    return
end

# Young's modulus and Poisson ratio of uniaxial stress: in 3D the usual ones,
# in 2D plane strain E' = 4μ(λ + μ)/(λ + 2μ) and ν' = λ/(λ + 2μ)
uniaxial_moduli(μ, λ, dim) = dim == 3 ? (μ * (3λ + 2μ) / (λ + μ), λ / (2(λ + μ))) :
                                        (4μ * (λ + μ) / (λ + 2μ), λ / (λ + 2μ))

# σ_xx = −N, every other σ_ij = 0: ε_xx = −N/E, the transverse strains ν N/E
function axial_disp_u(t, x, u, ctx)
    (; μ, λ, N) = MATERIAL[]
    E, ν = uniaxial_moduli(μ, λ, length(x))
    u[1] = -N / E * x[1]
    for c in 2:length(x)
        u[c] = ν * N / E * x[c]
    end
    return
end

# f0 = ∇·σ(u_e) = (2μ, …, 2μ, 2λ + 4μ)
function f0_quad(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    μ, λ = c[1], c[2]
    fill!(f0, 2μ)
    f0[dim] = 2λ + 4μ
    return
end

# f0 = ∇·σ(u_e) = μΔu_e + (μ + λ)∇(∇·u_e)
function f0_trig(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    μ, λ = c[1], c[2]
    for d in 1:dim
        f0[d] = -(2μ + λ) * 4π^2 * sin(2π * x[d]) - (d < dim ? 2(μ + λ) : 0)
    end
    return
end

# Boundary term f0_bd = −σ·n = −t with traction t = −N e_x
function f0_axial_bd(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, n, nc, c, f0)
    fill!(f0, 0)
    f0[1] = c[3]
    return
end

# f1 = σ = μ(∇u + ∇uᵀ) + λ(∇·u) I
function f1_elas(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    μ, λ = c[1], c[2]
    div_u = sum(u_x[d*dim+d+1] for d in 0:dim-1)
    for i in 0:dim-1, j in 0:dim-1
        f1[i*dim+j+1] = μ * (u_x[i*dim+j+1] + u_x[j*dim+i+1]) + (i == j ? λ * div_u : 0)
    end
    return
end

# g3[i,k,j,l] = ∂f1[i,j]/∂(∂u_k/∂x_l) = μ(δ_ik δ_jl + δ_il δ_jk) + λ δ_ij δ_kl
function g3_elas(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    μ, λ = c[1], c[2]
    fill!(g3, 0)
    for i in 0:dim-1, j in 0:dim-1
        g3[((i*dim+i)*dim+j)*dim+j+1] += μ
        g3[((i*dim+j)*dim+j)*dim+i+1] += μ
        g3[((i*dim+j)*dim+i)*dim+j+1] += λ
    end
    return
end

const zero_u_ptr       = PETSc.@simple_fn(petsclib, zero_u)
const quadratic_u_ptr  = PETSc.@simple_fn(petsclib, quadratic_u)
const trig_u_ptr       = PETSc.@simple_fn(petsclib, trig_u)
const axial_disp_u_ptr = PETSc.@simple_fn(petsclib, axial_disp_u)
const f0_quad_ptr      = PETSc.@residual_fn(petsclib, f0_quad, dim_)
const f0_trig_ptr      = PETSc.@residual_fn(petsclib, f0_trig, dim_)
const f0_axial_bd_ptr  = PETSc.@bd_fn(petsclib, f0_axial_bd, dim_)
const f1_elas_ptr      = PETSc.@residual_fn(petsclib, f1_elas, dim_ * dim_)
const g3_elas_ptr      = PETSc.@jacobian_fn(petsclib, g3_elas, dim_^4)

# (f0, exact solution) of each problem
const PROBLEMS = Dict(
    "elas_quad"       => (f0_quad_ptr, quadratic_u_ptr),
    "elas_trig"       => (f0_trig_ptr, trig_u_ptr),
    "elas_axial_disp" => (C_NULL, axial_disp_u_ptr),
)

# ============================================================================
#   Discretization
# ============================================================================
# Face values of the "marker" label with -dm_plex_separate_marker:
# 2D bottom 1, right 2, top 3, left 4; 3D z = 0 1, z = 1 2, y = 0 3, y = 1 4, x = 1 5, x = 0 6
right_face(dim) = dim == 3 ? 5 : 2
left_face(dim)  = dim == 3 ? 6 : 4

# Boundary conditions of `sol_type` (components are 0-based, as in PETSc)
function add_boundaries!(dm, ds, sol_type, dim, exact)
    marker = PETSc.label(dm, "marker")
    essential(name, faces, comps, f) =
        PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, name, marker, faces, 0, comps, f, C_NULL, C_NULL)
    if sol_type == "elas_axial_disp"
        PETSc.add_natural_boundary!(dm, ds, "traction", marker, right_face(dim), 0, f0_axial_bd_ptr)
        essential("left", [left_face(dim)], [0], zero_u_ptr)
        essential("bottom", [1], [dim - 1], zero_u_ptr)
        dim == 3 && essential("front", [3], [1], zero_u_ptr)
    else
        essential("wall", 1:2dim, Int[], exact)
    end
    return dm
end

# Rigid-body modes of `dm` as the near-null space PETSc attaches to each matrix
# it creates from the DM, for GAMG. Signature of DMSetNearNullSpaceConstructor.
function rigid_body_modes(dm::Ptr{Cvoid}, field::PetscInt, ::PetscInt, nsp::Ptr{LibPETSc.CMatNullSpace})::Cint
    sp = LibPETSc.DMPlexCreateRigidBody(petsclib, LibPETSc.PetscDM{typeof(petsclib)}(dm; own = false), field)
    # PETSc takes over the null space
    sp.own = false
    unsafe_store!(nsp, sp.ptr)
    return 0
end
const rigid_body_modes_ptr = @cfunction(rigid_body_modes, Cint, (Ptr{Cvoid}, PetscInt, PetscInt, Ptr{LibPETSc.CMatNullSpace}))

# ============================================================================
#   Solve
# ============================================================================
"""
    solve_ex17(; dim = 2, N = 4, degree = 1, sol_type = "elas_quad", μ = 1.0, λ = 1.0, N_traction = -1.0, opts...)

Solve with `N` cells per side and Q`degree` elements; `opts` are PETSc options for the mesh and the solver.
Returns `(; L2, niter, h)`, with `L2` the L² error.
"""
function solve_ex17(; dim = 2, N = 4, degree = 1, sol_type = "elas_quad", μ = 1.0, λ = 1.0, N_traction = -1.0, opts...)
    dim in (2, 3) || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(PROBLEMS, sol_type) || throw(ArgumentError("-sol_type takes one of $(join(keys(PROBLEMS), ", ")), got $sol_type"))
    0 < μ || throw(ArgumentError("-mu must be positive, got $μ"))
    MATERIAL[] = (; μ, λ, N = N_traction)
    comm = MPI.COMM_WORLD
    opts = (; ksp_type = "cg", pc_type = "gamg", opts..., gpu_options...)

    dm = PETSc.DMPlex(petsclib, comm; dm_plex_dim = dim, dm_plex_simplex = 0,
                      dm_plex_box_faces = join(fill(N, dim), ","), dm_plex_separate_marker = nothing, opts...)
    fe = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, false; degree, prefix = "displacement_")
    PETSc.set_name!(fe, "displacement")
    PETSc.set_field!(dm, 0, fe)
    PETSc.create_ds!(dm)
    PETSc.destroy!(fe)

    f0, exact = PROBLEMS[sol_type]
    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, [μ, λ, N_traction])
    PETSc.set_residual!(ds, 0, f0, f1_elas_ptr)
    PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_elas_ptr)
    PETSc.set_exact_solution!(ds, 0, exact, C_NULL)
    add_boundaries!(dm, ds, sol_type, dim, exact)

    # The coarse levels of -dm_refine_hierarchy (geometric multigrid) need the same problem
    cdm = PETSc.coarse_dm(dm)
    while cdm.ptr != C_NULL
        PETSc.copy_disc!(cdm, dm)
        LibPETSc.DMSetNearNullSpaceConstructor(petsclib, cdm, 0, rigid_body_modes_ptr)
        cdm = PETSc.coarse_dm(cdm)
    end
    LibPETSc.DMSetNearNullSpaceConstructor(petsclib, dm, 0, rigid_body_modes_ptr)

    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    u = PETSc.global_vec(dm)
    PETSc.solve!(u, snes)
    niter = PETSc.iteration_number(snes)
    L2 = PETSc.l2diff(dm, 0.0, [exact], nothing, u)

    foreach(PETSc.destroy!, (u, snes, dm))
    return (; L2, niter, h = 1 / N)
end

# Order k + 1 for the trig solution with Q_k, `:exact` where Q_k holds u_e
function expected_order(sol_type, degree)
    sol_type == "elas_axial_disp" && return :exact
    sol_type == "elas_quad" && degree >= 2 && return :exact
    return degree + 1
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    params = (;
        dim        = get(db, :dim, 2),
        N          = get(db, :N, 4),
        degree     = get(db, :displacement_petscspace_degree, 1),
        sol_type   = get(db, :sol_type, "elas_quad"),
        μ          = get(db, :mu, 1.0),
        λ          = get(db, :lambda, 1.0),
        N_traction = get(db, :N_traction, -1.0),
    )
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    expected = expected_order(params.sol_type, params.degree)
    coarse = solve_ex17(; opts..., params...)
    rank0 && @printf("N = %3d: %d Newton iterations\n", params.N, coarse.niter)
    rank0 && @printf("N = %3d: L2 error %.3e\n", params.N, coarse.L2)
    if expected isa Integer
        fine = solve_ex17(; opts..., params..., N = 2params.N)
        order = log2(coarse.L2 / fine.L2)
        rank0 && @printf("N = %3d: L2 error %.3e, observed order %.2f (expected %d)\n", 2params.N, fine.L2, order, expected)
        expected - 0.2 < order < expected + 0.3 || error("ex17: L2 error converges with order $order, expected $expected")
    else
        coarse.L2 < 1e-8 || error("ex17: Q$(params.degree) must reproduce $(params.sol_type), L2 error $(coarse.L2)")
    end
    PETSc.finalize(petsclib)
end
