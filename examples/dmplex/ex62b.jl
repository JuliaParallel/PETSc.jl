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
  The pressure is fixed up to a constant, the Jacobian's null space. The model
  is in inclusion_stokes.jl; ex62b_sinking.jl lets the inclusion sink under gravity.

  Discretization: Q2 velocity and discontinuous P1 pressure on the quadrilaterals
  (3D: hexahedra) Gmsh gets by splitting each triangle (tetrahedron). P1 is built
  on the reference cell, so on non-parallelogram cells the pressure and the
  velocity gradient lose an order (Arnold, Boffi and Falk, 2002,
  doi:10.1090/S0025-5718-02-01439-4); uniform -dm_refine makes the cells
  parallelograms in the limit and restores the order. Newton, with the Jacobian of
  τ(∇u) by ForwardDiff; GMRES with a full Schur-complement fieldsplit, LU on both
  blocks (MUMPS on the 3D velocity block), the pressure mass matrix scaled by
  1/η_ve as Schur preconditioner.

  Checks:
    trig  Q2/P1disc converges as O(h³) in L² for the velocity and O(h²) for the
          pressure (Brezzi and Fortin, 1991). The script solves on the Gmsh
          mesh refined -dm_refine and -dm_refine + 1 times and checks both orders.
    bg    in a uniform material the flow is the boundary flow everywhere, and
          after k steps τ_II = 2η ε_II (1 − r^k) in every cell, for any n and G.
          The script checks that to 1e-8.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62b.jl -dm_refine 2
    julia --project dmplex/ex62b.jl -sol bg -n_bg 3 -G_bg 1 -dt 0.1 -nsteps 10
    mpiexec -n 4 julia --project dmplex/ex62b.jl -dim 3 -mesh_h 0.5 -sol bg
  Material options: -mu, -eps0_bg, -n_bg, -eta_min_bg, -eta_max_bg, -rho_bg, -G_bg
  for the matrix, the same with _inclusion (-mu_inclusion) for the inclusion,
  which takes the matrix value when left out.
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# f0_p, the coupling, set_stokes_ds!, SCHUR_LU and field_l2diff!
include("stokes_fe.jl")
# The rheology, the Gmsh mesh, the auxiliary stress and the material options
include("inclusion_stokes.jl")

# ============================================================================
#   Problems
# ============================================================================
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

const trig_u_ptr       = PETSc.@simple_fn(petsclib, trig_u)
const trig_p_ptr       = PETSc.@simple_fn(petsclib, trig_p)
const pure_shear_u_ptr = PETSc.@simple_fn(petsclib, pure_shear_u)
const f0_trig_u_ptr    = PETSc.@residual_fn(petsclib, f0_trig_u, dim_)
const f0_zero_u_ptr    = PETSc.@residual_fn(petsclib, f0_zero_u, dim_)

# (momentum f0, boundary velocity, exact pressure or nothing) of each problem
const PROBLEMS = Dict(
    "trig" => (f0_trig_u_ptr, trig_u_ptr, trig_p_ptr),
    "bg"   => (f0_zero_u_ptr, pure_shear_u_ptr, nothing),
)

# ============================================================================
#   Solve
# ============================================================================
uniform(matrix, inclusion) = matrix[1:5] == inclusion[1:5] && matrix[7] == inclusion[7]
linear_viscous(law) = law[3] == 1 && law[4] == 0 && law[5] == Inf && law[7] == Inf

"""
    solve_ex62b(; dim = 2, sol = "trig", mesh_h = 0.25, mesh_h_inclusion = mesh_h / 2, R = 0.3,
                exx_bg = 1.0, eyy_bg = -1.0, dt = 1.0, nsteps = 1, vel_degree = 2, pres_degree = 1,
                materials = material_constants(PETSc.global_options(petsclib)), opts...)

Take `nsteps` steps of `dt`; `materials` are the constants of the matrix and the inclusion, by default from the material options (see the header), and `opts` are PETSc options for the mesh and the solver.
Returns `(; L2_u, L2_p, iterations, τII)`: the L² errors of velocity and pressure (NaN for bg), the Newton iterations of each step, and the smallest and largest τ_II over the cells after the last step.
"""
function solve_ex62b(; dim = 2, sol = "trig", mesh_h = 0.25, mesh_h_inclusion = mesh_h / 2, R = 0.3,
        exx_bg = 1.0, eyy_bg = -1.0, dt = 1.0, nsteps = 1, vel_degree = 2, pres_degree = 1,
        materials = material_constants(PETSc.global_options(petsclib)), opts...)
    rates = (exx_bg, eyy_bg, -exx_bg - eyy_bg)
    matrix, inclusion = materials
    dim in (2, 3)          || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(PROBLEMS, sol)  || throw(ArgumentError("-sol takes trig or bg, got $sol"))
    0 < R < 1              || throw(ArgumentError("-R must lie in (0, 1), got $R"))
    0 < dt < Inf           || throw(ArgumentError("-dt must be positive and finite, got $dt"))
    0 < nsteps             || throw(ArgumentError("-nsteps must be positive, got $nsteps"))
    dim == 3 || rates[3] == 0 || throw(ArgumentError("in 2D -eyy_bg must be -exx_bg for ∇·u = 0, got $(rates[2])"))
    sol == "trig" && !(uniform(matrix, inclusion) && linear_viscous(matrix)) &&
        throw(ArgumentError("-sol trig needs one linear viscous fluid: set only -mu"))
    PURE_SHEAR[] = rates
    comm = MPI.COMM_WORLD
    opts = solver_options(NamedTuple(opts), dim)

    # g = 0: no gravity in either problem
    f0_u, u_b, p_e = PROBLEMS[sol]
    p = inclusion_problem(comm; dim, h = mesh_h, h_inclusion = mesh_h_inclusion, R,
                          constants = [matrix; inclusion; 0.0; dt], f0_u, u_b, vel_degree, pres_degree, opts...)
    PETSc.destroy!(p.fe_u)
    iterations = Int[]
    for step in 1:nsteps
        PETSc.solve!(p.u, p.snes)
        push!(iterations, PETSc.iteration_number(p.snes))
        update_stress!(p)
        τII = stress_range(p.aux, dim, comm)
        MPI.Comm_rank(comm) == 0 && @printf("step %d: %d Newton iterations, τ_II in [%.6g, %.6g]\n", step, iterations[end], τII...)
    end

    volume = 2.0^dim
    L2_u = p_e === nothing ? NaN : field_l2diff!(p.u, p.dm, 0, u_b; volume)
    L2_p = p_e === nothing ? NaN : field_l2diff!(p.u, p.dm, 1, p_e; volume)
    τII = stress_range(p.aux, dim, comm)
    foreach(PETSc.destroy!, (p.u, p.snes, p.aux, p.aux_next, p.dm_aux, p.dm))
    return (; L2_u, L2_p, iterations, τII)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    params = (;
        dim              = get(db, :dim, 2),
        sol              = get(db, :sol, "trig"),
        mesh_h           = get(db, :mesh_h, 0.25),
        mesh_h_inclusion = get(db, :mesh_h_inclusion, get(db, :mesh_h, 0.25) / 2),
        R                = get(db, :R, 0.3),
        exx_bg           = get(db, :exx_bg, 1.0),
        eyy_bg           = get(db, :eyy_bg, -1.0),
        dt               = get(db, :dt, 1.0),
        nsteps           = get(db, :nsteps, 1),
        vel_degree       = get(db, :vel_degree, 2),
        pres_degree      = get(db, :pres_degree, 1),
    )
    sol = params.sol
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    if sol == "trig"
        # Without -dm_refine, the Gmsh mesh refined once and twice
        refine = get(db, :dm_refine, 1)
        coarse = solve_ex62b(; opts..., params..., dm_refine = refine)
        fine = solve_ex62b(; opts..., params..., dm_refine = refine + 1)
        order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
        rank0 && @printf("L2 error u %.3e → %.3e, p %.3e → %.3e\n", coarse.L2_u, fine.L2_u, coarse.L2_p, fine.L2_p)
        rank0 && @printf("observed order u %.2f (expected 3), p %.2f (expected 2)\n", order_u, order_p)
        order_u > 2.7 || error("ex62b: velocity L2 error converges with order $order_u, expected 3")
        order_p > 1.7 || error("ex62b: pressure L2 error converges with order $order_p, expected 2")
    else
        result = solve_ex62b(; opts..., params...)
        matrix, inclusion = material_constants(db)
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
            rank0 && println("no closed form for -sol bg with two materials")
        end
    end
    PETSc.finalize(petsclib)
end
