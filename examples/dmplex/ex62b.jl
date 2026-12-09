# INCLUDE IN MPI TEST
#=
  ex62b.jl: Stokes flow past an inclusion with a power-law Maxwell rheology,
  on a Gmsh mesh with PetscFE.

    −∇·(τ − pI) = f,   ∇·u = 0   on Ω = (−1, 1)^dim

  A circular (3D: spherical) inclusion of radius R sits at the origin, and Gmsh
  meshes its edge. The matrix (phase 1) and the inclusion (phase 2) each have a
  creep law, a density and a shear modulus:
    η = 1/(1/η_pl + 1/η_max) + η_min,   η_pl = η₀ (ε_II/ε₀)^(1/n − 1)
    τ = 2η_ve ε(u) + r τ_old,   η_ve = η/(1 + De),   r = De/(1 + De),   De = η/(GΔt)
  with ε_II = √(½ ε:ε). τ is the Maxwell stress after one backward Euler step
  from τ_old; G = Inf gives a viscous fluid. The phase and τ_old are cell values
  (DG0) of an auxiliary field. The pressure is defined up to a constant.

  -sol trig: f = −μΔu_e + ∇p_e with ex62's trig solution and u = u_e on the
  walls, for one linear viscous fluid of viscosity μ. The L² errors must fall as
  h³ (velocity) and h² (pressure) between the Gmsh mesh refined -refine and
  -refine + 1 times (default 1).
  -sol bg: f = 0 and pure shear u = (ε̇_xx x, ε̇_yy y[, ε̇_zz z]) on the walls, on
  the Gmsh mesh refined -refine times (default 0). In a uniform material the
  flow is that everywhere, and after k steps τ_II = 2η ε_II (1 − r^k) in every
  cell, for any n and G, to 1e-8.

  Q2 velocity and discontinuous P1 pressure, on the quadrilaterals (hexahedra)
  Gmsh makes by splitting each triangle (tetrahedron). P1 lives on the reference
  cell, so on cells that aren't parallelograms the pressure and the velocity
  gradient lose an order (Arnold, Boffi and Falk, 2002,
  doi:10.1090/S0025-5718-02-01439-4); uniform refinement brings the cells closer
  to parallelograms and the order back. Newton with the Jacobian of τ(∇u) from
  ForwardDiff, then GMRES with a full Schur fieldsplit: LU on both blocks
  (MUMPS on the 3D velocity block) and the pressure mass matrix scaled by
  1/η_ve for the Schur complement.

  The model is in ../shared/inclusion_stokes.jl; ex62b_sinking.jl lets the inclusion sink.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62b.jl -refine 2
    julia --project dmplex/ex62b.jl -sol bg -n_bg 3 -G_bg 1 -dt 0.1 -nsteps 10
    mpiexec -n 4 julia --project dmplex/ex62b.jl -dim 3 -mesh_h 0.5 -sol bg

  Material options for the matrix: -mu, -eps0_bg, -n_bg, -eta_min_bg,
  -eta_max_bg, -rho_bg, -G_bg. The inclusion takes the same with _inclusion
  (-mu_inclusion, ...), and the matrix value when one is left out.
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
include(joinpath(@__DIR__, "..", "shared", "inclusion_stokes.jl"))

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
    μ = law(c, 1).η₀
    u₁ = (dim - 1) * sin(π * x[1]) + sum(sin(π * x[d]) for d in 2:dim)
    f0[1] = -μ * π^2 * u₁ - 2π * cos(2π * x[1])
    for d in 2:dim
        f0[d] = μ * π^3 * cos(π * x[1]) * x[d] - 2π * cos(2π * x[d])
    end
    return
end

function f0_zero_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    fill!(f0, 0)
    return
end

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

# Same rheology in both phases (the densities may differ)
uniform(matrix, inclusion) = all(k == :ρ || matrix[k] == inclusion[k] for k in LAW)
linear_viscous(m) = m.n == 1 && m.η_min == 0 && m.η_max == Inf && m.G == Inf

# τ_II after k backward Euler Maxwell steps of Δt in the uniform flow with strain
# rates ε̇: τ_II = 2η ε_II (1 − r^k), r = η/(η + GΔt). In 2D ε̇_zz = 0.
function uniform_τII(m, ε̇, Δt, k)
    (; η₀, ε₀, n, η_min, η_max, G) = m
    εII = sqrt(sum(abs2, ε̇) / 2)
    η   = 1 / (1 / (η₀ * (εII / ε₀)^(1 / n - 1)) + 1 / η_max) + η_min
    r   = η / (η + G * Δt)

    return 2η * εII * (1 - r^k)
end

# ============================================================================
#   Solve
# ============================================================================
# Take nsteps steps of dt. Returns the L² errors of velocity and pressure (NaN
# for bg), the Newton iterations of each step and the τ_II range over the cells.
function solve_ex62b(; dim              = get(db, :dim, 2),
                       sol              = get(db, :sol, "trig"),
                       refine           = get(db, :refine, 0),
                       mesh_h           = get(db, :mesh_h, 0.25),
                       mesh_h_inclusion = get(db, :mesh_h_inclusion, mesh_h / 2),
                       R                = get(db, :R, 0.3),
                       exx_bg           = get(db, :exx_bg, 1.0),
                       eyy_bg           = get(db, :eyy_bg, -1.0),
                       dt               = get(db, :dt, 1.0),
                       nsteps           = get(db, :nsteps, 1),
                       vel_degree       = get(db, :vel_degree, 2),
                       pres_degree      = get(db, :pres_degree, 1),
                       opts...)
    matrix, inclusion = material_constants(db)
    rates = (exx_bg, eyy_bg, -exx_bg - eyy_bg)
    dim in (2, 3)         || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    haskey(PROBLEMS, sol) || throw(ArgumentError("-sol takes trig or bg, got $sol"))
    0 < R  < 1            || throw(ArgumentError("-R must lie in (0, 1), got $R"))
    0 < dt < Inf          || throw(ArgumentError("-dt must be positive and finite, got $dt"))
    0 < nsteps            || throw(ArgumentError("-nsteps must be positive, got $nsteps"))
    if dim == 2 && rates[3] != 0
        throw(ArgumentError("in 2D ∇·u = 0 needs -eyy_bg = -exx_bg, got $exx_bg and $eyy_bg"))
    end
    if sol == "trig" && !(uniform(matrix, inclusion) && linear_viscous(matrix))
        throw(ArgumentError("-sol trig needs one linear viscous fluid: set only -mu"))
    end

    PURE_SHEAR[] = rates
    comm = MPI.COMM_WORLD

    # No gravity in either problem
    f0_u, u_b, p_e = PROBLEMS[sol]
    c = constants(matrix, inclusion, 0.0, dt)
    p = inclusion_problem(comm; dim, h = mesh_h, h_inclusion = mesh_h_inclusion, R, refine,
                          constants = c, f0_u, u_b, vel_degree, pres_degree, opts...)
    PETSc.destroy!(p.fe_u)
    iterations = Int[]
    for step in 1:nsteps
        PETSc.solve!(p.u, p.snes)
        push!(iterations, PETSc.iteration_number(p.snes))
        update_stress!(p)
        τII = stress_range(p.aux, dim, comm)
        if MPI.Comm_rank(comm) == 0
            @printf("step %d: %d Newton iterations, τ_II in [%.6g, %.6g]\n",
                    step, iterations[end], τII...)
        end
    end

    # |Ω|, to give p the mean of p_e
    volume = 2.0^dim
    L2_u = p_e === nothing ? NaN : field_l2diff!(p.u, p.dm, 0, u_b; volume)
    L2_p = p_e === nothing ? NaN : field_l2diff!(p.u, p.dm, 1, p_e; volume)
    τII = stress_range(p.aux, dim, comm)
    foreach(PETSc.destroy!, (p.u, p.snes, p.aux, p.aux_next, p.dm_aux, p.dm))
    return (; L2_u, L2_p, iterations, τII)
end

if abspath(PROGRAM_FILE) == @__FILE__
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    if get(db, :sol, "trig") == "trig"
        k = get(db, :refine, 1)
        coarse, fine = solve_ex62b(; refine = k), solve_ex62b(; refine = k + 1)
        order_u, order_p = log2(coarse.L2_u / fine.L2_u), log2(coarse.L2_p / fine.L2_p)
        if rank0
            @printf("L2 error u %.3e → %.3e, p %.3e → %.3e\n",
                    coarse.L2_u, fine.L2_u, coarse.L2_p, fine.L2_p)
            @printf("observed order u %.2f (expected 3), p %.2f (expected 2)\n", order_u, order_p)
        end
        order_u > 2.7 || error("velocity L2 error converges with order $order_u, expected 3")
        order_p > 1.7 || error("pressure L2 error converges with order $order_p, expected 2")
    else
        result = solve_ex62b()
        matrix, inclusion = material_constants(db)
        if uniform(matrix, inclusion)
            exx, eyy = get(db, :exx_bg, 1.0), get(db, :eyy_bg, -1.0)
            rates = (exx, eyy, -exx - eyy)
            expected = uniform_τII(matrix, rates, get(db, :dt, 1.0), get(db, :nsteps, 1))
            rank0 && @printf("τ_II expected %.10g\n", expected)

            all(abs.(result.τII .- expected) .< 1e-8 * expected) ||
                error("τ_II in $(result.τII), expected $expected in every cell")
        else
            rank0 && println("no closed form for -sol bg with two materials")
        end
    end
    PETSc.finalize(petsclib)
end
