# Van der Pol oscillator with an IMEX or fully implicit time stepper
#=
  ex16.jl: van der Pol equation y″ − μ((1 − y²) y′ − y) = 0, as the system
      u₁′ = u₂,   u₂′ = μ((1 − u₁²) u₂ − u₁)
  Port of PETSc ts/tutorials/ex16.c. Serial: a 2-unknown ODE.

  With -imex (the default) the TS solves F(u′, u) = G(u), with the nonstiff
  G = [u₂, 0] and the stiff F = [u₁′, u₂′ − μ((1 − u₁²) u₂ − u₁)]; ARKIMEX
  methods treat G explicitly. With -imex false, G = 0 and F holds the whole
  system, F₁ = u₁′ − u₂. ex16.c writes F₁ = u₁′ + u₂ there, a sign error that
  solves u₁′ = −u₂.
  The example registers the 2nd-order ARKIMEX scheme `myark2`, as ex16.c does.

  Check: the IMEX split and the fully implicit form are the same ODE, so they
  agree to the time-stepping error (exactly, for the default backward Euler).

  Usage (from the examples/ directory):
    julia --project ts/ex16.jl -mu 1000 -monitor
    julia --project ts/ex16.jl -ts_type arkimex -ts_arkimex_type myark2 -ts_adapt_type none
    julia --project ts/ex16.jl -imex false -ts_type arkimex
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

# ============================================================================
#   Physics
# ============================================================================
# Initial state on the slow manifold, so the first steps do not dominate the error
initial_state(μ) = [2.0, -2 / 3 + 10 / (81μ) - 292 / (2187μ^2)]

# Explicit part G(u)
rhs(u, imex) = (imex ? u[2] : zero(u[2]), zero(u[2]))

# Implicit residual F(u′, u)
function residual(u̇, u, μ, imex)
    F₁ = u̇[1] - (imex ? zero(u[2]) : u[2])
    F₂ = u̇[2] - μ * ((1 - u[1]^2) * u[2] - u[1])
    return (F₁, F₂)
end

# Shifted Jacobian a ∂F/∂u′ + ∂F/∂u
ijacobian(u, a, μ, imex) = [a                        (imex ? 0.0 : -1.0)
                            μ * (2u[1] * u[2] + 1)   a - μ * (1 - u[1]^2)]

# ============================================================================
#   Solve
# ============================================================================
# The ARKIMEX tableaus (At implicit, A explicit) of ex16.c's `myark2`, order 2
function register_myark2()
    At = [0                      0                      0
          0.12132034355964257320 0.29289321881345247560 0
          0.20710678118654752440 0.5                    0.29289321881345247560]
    A  = [0                      0                      0
          0.41421356237309504880 0                      0
          0.75                   0.25                   0]
    # PETSc reads the tableaus row by row
    rowmajor(M) = vec(permutedims(M))
    LibPETSc.TSARKIMEXRegister(petsclib, "myark2", 2, 3, rowmajor(At), nothing, nothing,
        rowmajor(A), nothing, nothing, nothing, nothing, 0, nothing, nothing)
end
# Once per PETSc session: registering a name twice is a PETSc error
register_myark2()

toreal(v) = v isa Real ? Float64(v) : parse(Float64, v)
# A flag given without a value is on
tobool(v) = v in (nothing, "") || (v isa Bool ? v : parse(Bool, v))

# Print the solution at multiples of 0.1, interpolated inside the step just taken
function print_outputs(ts, step, t, next_output, work)
    while next_output[] <= min(t, PETSc.max_time(ts))
        x = PETSc.interpolate!(work, ts, next_output[])
        @printf("[%.1f] %d TS %.6f (dt = %.6f) X % 12.6e % 12.6e\n",
            next_output[], step, t, PETSc.timestep(ts), x[1], x[2])
        next_output[] += 0.1
    end
end

"""
    solve_ex16(; mu = 1000, imex = true, monitor = false, final_time = 0.5, dt = 0.01, opts...)

Integrate the van der Pol system to `final_time` with backward Euler, or the stepper `opts` select.
`opts` are PETSc TS options; values may be strings, as on the command line.
Returns `(; u, steps, final_time, mu, imex, type)`.
"""
function solve_ex16(; mu = 1000, imex = true, monitor = false, final_time = 0.5, dt = 0.01, opts...)
    μ, split = toreal(mu), tobool(imex)
    ts = PETSc.TS(petsclib, MPI.COMM_SELF;
        exact_final_time = LibPETSc.TS_EXACTFINALTIME_STEPOVER, opts...)
    PETSc.set_type!(ts, :beuler)
    u = PETSc.PetscVec(petsclib, initial_state(μ))
    J = PETSc.PetscMat(petsclib, 2, 2, petsclib.PetscInt(2))
    work = similar(u)

    PETSc.set_rhs_function!(ts) do G, _, _, x
        PETSc.with_local_array!((x, G); write = (false, true)) do x, G
            G .= rhs(x, split)
        end
    end
    PETSc.set_ifunction!(ts) do F, _, _, x, ẋ
        PETSc.with_local_array!((x, ẋ, F); write = (false, false, true)) do x, ẋ, F
            F .= residual(ẋ, x, μ, split)
        end
    end
    PETSc.set_ijacobian!(ts, J) do A, _, _, _, x, _, a
        A[1:2, 1:2] = PETSc.with_local_array!(x -> ijacobian(x, a, μ, split), x; write = false)
        PETSc.assemble!(A)
    end
    if tobool(monitor)
        next_output = Ref(0.0)
        PETSc.set_monitor!((ts, step, t, _) -> print_outputs(ts, step, t, next_output, work), ts)
    end

    PETSc.set_max_time!(ts, final_time)
    PETSc.set_timestep!(ts, dt)
    PETSc.solve!(u, ts)

    result = (; u = u[:], steps = PETSc.step_number(ts), final_time = PETSc.solve_time(ts),
        mu = μ, imex = split, type = PETSc.type_name(ts))
    foreach(PETSc.destroy!, (work, J, u, ts))
    return result
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    params = (;
        mu         = get(db, :mu, 1000.0),
        imex       = get(db, :imex, true),
        monitor    = get(db, :monitor, false),
        final_time = get(db, :final_time, 0.5),
        dt         = get(db, :dt, 0.01),
    )
    r = solve_ex16(; opts..., params...)
    @printf("TS %s, mu %g, imex %s, steps %d, ftime %g\n", r.type, r.mu, r.imex, r.steps, r.final_time)
    @printf("u = [% .10e, % .10e]\n", r.u...)

    # The other form of the same ODE
    other = solve_ex16(; opts..., params..., imex = !r.imex, monitor = false)
    isapprox(r.u, other.u; rtol = 1e-2) ||
        error("IMEX and fully implicit forms disagree: $(r.u) vs $(other.u)")
    PETSc.finalize(petsclib)
end
