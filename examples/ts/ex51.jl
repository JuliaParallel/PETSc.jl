# Accuracy of TS schemes on a small ODE with a closed-form solution
#=
  ex51.jl: u₁′ = cos t,  u₂′ = sin u₂,  u(0) = (0, 1), on 0 ≤ t ≤ 1
  Exact solution u₁ = sin t,  u₂ = 2 atan(eᵗ tan ½).
  Port of PETSc ts/tutorials/ex51.c. Serial: a 2-unknown ODE.

  Two ways to hand the ODE to PETSc:
    -form rhs       u′ = f(t, u) through set_rhs_function!, with the Rosenbrock
                    scheme ra34pw2 (order 3) by default
    -form implicit  F(t, u, u′) = u′ − f(t, u) = 0 through set_ifunction! and
                    set_ijacobian!, with s-stage Gauss (order 2s, -ts_irk_nstages s)
  TSIRK needs an AIJ Jacobian; -snes_mf works, -snes_mf_operator does not.
  From 3 stages on, the default SNES tolerance limits the accuracy: add
  -snes_rtol 1e-14 -snes_atol 1e-14 to see order 2s.

  Check: the errors at t = 1 for dt and dt/2 give at least the scheme's order
  p (-order p).

  Usage (from the examples/ directory):
    julia --project ts/ex51.jl
    julia --project ts/ex51.jl -ts_type rk -ts_rk_type 5dp -order 5
    julia --project ts/ex51.jl -form implicit -ts_irk_nstages 2 -order 4
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

# ============================================================================
#   Physics
# ============================================================================
f(t, u) = (cos(t), sin(u[2]))
exact(t) = [sin(t), 2atan(exp(t) * tan(0.5))]

# F = u′ − f(t, u)
residual(t, u, u̇) = u̇ .- f(t, u)

# Shifted Jacobian a ∂F/∂u′ + ∂F/∂u
ijacobian(u, a) = [a 0; 0 a - cos(u[2])]

# ============================================================================
#   Solve
# ============================================================================
function set_rhs_form!(ts)
    PETSc.set_type!(ts, :rosw)
    PETSc.set_rhs_function!(ts) do F, _, t, u
        PETSc.with_local_array!((u, F); write = (false, true)) do u, F
            F .= f(t, u)
        end
    end
    return nothing
end

function set_implicit_form!(ts, J)
    PETSc.set_type!(ts, :irk)
    PETSc.set_ifunction!(ts) do F, _, t, u, u̇
        PETSc.with_local_array!((u, u̇, F); write = (false, false, true)) do u, u̇, F
            F .= residual(t, u, u̇)
        end
    end
    PETSc.set_ijacobian!(ts, J) do A, _, _, _, u, _, a
        A[1:2, 1:2] = PETSc.with_local_array!(u -> ijacobian(u, a), u; write = false)
        PETSc.assemble!(A)
    end
    return nothing
end

toreal(v) = v isa Real ? Float64(v) : parse(Float64, v)

"""
    solve_ex51(; form = "rhs", dt = 0.25, opts...)

Integrate to t = 1 with constant steps `dt`, with the ODE in the `form` "rhs" or "implicit".
`opts` are PETSc TS options; values may be strings, as on the command line.
Returns `(; error, steps, type)`, where `error` is the 2-norm of the error at t = 1.
"""
function solve_ex51(; form = "rhs", dt = 0.25, opts...)
    form in ("rhs", "implicit") || throw(ArgumentError("form is rhs or implicit, got $form"))
    # TSIRK's stage matrix (KAIJ) has no ILU, the default preconditioner
    pc = form == "implicit" ? (; pc_type = "none") : (;)
    # The last step is cut to land on t = 1, where the error is measured
    ts = PETSc.TS(petsclib, MPI.COMM_SELF;
        exact_final_time = LibPETSc.TS_EXACTFINALTIME_MATCHSTEP, pc..., opts...)
    u = PETSc.PetscVec(petsclib, [0.0, 1.0])
    J = PETSc.PetscMat(petsclib, 2, 2, petsclib.PetscInt(2))
    form == "rhs" ? set_rhs_form!(ts) : set_implicit_form!(ts, J)

    # Constant steps, as in ex51.c
    PETSc.set_adapt_type!(ts, :none)
    PETSc.set_max_time!(ts, 1.0)
    PETSc.set_timestep!(ts, toreal(dt))
    PETSc.solve!(u, ts)

    result = (; error = hypot((u[:] .- exact(1.0))...), steps = PETSc.step_number(ts),
        type = PETSc.type_name(ts))
    foreach(PETSc.destroy!, (J, u, ts))
    return result
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # The default -order 3 is that of the default scheme, ra34pw2
    expected = toreal(get(db, :order, 3))
    dt = toreal(get(db, :dt, 0.25))
    form = get(db, :form, "rhs")
    e₁ = solve_ex51(; opts..., form, dt)
    e₂ = solve_ex51(; opts..., form, dt = dt / 2)
    observed = log2(e₁.error / e₂.error)
    @printf("TS %s: error %.3e at dt = %g, %.3e at dt/2, order %.2f (expected %g)\n",
        e₁.type, e₁.error, dt, e₂.error, observed, expected)
    # At coarse dt the higher-order error terms can push the observed order above p
    observed > expected - 0.2 || error("observed order $observed, expected at least $expected")
    PETSc.finalize(petsclib)
end
