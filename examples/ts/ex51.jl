#=
  ex51.jl: order of accuracy of TS schemes on a small ODE with a known solution.
  Port of PETSc ts/tutorials/ex51.c.

    u₁′ = cos t,   u₂′ = sin u₂,   u(0) = (0, 1)
    u₁  = sin t,   u₂  = 2 atan(eᵗ tan ½)

  -form rhs (default) gives PETSc u′ = f(t, u) and uses the Rosenbrock scheme
  ra34pw2, order 3. -form implicit gives F(t, u, u′) = u′ − f(t, u) = 0 with its
  Jacobian, and uses s-stage Gauss (TSIRK, order 2s with -ts_irk_nstages s).
  TSIRK wants an AIJ Jacobian, so -snes_mf works but -snes_mf_operator doesn't,
  and from 3 stages on you need -snes_rtol 1e-14 -snes_atol 1e-14 to see 2s.

  The script integrates to t = 1 with dt and dt/2 and fails if the error drops
  by less than 2^p, p given by -order (3 by default).

  Usage (from the examples/ directory):
    julia --project ts/ex51.jl
    julia --project ts/ex51.jl -ts_type rk -ts_rk_type 5dp -order 5
    julia --project ts/ex51.jl -form implicit -ts_irk_nstages 2 -order 4
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc
using LinearAlgebra: norm

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

# ============================================================================
#   Physics
# ============================================================================
f(t, u)  = (cos(t), sin(u[2]))
exact(t) = [sin(t), 2atan(exp(t) * tan(0.5))]

# Shifted Jacobian a ∂F/∂u′ + ∂F/∂u of F = u′ − f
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
end

function set_implicit_form!(ts, J)
    PETSc.set_type!(ts, :irk)
    PETSc.set_ifunction!(ts) do F, _, t, u, u̇
        PETSc.with_local_array!((u, u̇, F); write = (false, false, true)) do u, u̇, F
            F .= u̇ .- f(t, u)
        end
    end
    PETSc.set_ijacobian!(ts, J) do A, _, _, _, u, _, a
        Ju = PETSc.with_local_array!(u -> ijacobian(u, a), u; write = false)
        A[1:2, 1:2] = Ju
        PETSc.assemble!(A)
    end
end

# Integrate to t = 1 with constant steps dt; `opts` are PETSc TS options.
# Returns the error norm at t = 1, the TS type and dt.
function solve_ex51(; form = get(db, :form, "rhs"), dt = get(db, :dt, 0.25), opts...)
    form in ("rhs", "implicit") || throw(ArgumentError("-form takes rhs or implicit, got $form"))

    # TSIRK's stage matrix (KAIJ) has no ILU, the default preconditioner
    pc  = form == "implicit" ? (; pc_type = "none") : (;)

    # MATCHSTEP cuts the last step to land on t = 1
    ts  = PETSc.TS(petsclib, MPI.COMM_SELF;
                   exact_final_time = LibPETSc.TS_EXACTFINALTIME_MATCHSTEP, pc..., opts...)
    u   = PETSc.PetscVec(petsclib, [0.0, 1.0])
    J   = PETSc.PetscMat(petsclib, 2, 2, petsclib.PetscInt(2))

    form == "rhs" ? set_rhs_form!(ts) : set_implicit_form!(ts, J)

    PETSc.set_adapt_type!(ts, :none)
    PETSc.set_max_time!(ts, 1.0)
    PETSc.set_timestep!(ts, dt)
    PETSc.solve!(u, ts)

    err  = norm(u[:] - exact(1.0))
    type = PETSc.type_name(ts)

    foreach(PETSc.destroy!, (J, u, ts))
    return (; error = err, type, dt)
end

if abspath(PROGRAM_FILE) == @__FILE__
    p   = get(db, :order, 3.0)
    e₁  = solve_ex51()
    e₂  = solve_ex51(; dt = e₁.dt / 2)
    observed = log2(e₁.error / e₂.error)

    @printf("TS %s: error %.3e at dt = %g, %.3e at dt/2, order %.2f (expected %g)\n",
            e₁.type, e₁.error, e₁.dt, e₂.error, observed, p)

    # At coarse dt the higher-order terms can push the observed order above p
    observed > p - 0.2 || error("observed order $observed, expected at least $p")

    PETSc.finalize(petsclib)
end
