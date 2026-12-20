# TS

TS (time stepping) integrates ordinary differential equations and differential-algebraic equations in time, with explicit, implicit and IMEX methods.

This page covers the high-level interface. It builds the C callbacks for you, keeps your Julia callbacks alive as long as the stepper, and frees the stepper on a communicator of size 1. The [low-level TS bindings](../lowlevel/ts.md) have their own page.

## Overview

A problem is given to TS in one of two forms, or in both at once:

- **Explicit**, ``du/dt = G(t, u)``, through [`PETSc.set_rhs_function!`](@ref) and optionally [`PETSc.set_rhs_jacobian!`](@ref).
- **Implicit**, ``F(t, u, du/dt) = 0``, through [`PETSc.set_ifunction!`](@ref) and [`PETSc.set_ijacobian!`](@ref). This form also covers a DAE and a problem with a mass matrix.

Setting both is how an IMEX method splits a problem into the stiff part it treats implicitly and the rest it treats explicitly.

## Creating a stepper

```julia
ts = PETSc.TS(petsclib, MPI.COMM_WORLD)

# or with options
ts = PETSc.TS(petsclib, MPI.COMM_WORLD;
    ts_type = "bdf",
    ts_adapt_type = "basic",
)
```

The options are applied once, at the first `setup!`, `solve!` or `step!`, so a DM and callbacks attached after the constructor are in place when PETSc reads them. Until then the stepper has no type, and [`PETSc.type_name`](@ref) returns `nothing`. `options_at = :each_solve` applies them again at every `solve!`, and `:construction` applies them in the constructor (see [When the options apply](@ref) on the KSP page).

On a communicator of size 1 the garbage collector calls [`PETSc.destroy!`](@ref). On a larger one, call it yourself: `destroy!` is collective, and garbage collection does not run on all ranks at the same time.

## An explicit problem

Solving ``du/dt = -u`` from ``u(0) = 1``:

```julia
ts = PETSc.TS(petsclib, MPI.COMM_SELF)
PETSc.set_type!(ts, :rk)

u = PETSc.PetscVec(petsclib, 1)
u[1] = 1.0
PETSc.assemble!(u)

PETSc.set_rhs_function!(ts) do F, ts, t, u
    PETSc.with_local_array!((u, F); read = (true, false), write = (false, true)) do ua, Fa
        Fa[1] = -ua[1]
    end
end

PETSc.set_time!(ts, 0.0)
PETSc.set_timestep!(ts, 0.01)
PETSc.set_max_time!(ts, 1.0)

PETSc.solve!(u, ts)
```

The callback comes first in the argument list, so `do` block syntax works. A named function goes in the same place: `set_rhs_function!(f!, ts)`.

## An implicit problem

The same equation written as ``F(t, u, u_t) = u_t + u = 0``, stepped with backward Euler. The Jacobian asked for is ``\partial F/\partial u + \sigma\, \partial F/\partial u_t``, where PETSc supplies the shift ``\sigma``:

```julia
ts = PETSc.TS(petsclib, MPI.COMM_SELF)
PETSc.set_type!(ts, :beuler)

J = PETSc.PetscMat(petsclib, 1, 1, petsclib.PetscInt(1))

PETSc.set_ifunction!(ts) do F, ts, t, u, u_t
    PETSc.with_local_array!(
        (u, u_t, F);
        read = (true, true, false),
        write = (false, false, true),
    ) do ua, uta, Fa
        Fa[1] = uta[1] + ua[1]
    end
end

PETSc.set_ijacobian!(ts, J) do A, P, ts, t, u, u_t, shift
    A[1, 1] = shift + 1
    PETSc.assemble!(A)
end
```

A Jacobian callback always gets both the Jacobian `A` and the preconditioning matrix `P`. They are the same matrix unless you passed two; test `A.ptr == P.ptr` before filling `P` so it isn't filled twice.

## Callback signatures

| Setter | Callback |
| --- | --- |
| [`PETSc.set_rhs_function!`](@ref) | `f!(F, ts, t, u)` |
| [`PETSc.set_rhs_jacobian!`](@ref) | `updateJ!(A, P, ts, t, u)` |
| [`PETSc.set_ifunction!`](@ref) | `f!(F, ts, t, u, u_t)` |
| [`PETSc.set_ijacobian!`](@ref) | `updateJ!(A, P, ts, t, u, u_t, shift)` |
| [`PETSc.set_monitor!`](@ref) | `f(ts, step, t, u)` |
| [`PETSc.set_pre_step!`](@ref) | `f!(ts)` |
| [`PETSc.set_post_step!`](@ref) | `f!(ts)` |

A callback's return value is ignored; it reports a failure by throwing.

An exception thrown in a callback does not propagate through PETSc's C code. PETSc is told the callback failed and returns, and [`PETSc.solve!`](@ref) or [`PETSc.step!`](@ref) then rethrows the original exception.

### Precompilation

Each setter builds its C function pointer when it is called, so precompilation does not affect the setters on this page.

The low-level examples build the pointer themselves with `@cfunction`, and that pointer is valid only in the Julia session that evaluated it. This line at the top level of a package:

```julia
const MY_RHS_PTR = @cfunction(my_rhs!, PetscErrorCode, (CTS, PetscReal, CVec, CVec, Ptr{Cvoid}))
```

stores a pointer during precompilation and hands PETSc an invalid one in every later session. A script such as `examples/ts/ex16.jl` is evaluated again on each run, so it can use this form. In a package, build the pointer inside the function that registers it, or assign it in `__init__`.

## Passing your own data

A callback can be a closure that captures your data:

```julia
params = (; viscosity = 1e-3)

PETSc.set_rhs_function!(ts) do F, ts, t, u
    # params.viscosity is available here
end
```

`ts` holds the closure, so the captured data stays alive as long as `ts`.

## Watching a solve

```julia
using Printf
PETSc.set_monitor!(ts) do ts, step, t, u
    @printf("step %3d  t = %.4f\n", step, t)
end
```

The monitor runs once before the first step and once after each accepted one. It does not replace the monitors PETSc installs from the options database, such as `-ts_monitor`.

## Long runs

A monitor only observes. To change the run between steps, for example to update a history variable once a step is accepted, use a post-step hook; a pre-step hook runs before each step is attempted:

```julia
PETSc.set_post_step!(ts) do ts
    u = PETSc.solution(ts)       # the accepted solution, which may be changed here
    # ...
end
```

Both run inside [`PETSc.solve!`](@ref); [`PETSc.step!`](@ref) does not call them.

What stops a run early, and how:

```julia
PETSc.set_max_snes_failures!(ts, 5)       # failed nonlinear solves over the run (default 1)
PETSc.set_max_step_rejections!(ts, 20)    # rejected attempts at one step (default 10)
PETSc.set_error_if_step_fails!(ts, false) # with solve!(…; check = false), return instead of throwing
```

`LibPETSc.PETSC_UNLIMITED` removes either limit. A domain error reported with [`PETSc.set_function_domain_error!`](@ref) rejects the step rather than counting as a failed solve.

To continue from a checkpoint, set the clock and the step count before solving:

```julia
PETSc.set_time!(ts, t_checkpoint)
PETSc.set_step_number!(ts, step_checkpoint)
```

For a DAE, [`PETSc.set_equation_type!`](@ref) tells the integrator the form of the equations, for example `LibPETSc.TS_EQ_DAE_IMPLICIT_INDEX1`.

## Solving, and reading the result

```julia
PETSc.solve!(u, ts)          # integrate, starting from u
PETSc.solve!(ts)             # or from the vector already set on ts

PETSc.converged_reason(ts)   # why it stopped
PETSc.solve_time(ts)         # the time reached
PETSc.prev_time(ts)          # the time at the start of the last step
PETSc.step_number(ts)        # steps taken
PETSc.snes_iterations(ts)    # nonlinear iterations, summed over the steps
```

A run that stops early throws a [`PETSc.ConvergenceError`](@ref). With `check = false`, `solve!` returns normally and `converged_reason` says why the run stopped, except that a failed step still throws a `PetscError` while [`PETSc.set_error_if_step_fails!`](@ref) is on, which is PETSc's default.

By default the last step is shortened to land on the time set with [`PETSc.set_max_time!`](@ref). PETSc's own default, `TS_EXACTFINALTIME_UNSPECIFIED`, can integrate past that time without reporting it. To choose another behavior, pass `exact_final_time` to the constructor or call [`PETSc.set_exact_final_time!`](@ref).

For finer control, [`PETSc.step!`](@ref) takes a single step and [`PETSc.interpolate!`](@ref) samples the solution inside the step just taken.

## Cleaning up

```julia
PETSc.destroy!(ts)
```

It can be called more than once, and does nothing on a handle left over from an earlier `initialize`/`finalize` cycle.

## Functions

```@autodocs
Modules = [PETSc]
Pages   = ["ts/ts.jl", "ts/callbacks.jl"]
```
