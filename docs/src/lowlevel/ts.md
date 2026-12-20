# TS (Time Stepping) - Low-level Interface

<a id="ch_ts"></a>

TS integrates time-dependent problems: ordinary differential equations (ODEs), differential-algebraic equations (DAEs) and time-dependent partial differential equations (PDEs).

The high-level interface is on the [TS](../highlevel/ts.md) page.

## Overview

TS provides:
- **Explicit methods**: forward Euler, Runge-Kutta methods (RK2, RK3, RK4, etc.)
- **Implicit methods**: backward Euler, Crank-Nicolson, BDF methods
- **IMEX methods**: implicit-explicit schemes for problems with stiff and nonstiff parts
- **Adaptive time stepping** with error control
- **Other methods**: theta, Rosenbrock and SSP methods

A TS object runs the time loop, adapts the step size and detects events.

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a TS object
ts = LibPETSc.TSCreate(petsclib, LibPETSc.PETSC_COMM_SELF)

# Set the problem type (ODE or DAE)
LibPETSc.TSSetProblemType(petsclib, ts, LibPETSc.TS_NONLINEAR)

# Set the time stepping method (e.g., BDF, RK, Theta)
LibPETSc.TSSetType(petsclib, ts, "bdf")

# Set time span
LibPETSc.TSSetTime(petsclib, ts, 0.0)  # Initial time
LibPETSc.TSSetMaxTime(petsclib, ts, 1.0)  # Final time
LibPETSc.TSSetExactFinalTime(petsclib, ts, LibPETSc.TS_EXACTFINALTIME_STEPOVER)

# Set initial time step
LibPETSc.TSSetTimeStep(petsclib, ts, 0.01)

# Set the right-hand side function (for ODE: du/dt = f(t,u))
# LibPETSc.TSSetRHSFunction(petsclib, ts, nothing, rhs_function_ptr, C_NULL)

# Set options from command line/options database
LibPETSc.TSSetFromOptions(petsclib, ts)

# Set initial condition
# LibPETSc.TSSetSolution(petsclib, ts, initial_vec)

# Solve
# LibPETSc.TSSolve(petsclib, ts, solution_vec)

# Time at the end of the last solve
final_time = LibPETSc.TSGetSolveTime(petsclib, ts)

# Cleanup
LibPETSc.TSDestroy(petsclib, ts)

PETSc.finalize(petsclib)
```

## Common Workflow

1. **Create and configure TS**: `TSCreate`, `TSSetType`, `TSSetProblemType`
2. **Set time parameters**: `TSSetTime`, `TSSetMaxTime`, `TSSetTimeStep`, `TSSetMaxSteps`
3. **Define equations**: `TSSetRHSFunction`, `TSSetIFunction`, `TSSetIJacobian`
4. **Configure adaptivity**: `TSAdaptSetType`, `TSSetTolerances`
5. **Set initial condition**: `TSSetSolution`
6. **Solve**: `TSSolve`
7. **Retrieve solution**: `TSGetSolution`, `TSGetTime`, `TSGetStepNumber`

## Time Integration Schemes

Available through `TSSetType`:
- `TSEULER`: forward Euler
- `TSBEULER`: backward Euler
- `TSRK`: Runge-Kutta methods (various orders)
- `TSBDF`: backward differentiation formulas
- `TSTHETA`: theta method (includes backward Euler and Crank-Nicolson)
- `TSROSW`: Rosenbrock-W methods for stiff problems
- `TSARKIMEX`: additive Runge-Kutta IMEX methods
- `TSGLEE`: general linear methods with error estimation
- `TSALPHA`: generalized-α method (`TSALPHA2` for second-order systems)
- `TSSSP`: strong stability preserving methods

## Event Detection

TS can detect events (zero crossings of event functions) during the integration:
- `TSSetEventHandler` sets the event functions and what happens after an event
- An event can stop the integration or call a post-event function

## Adaptive Time Stepping

- `TSAdaptChoose` picks the next step size from the error estimate
- Adaptor types include `TSADAPTBASIC`, `TSADAPTNONE` and `TSADAPTDSP`
- `TSSetTolerances` sets the absolute and relative error tolerances

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/TS_wrappers.jl"]
Order   = [:function]
```

## TS Add-ons

The `TSAdapt`, `TSTrajectory`, `TSMonitor` and `TSGLLEAdapt` functions:

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/TSaddons_wrappers.jl"]
Order   = [:function]
```

## Hand-written overloads

Some `LibPETSc.TS*` methods are written by hand in `src/ts/ts.jl`. They accept `nothing` where PETSc takes `NULL` for an optional argument: the residual vector of `TSSetRHSFunction` and `TSSetIFunction`, the solution vector of `TSSolve`, and the optional tables of `TSARKIMEXRegister`. `TSMonitorSet` also has forms without the context and destroy arguments.

Their docstrings are written inside the `PETSc` module, so they are listed with the rest of `src/ts/ts.jl` on the [high-level TS page](../highlevel/ts.md).
