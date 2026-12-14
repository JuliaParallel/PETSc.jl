# Utilities

Functions for initialization, object lifetime, solver errors, the options database and object information.

## Initialization

These functions start and stop PETSc, initializing MPI if needed.

```@autodocs
Modules = [PETSc]
Pages   = ["core/init.jl", "core/library.jl"]
```

## Handle types

Every PETSc object is held by a handle type with an abstract supertype, such as `PetscVec <: AbstractPetscVec`. Annotate with the abstract type to accept any handle of that kind. The handles below have no high-level layer of their own, apart from `destroy!`.

```@autodocs
Modules = [PETSc]
Pages   = ["core/handles.jl", "vec/is.jl", "vec/ao.jl", "vec/pf.jl", "tao/tao.jl"]
```

## Destroying objects together

On more than one process nothing frees a PETSc object but `destroy!`, called on every rank in the same order. `with_destroy` does that for every object registered with `track!` when its block ends.

```@autodocs
Modules = [PETSc]
Pages   = ["core/with_destroy.jl"]
```

## Solve errors

`solve!` and `step!` throw a `ConvergenceError` when the solver stops without converging, unless `check = false`.

```@autodocs
Modules = [PETSc]
Pages   = ["core/convergence.jl"]
```

## Options

PETSc configures solvers and other objects at runtime from its options database. These functions read and set it.

```@autodocs
Modules = [PETSc]
Pages   = ["sys/options.jl"]
```

## System Utilities

```@autodocs
Modules = [PETSc]
Pages   = ["sys/object.jl"]
```

## Code Auditing

`scripts/audit.jl` in the PETSc.jl repository lists the PETSc objects a file creates and never destroys. It only parses the file, so it runs without PETSc:

```
julia scripts/audit.jl path/to/your/file.jl
```

It does not follow control flow or aliasing, so read its report as a list of places to check.
