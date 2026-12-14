# Contributing

Only part of PETSc has a high-level interface and tests, so there is plenty to do. You can help by:

- adding examples or tests,
- improving the documentation,
- reporting bugs,
- adding a high-level interface for a PETSc feature that lacks one,
- keeping the wrappers up to date with new PETSc releases,
- keeping the binaries in [PETSc_jll](https://github.com/JuliaBinaryWrappers/PETSc_jll.jl) up to date.

Contributions go in as pull requests.

## Reporting bugs and asking questions

Bug reports and feature requests go to the [GitHub issue tracker](https://github.com/JuliaParallel/PETSc.jl/issues). Ask questions there or on the [Julia Discourse](https://discourse.julialang.org) under "Numerics".

## Running the tests

The tests live in `test/`, one folder per group: `core` (initialization, handles, lifetimes, the API register), `vecmat`, `solvers`, `dm`, `lowlevel` (the generated `LibPETSc` wrappers), `examples` (the scripts in `examples/`, their results, and the manual's examples) and `mpi` (files run on 4 ranks). A new test file goes in its group's folder and is listed in that group's block in `test/runtests.jl`.

The whole suite takes about 15 minutes. To run only some groups:

```julia
using Pkg
Pkg.test("PETSc"; test_args = ["dm", "mpi"])
```

## Adding functionality

New high-level functions follow the [API conventions](conventions.md). The low-level `LibPETSc` layer is exempt: it keeps the PETSc C names.

The `LibPETSc` wrappers in `src/autowrapped/` are generated once per PETSc release; never edit them by hand. [Regenerating the wrappers](wrapping.md) explains the generator and where fixes go.

## Where the code lives

The high-level code in `src/` has one directory per PETSc family, as in PETSc's own `src/`, so a new object gets a new file. Three rules place the code:

- One file per PETSc class (`vec/is.jl`, `mat/shell.jl`), plus one file per concern that several classes share (`vec/local_arrays.jl` for local-array checkout, used by every DM).
- A function lives with the PETSc class whose C functions it calls: `project_function!(x, dm, …)` calls `DMProjectFunction`, so it is in `dm/fields.jl`, even though its first argument is a Vec.
- `src/PETSc.jl` includes the files in dependency order and imports the `LibPETSc` names they extend, so no file depends on another file's imports.

| Directory | Contents |
|---|---|
| `core/` | initialization, library selection, handle ownership, callbacks, solve checks, `with_destroy` |
| `sys/` | `PetscObject` (`comm`, names), the options database, viewers (VTK output) |
| `vec/` | `PetscVec` with its array interface, local arrays, ghost updates and linear algebra; `IS`, `AO`, `PF` |
| `mat/` | `PetscMat` with indexing, assembly and linear algebra; `MatShell`, `MatNullSpace` |
| `dm/` | the DM interface and the `DMDA`, `DMStag` and `DMPlex` types (`dm.jl`), fields and boundary conditions on a DM (`fields.jl`), labels, `da.jl`, `stag/`, `plex/` |
| `dm/dt/` | the discretization objects, as in PETSc's `src/dm/dt`: `PetscDS`, `PetscFE` and the pointwise-function macros |
| `ksp/`, `snes/`, `ts/`, `tao/` | the solvers; `ksp/` also holds `PC` |

`src/autowrapped/` is generated, and `public_names.jl` is generated from `scripts/renames.jl`. The docs pages list their files in `Pages = [...]`, so a new file also goes into its page's list.
