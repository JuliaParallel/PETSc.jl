# PETSc.jl

[![CI](https://github.com/JuliaParallel/PETSc.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/JuliaParallel/PETSc.jl/actions/workflows/ci.yml)
[![version](https://juliahub.com/docs/General/PETSc/stable/version.svg)](https://juliahub.com/ui/Packages/General/PETSc)
[![doc stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliaparallel.github.io/PETSc.jl/stable/)
[![doc dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://juliaparallel.github.io/PETSc.jl/dev/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18274809.svg)](https://doi.org/10.5281/zenodo.18274809)
[![status](https://joss.theoj.org/papers/3cb8ae47296d4cb32ad2e77087b9d2f5/status.svg)](https://joss.theoj.org/papers/3cb8ae47296d4cb32ad2e77087b9d2f5)

> Coming from 0.4 or 0.5? 0.5 and 0.6 are breaking releases; see [Upgrading](https://juliaparallel.github.io/PETSc.jl/stable/guide/upgrading/) and the [release notes](CHANGELOG.md).

`PETSc.jl` provides an interface to the Portable, Extensible Toolkit for Scientific Computation ([PETSc](https://petsc.org)) library, allowing the combination of Julia features (such as automatic differentiation) with the PETSc's infrastructure, including linear, nonlinear, and optimization solvers, timesteppers, domain management (DM), and more, in a distributed-memory (MPI) environment. 

This package comprises two main components:

1. An automatically generated, low-level interface for large parts of the PETSc API (see `PETSc.LibPETSc`).
2. A curated, high-level, more Julianic interface for selected functionality.

The low-level interface covers nearly the entire PETSc API, but may be awkward to work with and likely requires previous experience with PETSc to use effectively. The high level interface is designed to be more familiar and convenient for Julia users, and allows, for example, to set matrix entries with `A[1,2] = 3.0`, rather than calling `LibPETSc.MatSetValues`. It, however, exposes only a small portion of the functionality of the underlying library. 

## Installation
This package can be added with the julia command:
```julia
julia>]add PETSc
```
The installation can be tested with
```julia
julia>]test PETSc
```

## PETSc binaries

By default, the package uses a pre-built binary of PETSc (see [PETSc_jll](https://github.com/JuliaBinaryWrappers/PETSc_jll.jl)) along with a default installation of `MPI.jl`, so you don't have to install it on your machine.

If you want to use the package with a custom PETSc build, use `set_library!` to configure it once — the path is stored persistently in `LocalPreferences.toml` and no environment variables are needed:

```julia
using PETSc
PETSc.set_library!("/path/to/custom/libpetsc.so"; PetscScalar=Float64, PetscInt=Int64)
# Restart Julia — PETSc_jll is not loaded and your library is used automatically.
```

To revert to the bundled binaries: `PETSc.unset_library!()`. To check the current configuration: `PETSc.library_info()`.

To get an overview of available precompiled libraries:
```julia
julia>using PETSc
julia>[PETSc.petsclibs...]
```

## Windows users
Since PETSc_jll 3.25.4 the Windows binaries are built with MPI (MicrosoftMPI), and the package and its test suite, including the MPI tests, run natively on Windows. One limitation of PETSc 3.25.x on Windows: `Tao` objects can only be created before the first `PETSc.finalize`, see `PETSc.tao_usable_after_reinitialize()`.

## Getting started
Solve a 1D Laplacian with conjugate gradients and a Jacobi preconditioner:

```julia
using PETSc
petsclib = PETSc.petsclibs[1]
PETSc.initialize(petsclib)

# 1D Laplacian, at most 3 nonzeros per row
n = 10
A = PETSc.PetscMat(petsclib, n, n, 3)
for i in 1:n
    A[i, i] = 2
    i > 1 && (A[i, i-1] = -1)
    i < n && (A[i, i+1] = -1)
end
PETSc.assemble!(A)

ksp = PETSc.KSP(A; ksp_type = "cg", pc_type = "jacobi", ksp_rtol = 1e-10)
x = ksp \ ones(n)

PETSc.destroy!(ksp)
PETSc.destroy!(A)
PETSc.finalize(petsclib)
```

Any PETSc command-line option can be passed as a keyword, as in `ksp_type = "cg"`.

For more, have a look at the [documentation](https://juliaparallel.github.io/PETSc.jl/stable/), at the [examples](./examples/) directory or at the tests in the [test](./test) directory. We do keep the tests up to date, so that is a good starting point. 

Note that we do not have tests in place for the whole library at this stage. The best supported parts are `DMDA`, `DMStag`, `DMPlex`, `KSP`, `SNES`, `Vec`, and `Mat`. Other DM types (DMForest, DMNetwork, DMSwarm) do not yet have a high-level interface; users will have to rely on the low-level `LibPETSc` interface for those.

## Citing
If you use PETSc.jl in your work, please cite it via the Zenodo DOI above; a BibTeX entry is in [CITATION.bib](CITATION.bib), and GitHub's "Cite this repository" button uses [CITATION.cff](CITATION.cff).

## Contributing and support
Bug reports and feature requests go to the [GitHub issue tracker](https://github.com/JuliaParallel/PETSc.jl/issues). Questions can be asked there or on the [Julia Discourse](https://discourse.julialang.org) under the "Numerics" category. Contributions are welcome; see the [Contributing](https://juliaparallel.github.io/PETSc.jl/stable/dev/contributing/) page of the documentation.
