---
title: 'PETSc.jl: A Julia interface for the Portable, Extensible Toolkit for Scientific Computation'
tags:
  - Julia
  - PETSc
  - partial differential equations
  - parallel computing
  - MPI
  - GPU
  - nonlinear solvers
authors:
  - name: Boris J. P. Kaus
    orcid: 0000-0002-0247-8660
    corresponding: true
    affiliation: "1, 2"
  - name: Filippo Ferrazzini
    orcid: 0009-0006-8207-2498
    affiliation: 1
  - name: Viral B. Shah
    orcid: 0000-0001-9602-4012
    affiliation: 3
  - name: Jeremy E. Kozdon
    orcid: 0000-0002-2493-4292
    affiliation: 5
  - name: Valentin Churavy
    orcid: 0000-0002-9033-165X
    affiliation: 6
  - name: Hendrik Ranocha
    orcid: 0000-0002-3456-2277
    affiliation: "1, 2"
  - name: Erik Schnetter
    orcid: 0000-0002-4518-9017
    affiliation: 4
  - name: Simon Byrne
    orcid: 0000-0001-8048-6810
    affiliation: 5
affiliations:
  - name: Johannes Gutenberg University Mainz, Germany
    index: 1
  - name: Mainz Institute of Multiscale Modeling (M³ODEL), Johannes Gutenberg University Mainz, Germany
    index: 2
  - name: JuliaHub, USA
    index: 3
  - name: Perimeter Institute, Canada
    index: 4
  - name: NVIDIA, USA
    index: 5
  - name: Saarland University, Germany
    index: 6
date: 6 November 2026
bibliography: paper.bib
---

# Summary

Many problems in science and engineering require solving partial differential equations for millions to billions of unknowns on parallel computers. PETSc, the Portable, Extensible Toolkit for Scientific Computation [@petsc-user-ref; @petsc-efficient], is one of the most widely used libraries for this. It provides distributed vectors and sparse matrices, linear and nonlinear solvers, preconditioners, time integrators and mesh management, is built on MPI and has growing GPU support. PETSc is written in C and used from C, C++, Fortran, or Python through petsc4py [@petsc4py].

PETSc.jl makes PETSc available from the Julia language [@julia]. It builds on [PETSc_jll](https://github.com/JuliaBinaryWrappers/PETSc_jll.jl), pre-built PETSc binaries that we maintain for all major operating systems, so that `pkg> add PETSc` gives a working parallel solver stack without compiling anything. Users write residuals, Jacobians and boundary conditions as ordinary Julia functions, and PETSc does the parallel linear algebra, solves and mesh handling. PETSc vectors and matrices behave like Julia arrays, and Julia's automatic differentiation [@forwarddiff; @enzyme; @enzymegpu] and GPU packages [@cudajl; @kernelabstractions] can be used inside user code. The same program runs on a laptop and, using `MPI`, on thousands of cores.

# Statement of need

Julia has a rich ecosystem for differential equations [@diffeq; @nonlinearsolve], but its native solvers were not designed for thousands of MPI ranks, and reimplementing the preconditioners, multigrid and mesh infrastructure which PETSc has accumulated over three decades would be a major effort. Conversely, PETSc users writing their physics in C or Fortran lose the productivity of a high-level language: residual functions are verbose, automatic differentiation of Jacobians requires external tools, and prototyping a new discretisation is slow. Porting compute kernels to the many GPU programming models adds further work.

We therefore developed PETSc.jl. We initially focussed on geodynamics, where codes such as LaMEM [@lamem], written in C, and Underworld3 [@underworld3], written in Python and C, use PETSc to solve nonlinear thermo-mechanical problems on up to tens of thousands of cores. Examples include Julia translations of PETSc's own tutorials: finite-difference examples on DMDA and staggered DMStag grids, and DMPlex finite-element examples with multigrid preconditioners.

# State of the field

Compared with petsc4py [@petsc4py], the established Python interface to PETSc, PETSc.jl's callbacks compile to native code, so residual evaluations at every grid node or quadrature point have no interpreter overhead and run natively on GPUs.

Within Julia, GridapPETSc, the PETSc backend of the Gridap finite-element framework [@gridap; @gridapdistributed], as well as PetscWrap and PetscCall, wrap the parts of PETSc they need, and all of them obtain the library from PETSc_jll. Earlier versions of PETSc.jl likewise wrapped a few hundred functions by hand, which fall behind each PETSc release and leave most of the API out of reach. Rather than start another package, we rewrote PETSc.jl around bindings generated for the complete API, and maintain PETSc_jll so that improvements benefit every Julia package using PETSc.

# Software design

**Low and high-level layers.** The low-level layer, `LibPETSc`, is generated for each PETSc release from the API description that PETSc's own `getAPI.py` produces for its Fortran bindings, and covers about 6300 functions of the PETSc 3.25 C API. The generated wrappers check error codes and throw a `PetscError` carrying PETSc's message, return output arguments as tuples instead of taking pointers, and reject a destroyed or null handle instead of crashing. A hand-written high-level layer covers the most used objects, `PetscVec`, `PetscMat`, `KSP`, `SNES`, `TS`, `DMDA`, `DMStag` and `DMPlex`, with Julia semantics: a PETSc vector is an `AbstractVector`, entries are set with `A[i, j] = v`, and a linear system is solved with `ksp \ b`. Generation keeps the whole API reachable and turns a new PETSc release into a script run.

**Pre-built binaries.** Configuring and compiling PETSc with its external packages is often the hardest step in using it. PETSc_jll is therefore cross-compiled with BinaryBuilder [@binarybuilder] for Linux, macOS and FreeBSD (x86-64 and ARM) and Windows (x86-64), with a CUDA build for Linux (x86-64 and ARM). Its eight variants, real or complex, single or double precision, with 32- or 64-bit indices, link against combinations of the direct solvers MUMPS, SuperLU_DIST and SuiteSparse, hypre, HDF5, and the mesh generators Triangle and TetGen. These binaries are not tied to Julia: each release is a tarball per platform and MPI library with PETSc's headers and libraries, and its dependencies are distributed the same way, so C, C++ or Fortran codes can use them too.

**Several libraries in one process.** PETSc is compiled for one scalar type and one integer width. PETSc.jl loads four variants side by side, real and complex in single and double precision, with the index width chosen by a preference, and carries the library in the type of every object. Dispatch thus selects the right C function at compile time, and a `Float32` and a `ComplexF64` solver can coexist.

**Object lifetime.** PETSc objects shared across MPI ranks must be destroyed collectively, in the same order on every rank, which Julia's garbage collector cannot guarantee. PETSc.jl therefore frees single-rank objects from a finalizer, deferred to the next PETSc.jl call that creates or destroys an object, or to `finalize`, so that no PETSc function runs on a garbage-collector thread, and requires an explicit `destroy!` for objects on multiple ranks.

**Callbacks and options.** Residual, Jacobian and monitor functions are Julia closures. For each callback type, PETSc.jl registers one fixed C function that retrieves the closure from PETSc's user context and calls it. A callback receives PETSc vectors as Julia arrays, can capture any state, may throw errors, and can use automatic differentiation tools such as [ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl) or [Enzyme](https://github.com/EnzymeAD/Enzyme.jl). PETSc options can be given as keywords, `KSP(A; ksp_type = "cg", pc_type = "gamg")`, through `PETSC_OPTIONS`, or on the command line via `PETSc.initialize(petsclib; options = ARGS)`, so solvers can be reconfigured from a batch script as in C.

**GPUs.** The CUDA build of PETSc is selected with `PETSc.set_library!(:cuda)`. `with_local_array!` passes a vector's local storage as a Julia array to a `do` block and hands it back to PETSc afterwards. With the CUDA.jl extension, the array is a `CuArray` when the vector lives on the device; the AMDGPU.jl extension does the same with a `ROCArray`, for a locally built PETSc with HIP support, as PETSc_jll has no HIP build yet. In both cases, a [KernelAbstractions](https://github.com/JuliaGPU/KernelAbstractions.jl) kernel [@kernelabstractions] can fill a PETSc vector in place, and PETSc's GPU solvers are used unchanged. This thus gives a simple way to write portable GPU software that runs on HPC systems.

**HPC.** PETSc_jll is built for MPICH, Open MPI, the new MPI ABI [@mpiabi] standardised in MPI 5.0 [@mpi50], and MPItrampoline [@mpitrampoline], and loads the build matching the MPI that MPI.jl [@mpijl] is configured for. Pointing MPI.jl at a cluster's vendor MPI, directly or through the MPI ABI or MPItrampoline, is therefore enough to run the same binaries on a supercomputer. A locally built PETSc is selected with one call and stored as a preference.

```{=latex}
\makeatletter\def\fps@figure{b}\makeatother\renewcommand{\bottomfraction}{0.8}
```

![Weak scaling of PETSc's ex45 tutorial (3D Poisson, CG preconditioned by geometric multigrid, relative tolerance $10^{-8}$) on CSCS Alps (GH200) with $705^3$ unknowns per node, comparing the native C program with PETSc.jl on a locally built PETSc and on the pre-built binaries. CPU runs use 64 MPI ranks per node, and GPU runs use one rank per GPU (4 per node). (a) Fastest time per solve, with CG iteration counts above. (b) Weak-scaling efficiency per CG iteration. The coarse grid is fixed up to 64 nodes but larger at 512 nodes, where it must span all ranks, which lowers the iteration count. (c) Time for create, setup and one solve on 1 and 512 nodes.\label{fig:scaling}](weak_scaling_ex45_daint.png){width=95%}

# Research impact statement

\autoref{fig:scaling} shows a weak-scaling study of PETSc's `ex45` tutorial, a 3D Poisson problem solved with conjugate gradients and geometric multigrid, on the GH200 nodes of the Alps supercomputer, from 1 to 512 nodes with $705^3$ grid points per node and $5633^3$ at the largest size. The same 220-line script runs on CPUs (32768 MPI ranks on 512 nodes) and on GPUs (one rank per GPU, 2048 GPUs on 512 nodes). The original C program and its Julia version, with the pre-built binaries or a locally built PETSc, give identical iteration counts and errors, and their solve times agree within a few percent at every size. The weak-scaling efficiency per iteration is 93 to 95% on 64 nodes and 74 to 78% on 512 nodes, for C and Julia alike. Solver creation and setup differ most: with a locally built PETSc, they take at most 6% longer than native C on the CPUs, and on the GPUs at most 9% longer up to 64 nodes and 15% on 512 nodes; with the pre-built binaries, up to 32% longer on the CPUs and 26% on the GPUs. However, setup is repeated only when the operator changes. Scripts, job files and data are in `scripts/hpc/daint`.

LinearSolve.jl and NonlinearSolve.jl [@nonlinearsolve] call PETSc.jl from package extensions, and SafePETSc builds on it. PETSc_jll is a dependency of the geodynamics code LaMEM [@lamem], GridapPETSc, PetscWrap and PetscCall. PETSc.jl has been used in a range of geodynamic applications [@kaus-egu22; @berlie-egu22; @kaus-juliacon26; @kaus-egu26].

# AI usage disclosure
Much of this package, including the generated wrappers, was written before we used AI tools. Since January 2026, we have used generative AI (Claude by Anthropic, through Claude Code) to refactor the generated wrappers, write code, tests, documentation and PETSc_jll build recipes, and draft this paper. All AI-assisted changes were reviewed by the authors and merged through pull requests that run the test suite, including the examples, on Linux, macOS and Windows, and against a PETSc built from source. The authors checked and edited the text of this paper and take responsibility for its content.

# Acknowledgements

PETSc.jl was started by Jared Crean and Viral Shah and rewritten by Jeremy Kozdon, Boris Kaus, Valentin Churavy and Simon Byrne with most recent contributions by Boris Kaus and Filippo Ferrazzini. Funding came from the European Research Council Consolidator Grant MAGMA (grant agreement 771143), the GPU4GEO and $\partial$GPU4GEO projects of the Platform for Advanced Scientific Computing (PASC), a Gutenberg Research Council Fellowship of the Johannes Gutenberg University Mainz, the DFG project MOSAIC, and the project DEGREE of the German Federal Ministry of Research, Technology and Space (BMFTR). This work was supported by a grant from the Swiss National Supercomputing Centre (CSCS) under project ID c44 on Alps. Research at Perimeter Institute is supported in part by the Government of Canada through the Department of Innovation, Science and Economic Development and by the Province of Ontario through the Ministry of Colleges and Universities.

# References
