# ex45.jl with repetitions: the whole solve (grid, operators, multigrid setup, solve) runs
# -nrep times in one process, and each repetition solves -nsolve times with the same
# operators. Repetitions after the first carry no start-up cost (process launch, MPI_Init,
# Julia's compilation), so their spread measures the run-to-run noise of the solver.
# The same problem, timers and output as ex45_rep.c.
# Usage: julia --project=ENV ex45_rep.jl -Nx 129 -Ny 129 -Nz 129 -nrep 20 -nsolve 1 [PETSc options]
using Libdl
include(joinpath(@__DIR__, "..", "..", "examples", "dmda", "ex45.jl"))

const petsc_handle = first(PETSc.ensure_library_handle(petsclib))

"""
    Reference(its, L2)

Iteration count and L2 error of the first solve, which every later solve must match
(-1 until the first solve has run).
"""
mutable struct Reference
    its::Int
    L2::Float64
end

"""
    sync_device()

Wait until the work PETSc queued on the GPU has finished; does nothing on the CPU. Calls
libpetsc directly: the wrapper of `PetscDeviceContextGetCurrentContext` does not return the
context.
"""
function sync_device()
    sym(name) = Libdl.dlsym(PETSc.library_ptr(petsc_handle), name)
    dctx = Ref{Ptr{Cvoid}}(C_NULL)
    ccall(sym(:PetscDeviceContextGetCurrentContext), Cint, (Ptr{Ptr{Cvoid}},), dctx) == 0 ||
        error("PetscDeviceContextGetCurrentContext failed")
    ccall(sym(:PetscDeviceContextSynchronize), Cint, (Ptr{Cvoid},), dctx[]) == 0 ||
        error("PetscDeviceContextSynchronize failed")
    return nothing
end

"""
    tic()

Start of a timed section, entered by every rank together: the start time [ns].
"""
tic() = (MPI.Barrier(MPI.COMM_WORLD); time_ns())

"""
    toc(t0)

End of a timed section started at `t0`: the slowest rank's time [s], after the GPU finished.
"""
toc(t0) = (sync_device(); MPI.Allreduce((time_ns() - t0) / 1e9, max, MPI.COMM_WORLD))

"""
    repetition(rep, nsolve, grid, opts, ref)

One repetition: create the grid, the KSP and the right-hand side, set up the multigrid
preconditioner, solve `nsolve` times from x = 0, destroy everything. Prints one line per
timing on rank 0. `ref` holds the iteration count and L2 error of the first solve; every
later solve must match them.
"""
function repetition(rep, nsolve, grid, opts, ref)
    comm = MPI.COMM_WORLD
    root = MPI.Comm_rank(comm) == 0

    t0 = tic()
    da = PETSc.DMDA(
        petsclib, comm, ntuple(_ -> PETSc.DM_BOUNDARY_NONE, 3), grid, 1;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...,
    )
    # The CSR call below sets every entry, so the DM only preallocates the matrix
    PETSc.set_matrix_preallocate_only!(da, true)
    ksp = PETSc.KSP(da; opts...)
    PETSc.set_compute_operators!(ksp) do _, jac, ksp
        rowptr, cols, vals = laplacian_csr(PETSc.dm(ksp))
        LibPETSc.MatSeqAIJSetPreallocationCSR(petsclib, jac, rowptr, cols, vals)
        LibPETSc.MatMPIAIJSetPreallocationCSR(petsclib, jac, rowptr, cols, vals)
        return 0
    end
    V = prod(1 ./ (PETSc.info(da).global_size .- 1))
    b = fill_grid!(PETSc.global_vec(da), da, (x, y, z, bnd) -> rhs(x, y, z, bnd, V))
    u = PETSc.global_vec(da)
    t_create = toc(t0)

    t0 = tic()
    PETSc.setup!(ksp)
    t_setup = toc(t0)
    root && @printf("rep %d create %.6f setup %.6f\n", rep, t_create, t_setup)

    for s in 1:nsolve
        t0 = tic()
        PETSc.solve!(u, ksp, b)          # the initial guess is zero
        t_solve = toc(t0)
        its = LibPETSc.KSPGetIterationNumber(petsclib, ksp)
        root && @printf("rep %d solve %d %.6f its %d\n", rep, s, t_solve, its)
        ref.its < 0 && (ref.its = its)
        its == ref.its || error("repetition $rep, solve $s: $its iterations, the first solve took $(ref.its)")
    end

    # err = u_exact − u; ‖err‖₂ √V approximates the L² norm on the cube
    err = fill_grid!(PETSc.global_vec(da), da, (x, y, z, _) -> u_exact(x, y, z))
    axpy!(-1, u, err)
    L2 = sqrt(V) * norm(err, 2)
    ref.L2 < 0 && (ref.L2 = L2)
    root && @printf("rep %d L2 error: %.15e rel diff %.3e\n", rep, L2, abs(L2 - ref.L2) / ref.L2)
    # Parallel runs are not bitwise reproducible (the order of some sums changes between
    # repetitions), so L2 is compared with a tolerance; a wrong solve shows in the iterations
    abs(L2 - ref.L2) <= 1e-8 * ref.L2 || error("repetition $rep: L2 error $L2, the first repetition gave $(ref.L2)")

    foreach(PETSc.destroy!, (err, u, b, ksp, da))
    return nothing
end

opts = PETSc.parse_options(ARGS)
N = get(opts, :N, 7)
grid = toint.((get(opts, :Nx, N), get(opts, :Ny, N), get(opts, :Nz, N)))
nrep, nsolve = toint(get(opts, :nrep, 1)), toint(get(opts, :nsolve, 1))
(nrep >= 1 && nsolve >= 1) || error("-nrep and -nsolve must be at least 1, got $nrep and $nsolve")
# All command-line options go to the DMDA and KSP, as in solve_ex45; PETSc then counts -nrep
# and -nsolve as used
solver_opts = (; opts..., gpu_options...)
ref = Reference(-1, -1.0)

MPI.Comm_rank(MPI.COMM_WORLD) == 0 &&
    @printf("Fine grid resolution: %d × %d × %d, %d repetitions of %d solves\n", grid..., nrep, nsolve)
for rep in 1:nrep
    repetition(rep, nsolve, grid, solver_opts, ref)
end
if MPI.Comm_rank(MPI.COMM_WORLD) == 0
    @printf("Outer KSP iterations: %d\nL2 error: %e\n", ref.its, ref.L2)
    flush(stdout)
end
PETSc.finalize(petsclib)
