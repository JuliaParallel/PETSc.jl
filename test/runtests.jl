using Test
using MPI: MPI, mpiexec
using PETSc, Pkg

# Make sure that all dependencies are installed also on a clean system
Pkg.instantiate()

# When set_library! has been used, PETSc_jll is not loaded. Only import
# JLL-specific symbols when using the default binaries.
const USING_CUSTOM_LIB = PETSc.library_info().source !== :jll

import MPIPreferences  # always import to ensure local MPI API is configured

if USING_CUSTOM_LIB
    @info "Testing PETSc.jl with custom library" path=PETSc.petsclibs[1].petsc_library MPIPreferences.binary MPIPreferences.abi
else
    using PETSc_jll
    @info "Testing PETSc.jl with" MPIPreferences.binary MPIPreferences.abi PETSc_jll.host_platform
end

include("testutils.jl")     # helpers the test files share; each includes it when run alone

# The test groups, one folder each, in the order they run. `Pkg.test(test_args = ["dm"])`
# runs only the named groups; without arguments every group runs. A name with a leading
# `-` leaves that group out: `["-examples"]` runs every group but `examples`.
const GROUPS = ("core", "vecmat", "solvers", "dm", "lowlevel", "regression", "examples", "mpi")
const NAMES = [startswith(arg, "-") ? arg[2:end] : arg for arg in ARGS]
for name in NAMES
    name in GROUPS || error("unknown test group \"$name\"; the groups are $(join(GROUPS, ", "))")
end
const INCLUDED = [arg for arg in ARGS if !startswith(arg, "-")]
const EXCLUDED = [arg[2:end] for arg in ARGS if startswith(arg, "-")]
const SELECTED = Tuple(filter(group -> !(group in EXCLUDED), isempty(INCLUDED) ? collect(GROUPS) : INCLUDED))
selected(group) = group in SELECTED

# Runs `file` in a Julia process of its own, on `nranks` MPI ranks if given
# A run that takes longer than `timeout` seconds is killed and counts as a failure, so a
# hang (ranks waiting on each other in a collective call) fails the test instead of
# holding the job until CI gives up.
function run_separately(file; nranks = nothing, timeout = 1800)
    julia = `$(Base.julia_cmd()) --project=. $(joinpath(@__DIR__, file))`
    cmd = isnothing(nranks) ? julia : `$(mpiexec()) -n $nranks $julia`
    process = run(pipeline(cmd, stderr = stderr); wait = false)
    if timedwait(() -> !process_running(process), timeout) !== :ok
        @error "timed out after $timeout s, killing it" file
        kill(process)
        return false
    end
    return success(process)
end

if selected("core")
    include("core/init.jl")             # must run first: it checks a library never initialized
    include("core/blas_threads.jl")     # -blas_num_threads sizes the BLAS pool PETSc runs in
    include("core/lib.jl")
    include("core/options.jl")
    include("core/bang_returns.jl")     # ! functions return the object they mutate
    include("core/audit.jl")            # leak auditor
    include("core/errors.jl")           # argument validation
    include("core/smoke.jl")            # Vec, Mat and KSP end to end
    include("core/coexist.jl")          # Float32 and ComplexF64 libraries side by side
    include("core/petscbool.jl")        # PetscBool is one byte (PETSc >= 3.24)
    include("core/destroy.jl")          # destroy! guards: stale cycle, double destroy
    include("core/exception_safety.jl") # a throw mid-checkout or mid-constructor hands back what it took
    include("core/finalizer_queue.jl")  # the GC finalizer queues; a PETSc.jl call destroys
    include("core/handles.jl")          # destroy! on IS, AO, PF, Tao; ISColoringGetIS ownership
    include("core/handle_arrays.jl")    # C arrays of handles go back to their release function
    include("core/lifetimes.jl")        # arrays a Vec or Mat wraps live as long as it does
    include("core/with_destroy.jl")      # with_destroy destroys what it tracks, also after an exception
    include("core/performance.jl")      # allocations per call, flat in the problem size
    include("core/api_surface.jl")      # scripts/api_surface.jl --check: the register covers the surface
    @testset "method ambiguities do not grow" begin
        # all in the high-level layer; regenerate or rename without adding new ones
        @test length(detect_ambiguities(PETSc; recursive = true)) <= 6
    end
end

if selected("vecmat")
    include("vecmat/vec.jl")
    include("vecmat/mat.jl")
    include("vecmat/mat_vec_methods.jl")  # copyto!, fill!, zero_rows!, set_option!, diagonal!, isassembled
    include("vecmat/matshell.jl")
    include("vecmat/index_checks.jl")    # length checks and conversions in setindex! and mul!
    include("vecmat/linear_algebra.jl")  # copy, dot, axpy!, +, -, * on Vecs and Mats
    include("vecmat/vec_base.jl")        # AbstractVector contract: ==, hash, reductions, collect
    include("vecmat/mat_base.jl")        # AbstractMatrix contract: ==, equal, isapprox, collect, sum
    include("vecmat/mat_coo.jl")         # COO assembly of a matrix from a DM
end

if selected("solvers")
    include("solvers/ksp.jl")
    include("solvers/pc.jl")              # high-level PC
    include("solvers/snes.jl")
    include("solvers/callback_contract.jl")  # callback return value ignored; PetscReal norms in a convergence test
    include("solvers/solver_api.jl")      # KSP/SNES/TS/PC readers, operators, prefixes, set_from_options!
    include("solvers/convergence.jl")     # ConvergenceError, solve!(…; check), the divergence warning
    include("solvers/options_timing.jl")  # options_at: when constructor options apply; with_options
    include("solvers/ts.jl")              # high-level TS interface
    include("solvers/ts_long_runs.jl")    # equation type, step number, pre/post-step hooks, failure limits
    include("solvers/ts_scenarios.jl")    # ex16 equivalence and a damping sweep
end

if selected("dm")
    include("dm/dmda.jl")
    include("dm/dmstag.jl")
    include("dm/dmstag_serial.jl")
    include("dm/dmstag_stencils.jl")      # DMStag locations by axis, stencils, stencil assembly
    include("dm/dmstag_halos.jl")         # local_to_local!, with_product_coordinates, preallocate only
    include("dm/dmstag_views.jl")         # with_field_views!: types, allocations, hand-back
    include("dm/dmplex.jl")
    include("dm/dmnetwork.jl")
    include("dm/dmshell.jl")
    include("dm/dmproduct.jl")
    include("dm/dm_dimension.jl")         # dimension-correct DM returns: shape, inference, allocations
end

if selected("lowlevel")
    include("lowlevel/readers.jl")             # LibPETSc readers return plain values
    include("lowlevel/string_arrays.jl")       # char *** out-parameters return Vector{String}
    include("lowlevel/wrapper_signatures.jl")  # wrapper arguments take the abstract types
    include("lowlevel/array_arguments.jl")     # pointer arguments PETSc treats as arrays
    include("lowlevel/wrapper_quality.jl")     # every generated method infers a concrete return type; no allocations
    include("lowlevel/wrapper_leaks.jl")       # repeated create/destroy and Get/Restore pairs do not grow memory
    include("lowlevel/viewer.jl")
    include("lowlevel/ts.jl")
    include("lowlevel/is.jl")
    include("lowlevel/petscsection.jl")
    include("lowlevel/petscsf.jl")             # graph and communication functions
    include("lowlevel/tao.jl")
end

if selected("regression")
    include("regression/ts_ex51.jl")           # ex51 orders, explicit and Gauss
    include("regression/ts_ex16.jl")           # the van der Pol IMEX example
end

if selected("examples")
    include("examples/manual_is.jl")      # the IS examples in the manual
    # The lmvm Tao types work only in the first PETSc cycle of a process (see
    # _reset_stale_register_flags in src/core/init.jl), so the Tao manual examples run in a fresh one
    @testset "Tao manual examples, fresh process" begin
        @test run_separately("examples/manual_tao.jl")
    end
    include("examples/manual_ts.jl")      # the TS examples in the manual
    include("examples/manual_viewer.jl")  # the PetscViewer examples in the manual

    include("examples/examples.jl")       # every script in examples/
    include("examples/dmplex.jl")         # the DMPlex examples with their physics and solver options
    include("examples/dmstag.jl")         # dmstag_stokes: convergence order, direct solve, iteration counts
    include("examples/mpi_examples.jl")   # the examples marked `# INCLUDE IN MPI TEST`
end

# Last, so that no MPI run happens inside another
if selected("mpi")
    @testset "MPI Tests" begin
        for file in ("mpi/vec.jl", "mpi/mat.jl", "vecmat/linear_algebra.jl", "vecmat/vec_base.jl", "vecmat/mat_base.jl", "vecmat/mat_coo.jl", "solvers/ksp.jl", "dm/dmstag.jl",
                     "mpi/dmstag_halos.jl", "mpi/blas_threads.jl", "mpi/star_fd_coloring.jl",
                     "core/with_destroy.jl", "mpi/ts.jl")
            @test run_separately(file; nranks = 4)
        end
    end
end
