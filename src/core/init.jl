"""
    PetscNotInitialized(petsclib)

Thrown when a PETSc object is built or used before its library is initialized.

Call [`initialize`](@ref) on the library first. Every PETSc call needs the
library up, so this is reported as its own type rather than as an
`ArgumentError`, which lets callers catch it specifically.
"""
struct PetscNotInitialized <: Exception
    petsclib::Any
end

function Base.showerror(io::IO, e::PetscNotInitialized)
    print(io, "PetscNotInitialized: the PETSc library ")
    # Name the library by its scalar and integer types rather than by printing
    # the whole handle, which carries an artifact path and drowns the message.
    try
        print(io, "(PetscScalar = ", scalartype(e.petsclib))
        print(io, ", PetscInt = ", inttype(e.petsclib), ") ")
    catch
        print(io, e.petsclib, " ")
    end
    return print(io, "is not initialized. Call PETSc.initialize(petsclib) first.")
end

"""
    check_initialized(petsclib)

Throw [`PetscNotInitialized`](@ref) unless `petsclib` is initialized.
"""
function check_initialized(petsclib)
    isinitialized(petsclib) || throw(PetscNotInitialized(petsclib))
    return nothing
end

"""
    isinitialized(petsclib)

Check if `petsclib` is initialized

# External Links
$(doc_external("Sys/PetscInitialized"))
"""
isinitialized(petsclib) = LibPETSc.PetscInitialized(petsclib)

const petsc_program_name = "petsc_julia"
const lib_handles = IdDict{Any, Tuple{Any, Bool}}()

"""
    initialize([petsclib]; log_view = false, options = String[])

Initialize the `petsclib`. If no `petsclib` is given, all `PETSc.petsclibs`
will be initialized.

Additionally:
 - This will initialize MPI if it has not already been initialized.
 - It will disable the PETSc signal handler (via
   $(petsc_link("Sys/PetscPopSignalHandler"))
 - Add an [`atexit`](https://docs.julialang.org/en/v1/base/base/#Base.atexit)
   hook to call [`PETSc.finalize`](@ref).

# Arguments
- `log_view::Bool = false`: Enable PETSc's `-log_view` performance logging.
  When enabled, PETSc will output performance statistics at finalization.
- `options::Vector{String} = String[]`: Additional PETSc command-line options,
  handed to `PetscInitialize` as its command line. They override the
  `PETSC_OPTIONS` environment variable.

# BLAS threads
PETSc's BLAS calls run in Julia's OpenBLAS thread pool, the one
`LinearAlgebra.BLAS.set_num_threads` sizes, for every library in `petsclibs`.
`-blas_num_threads n`, given in `options` or in `PETSC_OPTIONS`, sets that pool
to `n` threads.

Without that option, when several MPI ranks share a node, `initialize` sets the
pool to one thread. Each rank owns a pool, and its busy-waiting threads would
otherwise compete with the ranks for cores: a solve can run many times slower
with the right answer. The OpenMP pool of the libraries PETSc calls, such as
MUMPS, gets one thread too. A set `OPENBLAS_NUM_THREADS` or `OMP_NUM_THREADS`
leaves both pools as they are. Serial runs, and runs with one rank per node, are
unaffected. This changes Julia's process-wide BLAS setting, which `finalize`
does not restore. `initialize` sets the pool only once, so a later
`BLAS.set_num_threads(n)` takes effect as usual.

# Examples
```julia
# Basic initialization
PETSc.initialize(petsclib)

# Enable performance logging to stdout
PETSc.initialize(petsclib; log_view = true)

# Write log to a file. PETSc reads `:file:format`, so on Windows give a path
# without a drive letter, such as a relative one
PETSc.initialize(petsclib; log_view = true, options = [":logfile.txt"])

# Enable memory logging
PETSc.initialize(petsclib; log_view = true, options = [":logfile.txt", "-log_view_memory"])

# Pass custom PETSc options without logging
PETSc.initialize(petsclib; options = ["-malloc_debug", "-on_error_abort"])

# Start logging later, on a library initialized without `log_view`, and print it
LibPETSc.PetscLogDefaultBegin(petsclib)
# ... the code to measure ...
LibPETSc.PetscLogView(petsclib, LibPETSc.PetscViewerASCIIGetStdout(petsclib, MPI.COMM_WORLD))

# Four BLAS threads per rank, overriding the one-thread default for ranks sharing a node
PETSc.initialize(petsclib; options = ["-blas_num_threads", "4"])
```

# External Links
$(doc_external("Sys/PetscInitialize"))
"""
function initialize(; log_view::Bool = false, options = String[])
    map(petsclib -> initialize(petsclib; log_view, options), petsclibs)
    return nothing
end

function initialize(petsclib; log_view::Bool = false, options = String[])
    if !isinitialized(petsclib)
        ensure_mpi_initialized()
        petsclib.age += 1
        set_device_options(petsclib)
        LibPETSc.PetscInitialize(petsclib, build_petsc_options(log_view, options))
        post_initialize(petsclib)
    end
    return nothing
end

"""
    finalize(petsclib)
    finalize()

Finalize the `petsclib`, or every library in [`petsclibs`](@ref) when none is
given. A library that is not initialized is left alone.

# External Links
$(doc_external("Sys/PetscFinalize"))
"""
function finalize()
    map(finalize, petsclibs)
    return nothing
end

function finalize(petsclib)
    if isinitialized(petsclib)
        drain_destroy_queue!()
        petsclib.age += 1
        LibPETSc.PetscFinalize(petsclib)
        drop_object_states!(typeof(petsclib))
        empty!(options_stack(typeof(petsclib)))
    end
    return nothing
end

"""
    isfinalized(petsclib)

Check if `petsclib` is finalized

# External Links
$(doc_external("Sys/PetscFinalized"))
"""
isfinalized(petsclib) = LibPETSc.PetscFinalized(petsclib)

# The command line PETSc is initialized with: the options go in as arguments,
# not through `PETSC_OPTIONS`, which PETSc on Windows cannot see once set from
# Julia. An entry holding several words, such as "-ksp_type cg", is split.
# PETSc's signal handler conflicts with Julia's own, notably under multithreading.
function build_petsc_options(log_view::Bool, options)
    args = [petsc_program_name]
    log_view && push!(args, "-log_view")
    for opt in options
        append!(args, split(String(opt)))
    end
    push!(args, "-no_signal_handler")
    return args
end

# Functions the GPU extensions register. Each takes the library and returns
# `name => value` option pairs that make PETSc use the device the Julia GPU
# package has selected. PETSc otherwise picks a device per rank by itself, and
# the arrays it hands out then live on a device the Julia kernels do not run on.
const device_option_hooks = Function[]

# Set before `PetscInitialize`, which reads `PETSC_OPTIONS` and the command line
# afterwards: a device chosen there overrides these.
function set_device_options(petsclib)
    db = global_options(petsclib)
    for hook in device_option_hooks, (name, value) in hook(petsclib)
        LibPETSc.PetscOptionsSetValue(petsclib, db, name, value)
    end
    return nothing
end

"""
    has_symbol(petsclib, name::Symbol) -> Bool

Whether the PETSc library of `petsclib` exports the C function `name`. A function
that belongs to one device, such as `VecCreateSeqCUDA` or `VecCreateSeqHIP`, is
there only in a PETSc built for that device.
"""
function has_symbol(petsclib, name::Symbol)
    handle, _ = ensure_library_handle(petsclib)
    return Libdl.dlsym_e(library_ptr(handle), name) != C_NULL
end

function ensure_mpi_initialized()
    MPI.Initialized() || MPI.Init()
    return nothing
end

function post_initialize(petsclib)
    # disable signal handler
    LibPETSc.PetscPopSignalHandler(petsclib)
    _reset_stale_register_flags(petsclib)
    register_finalize_at_exit(petsclib)
    apply_blas_num_threads(petsclib)
    setup_device_keeping_signal_handlers(petsclib)
    return nothing
end

# Workaround for PETSc's check for GPU-aware MPI, which PETSc runs while setting up
# a CUDA or HIP device: it installs a temporary SIGSEGV handler, and on removing it
# (`PetscPopSignalHandler`) resets the signals below to their default instead of
# restoring the previous handlers. Julia catches its own GC-safepoint faults with its
# SIGSEGV handler, so without it the process crashes at the next such fault, which
# shows up at exit. When a GPU extension is loaded, the device is therefore set up
# during `initialize`, and Julia's handlers are put back right after.
# TODO: drop once PETSc restores the previous handlers.

# SIGHUP, SIGQUIT, SIGILL, SIGTRAP, SIGBUS, SIGFPE, SIGSEGV, SIGPIPE, SIGTERM, SIGURG
# and SIGSYS, the signals `PetscPopSignalHandler` resets, numbered as on Linux. PETSc
# has CUDA and HIP builds only for Linux.
const PETSC_RESET_SIGNALS = Sys.islinux() ? Cint[1, 3, 4, 5, 7, 8, 11, 13, 15, 23, 31] : Cint[]

"""
    signal_handlers()

The current `sigaction` of each signal in `PETSC_RESET_SIGNALS`, as `signal => bytes`.
"""
function signal_handlers()
    return map(PETSC_RESET_SIGNALS) do sig
        act = zeros(UInt8, 256)  # larger than `struct sigaction` on any Linux
        ccall(:sigaction, Cint, (Cint, Ptr{Cvoid}, Ptr{UInt8}), sig, C_NULL, act) == 0 ||
            Base.systemerror("sigaction")
        sig => act
    end
end

"""
    restore_signal_handlers(saved)

Install the handlers that [`signal_handlers`](@ref) returned.
"""
function restore_signal_handlers(saved)
    for (sig, act) in saved
        ccall(:sigaction, Cint, (Cint, Ptr{UInt8}, Ptr{Cvoid}), sig, act, C_NULL) == 0 ||
            Base.systemerror("sigaction")
    end
    return nothing
end

"""
    gpu_aware_mpi(petsclib) -> Bool

PETSc's `use_gpu_aware_mpi` after `PetscInitialize`: on unless `-use_gpu_aware_mpi 0`.
"""
function gpu_aware_mpi(petsclib)
    handle, _ = ensure_library_handle(petsclib)
    return unsafe_load(Ptr{Cint}(Libdl.dlsym(library_ptr(handle), :use_gpu_aware_mpi))) != 0
end

"""
    setup_device_keeping_signal_handlers(petsclib)

Set up the CUDA or HIP device of `petsclib` now, if a GPU extension is loaded and PETSc
will check for GPU-aware MPI while doing so, and keep Julia's signal handlers, which that
check resets. Without a GPU extension the device stays lazy, so a CUDA or HIP build used
only on the CPU never runs the check.
"""
function setup_device_keeping_signal_handlers(petsclib)
    type = has_symbol(petsclib, :VecCreateSeqCUDA) ? LibPETSc.PETSC_DEVICE_CUDA :
           has_symbol(petsclib, :VecCreateSeqHIP) ? LibPETSc.PETSC_DEVICE_HIP : nothing
    (type === nothing || isempty(device_option_hooks) || !gpu_aware_mpi(petsclib)) && return nothing
    saved = signal_handlers()
    try
        LibPETSc.PetscDeviceInitialize(petsclib, type)
    finally
        restore_signal_handlers(saved)
    end
    return nothing
end

# One `atexit` hook per library, however often it is initialized. The hook finds the
# library in whatever state it is in, and `finalize` leaves one that is not initialized alone.
const finalize_at_exit = Set{DataType}()
function register_finalize_at_exit(petsclib)
    typeof(petsclib) in finalize_at_exit && return nothing
    push!(finalize_at_exit, typeof(petsclib))
    atexit(() -> finalize(petsclib))
    return nothing
end

# Every PETSc_jll build calls BLAS through libblastrampoline, so PETSc's BLAS runs
# in Julia's own OpenBLAS thread pool. PETSc cannot size that pool: it was built
# against a generic BLAS, so `PetscBLASSetNumThreads` only records the number.
# `-blas_num_threads` is therefore forwarded here. Without it, ranks sharing a
# node get one thread each, unless the environment already sizes the pool. The
# pool is process-wide and is left as it is at `finalize`: it serves all Julia
# code, not PETSc objects.
function apply_blas_num_threads(petsclib)
    # Collective, so every rank calls it before any test of its own environment or
    # options: ranks that skipped it would leave the others waiting in it.
    shared = ranks_on_node() > 1
    n, set = LibPETSc.PetscOptionsGetInt(petsclib, global_options(petsclib), "", "-blas_num_threads")
    if Bool(set)
        n >= 1 || throw(ArgumentError("-blas_num_threads must be at least 1, got $n"))
        LinearAlgebra.BLAS.set_num_threads(Int(n))
    elseif shared && !any(v -> haskey(ENV, v), BLAS_THREAD_VARIABLES)
        LinearAlgebra.BLAS.set_num_threads(1)
        LibPETSc.PetscBLASSetNumThreads(petsclib, petsclib.PetscInt(1))
        set_openmp_threads(petsclib, 1)
    end
    return nothing
end

# MUMPS, the parallel LU of PETSc_jll, runs an OpenMP pool with a thread per core,
# and its spinning threads slow a 4-rank solve 12 times. The runtime has read
# OMP_NUM_THREADS when it was loaded, so the pool is sized by a call. The call sets
# the calling thread's count, the one the PETSc calls of the main task use. A PETSc
# build without an OpenMP runtime has no pool to size.
function set_openmp_threads(petsclib, n)
    handle, _ = ensure_library_handle(petsclib)
    p = Libdl.dlsym_e(library_ptr(handle), :omp_set_num_threads)
    p == C_NULL || ccall(p, Cvoid, (Cint,), n)
    return nothing
end

# The variables OpenBLAS and PETSc read for a thread count
const BLAS_THREAD_VARIABLES = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")

# How many ranks of MPI.COMM_WORLD share this rank's node. Collective.
function ranks_on_node()
    world = MPI.COMM_WORLD
    MPI.Comm_size(world) == 1 && return 1
    node = MPI.Comm_split_type(world, MPI.COMM_TYPE_SHARED, MPI.Comm_rank(world))
    n = MPI.Comm_size(node)
    MPI.free(node)
    return n
end

# PETSc 3.25.x: `TaoFinalizePackage` destroys the `TaoTerm` type list but never resets
# `TaoTermRegisterAllCalled`, so after a finalize/initialize cycle `TaoCreate` fails with
# "Unable to find requested TaoTerm type callbacks". Reset the flag so the list is rebuilt.
# The flag is an internal symbol: reachable on Linux/macOS (ELF/Mach-O export everything),
# not on Windows, where Tao therefore only works in the first initialize/finalize cycle.
const _taoterm_resettable = Ref{Union{Nothing,Bool}}(nothing)

"""
    tao_usable_after_reinitialize()

Whether `Tao` objects can be created after `finalize` followed by `initialize` with the current
PETSc binaries (false on Windows with PETSc 3.25.x, see `_reset_stale_register_flags`).
"""
tao_usable_after_reinitialize() = _taoterm_resettable[] !== false

# The types KSPMatRegisterAll and KSPGuessRegisterAll register (PETSc 3.25.x), with their
# constructors. After a finalize/initialize cycle PETSc registers them no more, and
# `-pc_fieldsplit_type schur` fails with "Unknown Mat type given: schurcomplement".
const KSP_MAT_TYPES = (
    "schurcomplement" => :MatCreate_SchurComplement, "lmvmdfp" => :MatCreate_LMVMDFP,
    "lmvmddfp" => :MatCreate_LMVMDDFP, "lmvmbfgs" => :MatCreate_LMVMBFGS,
    "lmvmdbfgs" => :MatCreate_LMVMDBFGS, "lmvmdqn" => :MatCreate_LMVMDQN,
    "lmvmsr1" => :MatCreate_LMVMSR1, "lmvmbroyden" => :MatCreate_LMVMBrdn,
    "lmvmbadbroyden" => :MatCreate_LMVMBadBrdn, "lmvmsymbroyden" => :MatCreate_LMVMSymBrdn,
    "lmvmsymbadbroyden" => :MatCreate_LMVMSymBadBrdn, "lmvmdiagbroyden" => :MatCreate_LMVMDiagBrdn,
)
const KSP_GUESS_TYPES = ("fischer" => :KSPGuessCreate_Fischer, "pod" => :KSPGuessCreate_POD)

# Register the KSP package's Mat and KSPGuess types; an existing entry of the same name
# is replaced. The constructors are internal symbols: on Windows, where they are not
# exported, these types work only in the first initialize/finalize cycle of a process.
function register_ksp_types(petsclib, lib)
    for (name, constructor) in KSP_MAT_TYPES
        p = Libdl.dlsym_e(lib, constructor)
        p == C_NULL || LibPETSc.MatRegister(petsclib, name, p)
    end
    for (name, constructor) in KSP_GUESS_TYPES
        p = Libdl.dlsym_e(lib, constructor)
        p == C_NULL || LibPETSc.KSPGuessRegister(petsclib, name, p)
    end
    return nothing
end

function _reset_stale_register_flags(petsclib)
    handle, _ = ensure_library_handle(petsclib)
    lib = library_ptr(handle)
    # PETSc 3.25.x: these packages destroy their type lists at PetscFinalize without resetting
    # the RegisterAll flag (TaoFinalizePackage for Tao and TaoTerm; TSTrajectory likewise).
    # TSIRKRegisterAllCalled is `static`, but the public TSIRKRegisterDestroy resets it.
    # KSPMatRegisterAllCalled and KSPGuessRegisterAllCalled are `static` with no reset, so
    # the types they guard are registered here directly. All six belong in an upstream fix.
    LibPETSc.TSIRKRegisterDestroy(petsclib)
    register_ksp_types(petsclib, lib)
    ok = true
    for sym in (:TaoRegisterAllCalled, :TaoTermRegisterAllCalled, :TSTrajectoryRegisterAllCalled)
        p = Libdl.dlsym_e(lib, sym)
        if p == C_NULL
            ok = false
        else
            # the flags are PetscBool (one byte): a wider store overwrites the neighbouring globals
            unsafe_store!(Ptr{LibPETSc.PetscBool}(p), LibPETSc.PETSC_FALSE)
        end
    end
    if !ok && _taoterm_resettable[] === nothing
        # see tao_usable_after_reinitialize(); a warning here would repeat in every process
        @debug "PETSc 3.25.x loses its Tao/TaoTerm types at PetscFinalize and the workaround cannot be applied " *
               "with these binaries (internal symbols not exported): Tao objects can only be created before the first finalize"
    end
    _taoterm_resettable[] = ok
    return nothing
end
