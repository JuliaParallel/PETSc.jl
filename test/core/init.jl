using Test
using PETSc, MPI, Libdl
using SparseArrays: sparse

@testset "init" begin
    for petsclib in PETSc.petsclibs
        # The first time through finalize should be false since we have never
        # initialized petsclib yet...
        initial_finalized_value = false

        # since we haven't called anything these should be false!
        @test !(PETSc.isinitialized(petsclib))
        @test PETSc.isfinalized(petsclib) == initial_finalized_value

        # The second time through  time through finalize should be true since
        # we have initialized petsclib yet...
        initial_finalized_value = true

        # initialize PETSc
        PETSc.initialize(petsclib)

        # Check values again
        @test PETSc.isinitialized(petsclib)
        @test !(PETSc.isfinalized(petsclib))

        PETSc.finalize(petsclib)

        # Check values again
        @test !(PETSc.isinitialized(petsclib))
        @test PETSc.isfinalized(petsclib)
    end

    # Test initialize with log_view enabled
    for petsclib in PETSc.petsclibs
        # Test basic initialize with log_view
        @test !(PETSc.isinitialized(petsclib))
        
        # Store original PETSC_OPTIONS if it exists
        original_opts = get(ENV, "PETSC_OPTIONS", nothing)
        
        # Initialize with log view and a test file. The name is relative, so the
        # file lands in the current directory: PETSc reads `-log_view :file:format`,
        # and would split an absolute Windows path at its drive letter.
        test_log_file = "test_log_$(hash(petsclib)).txt"
        
        try
            PETSc.initialize(petsclib; log_view = true, options = [":$test_log_file"])
            
            # Check initialization succeeded
            @test PETSc.isinitialized(petsclib)
            @test !(PETSc.isfinalized(petsclib))
            
            # Check that PETSC_OPTIONS was cleaned up
            current_opts = get(ENV, "PETSC_OPTIONS", nothing)
            @test current_opts == original_opts
            
            # Finalize
            PETSc.finalize(petsclib)
            @test !(PETSc.isinitialized(petsclib))
            @test PETSc.isfinalized(petsclib)
            
            # The options reached PETSc, so the log file exists
            @test isfile(test_log_file)
            @test occursin("PETSc Performance Summary", read(test_log_file, String))
        finally
            # Clean up test log file even if tests fail
            rm(test_log_file; force = true)
        end
    end
    
    # Test initialize with options but without log_view
    for petsclib in PETSc.petsclibs
        @test !(PETSc.isinitialized(petsclib))
        
        # Store original PETSC_OPTIONS
        original_opts = get(ENV, "PETSC_OPTIONS", nothing)
        
        # Initialize with custom options only (no log_view)
        PETSc.initialize(petsclib; options = ["-malloc_debug"])
        
        @test PETSc.isinitialized(petsclib)
        
        # Check that PETSC_OPTIONS was cleaned up
        current_opts = get(ENV, "PETSC_OPTIONS", nothing)
        @test current_opts == original_opts
        
        PETSc.finalize(petsclib)
                @testset "wrappers_version" begin
                    # Ensure the wrappers version check runs and returns the expected fields
                    result = PETSc.check_wrappers_version()
                    @test isa(result, NamedTuple)
                    @test :wrappers_version in keys(result)
                    @test :installed_version in keys(result)
                    @test :match in keys(result)
                    @test result.match === nothing || isa(result.match, Bool)
                end
    end
    
    # Test initialize with multiple options and log_view
    for petsclib in PETSc.petsclibs
        @test !(PETSc.isinitialized(petsclib))
        
        # Initialize with multiple options
        # Use current directory to avoid Windows temp directory issues
        test_log_file = "test_log_multi_$(hash(petsclib)).txt"
        
        try
            PETSc.initialize(petsclib; log_view = true, options = [":$test_log_file", "-log_view_memory"])
            
            @test PETSc.isinitialized(petsclib)
            
            PETSc.finalize(petsclib)
            
            # The options reached PETSc, so the log file exists. The memory summary
            # depends on the PETSc build, so only the performance summary is checked.
            @test isfile(test_log_file)
            @test occursin("PETSc Performance Summary", read(test_log_file, String))
        finally
            # Clean up even if tests fail
            rm(test_log_file; force = true)
        end
    end
    
    # Test that PETSC_OPTIONS is preserved if it already exists
    for petsclib in PETSc.petsclibs
        @test !(PETSc.isinitialized(petsclib))
        
        # Set a custom PETSC_OPTIONS with a valid but harmless option
        ENV["PETSC_OPTIONS"] = "-malloc_debug 0"
        
        # Use current directory to avoid Windows temp directory issues
        test_log_file = "test_log_preserved_$(hash(petsclib)).txt"
        
        try
            PETSc.initialize(petsclib; log_view = true, options = [":$test_log_file"])
            
            @test PETSc.isinitialized(petsclib)
            
            # After initialization, original option should be restored
            @test get(ENV, "PETSC_OPTIONS", "") == "-malloc_debug 0"
            
            PETSc.finalize(petsclib)
        finally
            # Clean up
            delete!(ENV, "PETSC_OPTIONS")
            # Note: On some platforms/configurations, PETSc may not create the log file
            rm(test_log_file; force = true)
        end
    end

    # Test the PetscLibType constructor with a precompiled library
    @testset "PetscLibType constructor" begin
        # Get path from one of the precompiled libraries
        precompiled_lib = PETSc.petsclibs[1]
        lib_path = precompiled_lib.petsc_library
        
        # Create a custom library instance using the PetscLibType constructor
        custom_lib = PETSc.LibPETSc.PetscLibType(lib_path; PetscScalar=Float64, PetscInt=Int64)
        
        # Verify type parameters
        @test custom_lib isa PETSc.LibPETSc.PetscLibType{Float64, Int64, String}
        @test custom_lib.petsc_library == lib_path
        @test PETSc.scalartype(custom_lib) == Float64
        @test PETSc.inttype(custom_lib) == Int64
        
        # Test that it can be initialized and works
        @test !PETSc.isinitialized(custom_lib)
        PETSc.initialize(custom_lib)
        @test PETSc.isinitialized(custom_lib)
        
        # Test basic functionality
        version = PETSc.LibPETSc.PetscGetVersionNumber(custom_lib)
        @test version[1] == 3  # PETSc version 3.x
        @test version[2] >= 0  # Minor version
        
        PETSc.finalize(custom_lib)
        @test !PETSc.isinitialized(custom_lib)
        
        # Test with different scalar/int types (only when more than one library is
        # configured; with set_library! there is just one)
        if length(PETSc.petsclibs) >= 2
            lib_path_f32 = PETSc.petsclibs[2].petsc_library  # Float32 library
            custom_lib_f32 = PETSc.LibPETSc.PetscLibType(lib_path_f32; PetscScalar=Float32, PetscInt=Int64)
            @test custom_lib_f32 isa PETSc.LibPETSc.PetscLibType{Float32, Int64, String}
            @test PETSc.scalartype(custom_lib_f32) == Float32
            @test PETSc.inttype(custom_lib_f32) == Int64
        end
    end

    # `library_info` returns its values as a plain NamedTuple
    @testset "library_info" begin
        info = PETSc.library_info()
        @test info isa NamedTuple
        @test keys(info) === (:source, :path, :scalar, :int, :real)
        @test info.source in (:preferences, :cuda_jll, :jll)
        @test info.scalar === PETSc.petsclibs[1].PetscScalar
        @test info.int === PETSc.petsclibs[1].PetscInt
        @test info.real === real(PETSc.petsclibs[1].PetscScalar)
        @test info.path isa AbstractString

        # PETSc defines no `show` for it, so a NamedTuple of the user's with the
        # same field names prints as Julia prints any NamedTuple
        nt = (source = 1, path = 2, scalar = 3, int = 4, real = 5)
        @test sprint(show, MIME"text/plain"(), nt) == "(source = 1, path = 2, scalar = 3, int = 4, real = 5)"
    end

    # `options` reach PETSc on every platform: they are handed to PetscInitialize
    # as its command line, where PETSC_OPTIONS set from Julia is invisible on Windows
    @testset "options reach PETSc" begin
        petsclib = PETSc.petsclibs[1]
        PETSc.isinitialized(petsclib) && PETSc.finalize(petsclib)
        options = ["-petscjl_test_int", "7", "-petscjl_test_pair 8"]
        PETSc.initialize(petsclib; options)
        global_options = PETSc.LibPETSc.PetscOptions{typeof(petsclib)}(C_NULL, petsclib.age; own = false)
        value(name) = PETSc.LibPETSc.PetscOptionsGetInt(petsclib, global_options, "", name)
        @test value("-petscjl_test_int") == (7, PETSc.LibPETSc.PETSC_TRUE)
        @test value("-petscjl_test_pair") == (8, PETSc.LibPETSc.PETSC_TRUE)   # one entry, two words
        @test options == ["-petscjl_test_int", "7", "-petscjl_test_pair 8"]  # left as given
        PETSc.finalize(petsclib)
    end

    # The GPU extensions' hooks get the library being initialized, so they can leave
    # out an option the build would not read: PETSc reports unused options at exit.
    @testset "device option hooks see the library" begin
        petsclib = PETSc.petsclibs[1]
        @test PETSc.has_symbol(petsclib, :VecCreate)
        @test !PETSc.has_symbol(petsclib, :petscjl_no_such_function)
        seen = []
        hook(lib) = (push!(seen, lib);
                     PETSc.has_symbol(lib, :VecCreate) ? ["-petscjl_test_device" => "3"] : Pair{String, String}[])
        push!(PETSc.device_option_hooks, hook)
        try
            PETSc.isinitialized(petsclib) && PETSc.finalize(petsclib)
            PETSc.initialize(petsclib)
            @test seen == [petsclib]
            global_options = PETSc.LibPETSc.PetscOptions{typeof(petsclib)}(C_NULL, petsclib.age; own = false)
            @test PETSc.LibPETSc.PetscOptionsGetInt(petsclib, global_options, "", "-petscjl_test_device") ==
                  (3, PETSc.LibPETSc.PETSC_TRUE)
            PETSc.finalize(petsclib)
        finally
            filter!(h -> h !== hook, PETSc.device_option_hooks)
        end
    end

    # `finalize` on a library that was never initialized does nothing; before, PETSc raised
    # an error. It runs in a process of its own, since it finalizes every library.
    @testset "finalize before initialize" begin
        code = """
        using PETSc
        PETSc.finalize(last(PETSc.petsclibs))   # never initialized
        PETSc.initialize(PETSc.petsclibs[1])
        PETSc.finalize()                        # the other libraries were never initialized
        PETSc.finalize()                        # and a second call finds all of them finalized
        @assert all(!PETSc.isinitialized, PETSc.petsclibs)
        """
        cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -e $code`
        @test success(pipeline(cmd, stderr = stderr))
    end

    # One `atexit` hook per library, however often it is initialized
    @testset "initialize registers one atexit hook per library" begin
        petsclib = PETSc.petsclibs[1]
        PETSc.initialize(petsclib)       # the hook exists from the first initialize
        PETSc.finalize(petsclib)
        hooks = length(Base.atexit_hooks)
        for _ in 1:3
            PETSc.initialize(petsclib)
            PETSc.finalize(petsclib)
        end
        @test length(Base.atexit_hooks) == hooks
    end

    # PETSc 3.25 registers the KSP package's Mat and KSPGuess types once per process; the
    # package registers them again at every initialize. Only where the constructors are
    # exported (not on Windows).
    @testset "Schur fieldsplit and KSPGuess types after finalize/initialize" begin
        petsclib = PETSc.petsclibs[1]
        handle, _ = PETSc.ensure_library_handle(petsclib)
        if Libdl.dlsym_e(PETSc.library_ptr(handle), :MatCreate_SchurComplement) != C_NULL
            # The saddle point [4 1 1; 1 3 1; 1 1 0] u = (1, 2, 3) has u = (1, 2, −5); ILU, the
            # default, fails on the zero diagonal entry
            A = sparse([4.0 1 1; 1 3 1; 1 1 0])
            solve(; options...) = PETSc.with_destroy() do list
                ksp = PETSc.track!(list, PETSc.KSP(petsclib, MPI.COMM_SELF, A; ksp_rtol = 1e-12, pc_type = "none", options...))
                ksp \ [1.0, 2.0, 3.0]
            end
            PETSc.initialize(petsclib)
            solve()                      # the KSP package registers its types
            PETSc.finalize(petsclib)
            PETSc.initialize(petsclib)
            @test solve(; pc_type = "fieldsplit", pc_fieldsplit_type = "schur",
                pc_fieldsplit_detect_saddle_point = nothing) ≈ [1, 2, -5]
            @test solve(; ksp_guess_type = "fischer") ≈ [1, 2, -5]
            PETSc.finalize(petsclib)
        end
    end

    # user input raises `ArgumentError`, not a bare `error`.
    @testset "ArgumentError on user input" begin
        @test_throws ArgumentError PETSc.set_library!(
            joinpath(mktempdir(), "no-such-libpetsc.so"),
        )
        @test_throws "unknown PETSc build :rocm" PETSc.set_library!(:rocm)
        @test_throws "PetscScalar = Float64 only" PETSc.set_library!(:cuda; PetscScalar = Float32)
        @test_throws "PetscInt must be Int32 or Int64" PETSc.set_library!(:cuda; PetscInt = Int16)
        # Only where there is no CUDA build: elsewhere the call would set the preference
        cuda_jll = Base.require(PETSc.PETSc_CUDA_jll_id)
        if !Base.invokelatest(cuda_jll.is_available)
            @test_throws "PETSc_CUDA_jll has no build for this machine" PETSc.set_library!(:cuda)
        end
    end
end


@testset "signal handlers" begin
    # What the kernel keeps of a `struct sigaction` on Linux: the handler, the 64-bit
    # signal mask and the flags. glibc fills the rest of the 128-byte mask and
    # `sa_restorer` with whatever its stack holds. glibc also adds SA_RESTORER to the
    # flags on every `sigaction` call, so a signal never touched since exec differs
    # from the same signal written back only in that flag.
    SA_RESTORER = 0x04000000
    flags(act) = reinterpret(UInt32, act[137:140])[1] & ~SA_RESTORER
    kept(handlers) = [(sig, act[1:16], flags(act)) for (sig, act) in handlers]

    # signal_handlers and restore_signal_handlers round-trip. SIGHUP is set to
    # SIG_IGN in between, which is harmless while the test runs.
    saved = PETSc.signal_handlers()
    @test length(saved) == length(PETSc.PETSC_RESET_SIGNALS)
    if Sys.islinux()
        ccall(:signal, Ptr{Cvoid}, (Cint, Ptr{Cvoid}), 1, Ptr{Cvoid}(1))  # SIGHUP, SIG_IGN
        @test kept(PETSc.signal_handlers()) != kept(saved)
        PETSc.restore_signal_handlers(saved)
        @test kept(PETSc.signal_handlers()) == kept(saved)
    end

    # initialize keeps the handlers, also when it sets up a CUDA or HIP device. The
    # hook stands in for a loaded GPU extension, which makes initialize set it up.
    hook = _ -> Pair{String, String}[]
    push!(PETSc.device_option_hooks, hook)
    try
        for petsclib in PETSc.petsclibs
            PETSc.initialize(petsclib)
            @test PETSc.gpu_aware_mpi(petsclib) isa Bool
            # Set up the device as the first GPU object would
            for (fn, type) in ((:VecCreateSeqCUDA, PETSc.LibPETSc.PETSC_DEVICE_CUDA),
                               (:VecCreateSeqHIP, PETSc.LibPETSc.PETSC_DEVICE_HIP))
                PETSc.has_symbol(petsclib, fn) && PETSc.LibPETSc.PetscDeviceInitialize(petsclib, type)
            end
            @test kept(PETSc.signal_handlers()) == kept(saved)
            PETSc.finalize(petsclib)
            @test kept(PETSc.signal_handlers()) == kept(saved)
        end
    finally
        filter!(!=(hook), PETSc.device_option_hooks)
    end
end
