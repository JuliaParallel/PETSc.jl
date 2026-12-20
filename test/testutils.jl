module PETScTestUtils

using Libdl
using MPI: mpiexec
using PETSc: PETSc, LibPETSc

export find_sources, has_mumps, run_script, without_petsc_traceback

function find_sources(path::String, sources = String[])
    if isdir(path)
        for entry in readdir(path)
            find_sources(joinpath(path, entry), sources)
        end
    elseif endswith(path, ".jl") && !startswith(basename(path), "_")
        push!(sources, path)
    end
    return sources
end

# Runs `julia file args` (on `nranks` MPI ranks if given) and returns whether it
# succeeded. The script runs as the program, so its `abspath(PROGRAM_FILE) == @__FILE__`
# block runs too, and it gets this process's load and depot paths, so the packages of
# the test environment.
# A run that leaves an option unread fails too: PETSc lists it at finalize, and an
# unread option is a typo or an example parameter read outside the options database.
function run_script(file, args = ``; nranks = nothing)
    sep = Sys.iswindows() ? ";" : ":"
    julia = `$(Base.julia_cmd()) --startup-file=no $file $args`
    cmd = isnothing(nranks) ? julia : `$(mpiexec()) -n $nranks $julia`
    env = ("JULIA_LOAD_PATH" => join(Base.load_path(), sep), "JULIA_DEPOT_PATH" => join(DEPOT_PATH, sep))
    out = IOBuffer()
    ok = success(pipeline(addenv(cmd, env...); stdout = out, stderr = out))
    text = String(take!(out))
    print(text)
    unused = occursin("Option left:", text)
    unused && println(stderr, "run_script: $(basename(file)) left options unread")
    return ok && !unused
end

# Whether the PETSc in use has MUMPS: PETSc_jll does, the build of
# scripts/build_petsc.sh doesn't
has_mumps() = LibPETSc.PetscHasExternalPackage(PETSc.getlib(; PetscScalar = Float64), "mumps")

# Runs `f()` with PETSc's return-only error handler, so an error raised on purpose
# fails the call as usual without printing PETSc's traceback to stderr
function without_petsc_traceback(f, petsclib)
    handler = Libdl.dlsym(Libdl.dlopen(petsclib.petsc_library), :PetscReturnErrorHandler)
    LibPETSc.PetscPushErrorHandler(petsclib, handler, C_NULL)
    try
        return f()
    finally
        LibPETSc.PetscPopErrorHandler(petsclib)
    end
end

end # module PETScTestUtils
