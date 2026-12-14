# Runs ../ex45_rep.jl with PETSc's GPU device set up during PETSc.initialize, which keeps
# Julia's signal handlers with GPU-aware MPI (see setup_device_keeping_signal_handlers in
# PETSc.jl). The empty hook stands in for CUDA.jl, which this environment can't load.
# Usage: julia --project=ENV gpu_rep.jl [ex45_rep.jl options]
using PETSc
push!(PETSc.device_option_hooks, _ -> Pair{String, String}[])
include(joinpath(@__DIR__, "..", "ex45_rep.jl"))
