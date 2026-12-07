# INCLUDE IN MPI TEST
using PETSc, MPI, Printf

# Convergence test usage (examples)
#
# Run convergence tests for `ex45` (3D) or `ex50` (2D) from the repository root.
# - Direct (LU) baseline for ex45 (3D):
#     julia --project=. examples/dmda/convergence_test.jl -Ns 65,129,257 -levels 1,1,1 -ksp_type preonly -pc_type lu -example ex45
# - Geometric multigrid for ex45:
#     julia --project=. examples/dmda/convergence_test.jl -Ns 65,129,257,513 -levels 3,4,5,6 -ksp_type cg -pc_type mg -example ex45
#
# - Direct (LU) baseline for ex50 (2D):
#     julia --project=. examples/dmda/convergence_test.jl -Ns 65,129,257 -levels 1,1,1 -ksp_type preonly -pc_type lu -example ex50
# - Geometric multigrid for ex50:
#     julia --project=. examples/dmda/convergence_test.jl -Ns 65,129,257,513 -levels 3,4,5,6 -ksp_type cg -pc_type mg -example ex50
#
# Notes:
# - `-levels` maps one MG level per entry in `-Ns` (comma-separated).
# - Use `-ksp_type preonly -pc_type lu` for a direct factor baseline.
# - Use `-ksp_type cg -pc_type mg` (and tune MG-specific flags) for geometric multigrid.
# - PETSc CLI flags (e.g. `-ksp_monitor`, `-pc_mg_type`, `-mg_levels_ksp_type`) are forwarded
#   to the solver; pass them on the command line to tune behavior at runtime.

# This script runs the selected example (`ex50` by default) for a sequence
# of grid resolutions and prints a convergence table similar to
# `ex50_run_convergence.jl`. Resolutions are shown as `NxNxN` (or `NxN` for 2D).

include(joinpath(@__DIR__, "ex45.jl"))
include(joinpath(@__DIR__, "ex50.jl"))

# ex45.jl and ex50.jl above create and initialize `petsclib`
# Driver options, read through the database so PETSc counts them as used
db            = PETSc.global_options(petsclib)
example       = get(db, :example, "ex50")
dim           = parse(Int, get(db, :dim, example == "ex50" ? "2" : "3"))
N_start       = parse(Int, get(db, :N_start, "9"))
ns_opt        = get(db, :Ns, nothing)
levels_opt    = get(db, :levels, nothing)
reverse_order = get(db, :reverse, nothing) !== nothing

if ns_opt !== nothing
    Ns = [parse(Int, strip(s)) for s in split(string(ns_opt), ",") if strip(s) != ""]
else
    Ns = [N_start * (2^(i-1)) for i in 1:5]
end

if reverse_order
    Ns = reverse(Ns)
end

# Parse explicit per-resolution MG levels if provided (comma-separated)
if levels_opt !== nothing
    Levels = [parse(Int, strip(s)) for s in split(string(levels_opt), ",") if strip(s) != ""]
    if length(Levels) != length(Ns)
        error("Provided -levels must contain the same number of entries as Ns")
    end
else
    Levels = nothing
end

# Solver options to forward: everything on the command line except the driver options
driver_keys   = Set([:Ns, :N_start, :reverse, :dim, :example, :levels])
solver_kwargs = Dict{Symbol,Any}(k => v for (k, v) in pairs(PETSc.parse_options(ARGS)) if k ∉ driver_keys)

results = []
for (i, N) in enumerate(Ns)
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        if example == "ex50"
            @printf("Running ex50 with N=%d\n", N)
        else
            @printf("Running ex45 with N=%d\n", N)
        end
    end
    # Build per-run options dict (copy solver_kwargs)
    opts_dict = Dict(solver_kwargs)
    # If user provided explicit per-resolution MG levels, use them
    if Levels !== nothing
        opts_dict[:pc_mg_levels] = string(Levels[i])
    else
        # keep any provided pc_mg_levels or leave absent
        if get(opts_dict, :pc_type, "") == "mg" && !haskey(opts_dict, :pc_mg_levels)
            # default geometric mapping: increase levels with resolution
            opts_dict[:pc_mg_levels] = string(1 + (i - 1))
        end
    end

    # For the smallest resolution run twice to exclude compilation time
    if i == 1
        if example == "ex50"
            solve_ex50(N; opts_dict...)  # warm-up / discard
        else
            solve_ex45(N; opts_dict...)  # warm-up / discard
        end
    end
    # call selected solver programmatically, forwarding any solver kwargs
    # Wall time of the whole call: setup, solve and error evaluation
    wall = @elapsed res = example == "ex50" ? solve_ex50(N; opts_dict...) : solve_ex45(N; opts_dict...)
    # Table entry only: "-" when the run sets no MG levels
    mg = get(opts_dict, :pc_mg_levels, "-")
    push!(results, (; N, h = 1.0 / N, L2 = res.L2, wall, iters = res.niter, mg))
end

# Observed orders against the previous row: L2 ∝ hᵖ, wall ∝ (N^dim)^q
rate(y1, y2, x1, x2) = log(y2 / y1) / log(x2 / x1)
p = [i == 1 ? NaN : rate(results[i-1].L2,   results[i].L2,   results[i-1].h,     results[i].h)     for i in eachindex(results)]
q = [i == 1 ? NaN : rate(results[i-1].wall, results[i].wall, results[i-1].N^dim, results[i].N^dim) for i in eachindex(results)]

if MPI.Comm_rank(MPI.COMM_WORLD) == 0
    pc_type = get(solver_kwargs, :pc_type, "gamg")
    show_mg = pc_type == "mg"
    fmt(x)  = isnan(x) ? "-" : @sprintf("%.2f", x)

    @printf("\nConvergence (KSP: %s, PC: %s)\n", get(solver_kwargs, :ksp_type, "cg"), pc_type)
    @printf("%-13s %s%-10s %6s  %-12s %6s  %-10s %6s\n",
            "N", show_mg ? @sprintf("%-7s", "MG lvl") : "", "h", "iters", "L2 error", "𝒪(h)", "time [s]", "𝒪(N)")
    println(repeat("-", show_mg ? 79 : 72))
    for (r, pᵢ, qᵢ) in zip(results, p, q)
        Nstr = join(fill(r.N, dim), "x")
        @printf("%-13s %s%-10.6f %6d  %-12.4e %6s  %-10.4f %6s\n",
                Nstr, show_mg ? @sprintf("%-7s", r.mg) : "", r.h, r.iters, r.L2, fmt(pᵢ), r.wall, fmt(qᵢ))
    end
end

PETSc.finalize(petsclib)
