# INCLUDE IN MPI TEST
#=
  Liouville_Bratu_Gelfand.jl: −∇²ψ = λ e^ψ in 1, 2 or 3 dimensions with Newton's method
  The Bratu problem, as in PETSc snes/tutorials/ex5.c (2-D) and ex14.c (3-D)

    −∇²ψ − λ e^ψ = 0 on the unit interval, square or cube,   ψ = 0 on the boundary
  It has solutions for λ below a critical value (about 3.51 in 1-D and 6.81 in
  2-D); Newton from ψ = 0 finds the lower one. Central finite differences on
  N points per direction; SNES with the analytic Jacobian, assembled from COO
  entries.

  Oracle: in 1-D the exact solution is
    ψ(x) = −2 ln[cosh((x − ½) θ/2) / cosh(θ/4)],   θ = √(2λ) cosh(θ/4)
  (smallest root θ), and the max error falls as h². In 2-D and 3-D the maximum
  of ψ on N, 2N − 1 and 4N − 3 points converges as h², from Richardson
  extrapolation. The script runs the three grids and checks the order.

  Usage (from the examples/ directory):
    julia --project dmda/Liouville_Bratu_Gelfand.jl -dim 1 -lambda 3.5
    mpiexec -n 4 julia --project dmda/Liouville_Bratu_Gelfand.jl -dim 3 -N 17 \
        -snes_monitor -ksp_type cg -pc_type gamg
=#
using PETSc, MPI, Printf, OffsetArrays
using LinearAlgebra: norm

# ============================================================================
#   Physics
# ============================================================================
# The 1-D exact solution, with θ from the fixed-point iteration θ ← √(2λ) cosh(θ/4),
# which converges to the smallest root from θ = 0
function bratu_1d_exact(λ)
    θ = 0.0
    for _ in 1:1000
        θ_new = sqrt(2λ) * cosh(θ / 4)
        abs(θ_new - θ) < 1e-15 * θ_new && return x -> -2log(cosh((x - 0.5) * θ / 2) / cosh(θ / 4))
        θ = θ_new
    end
    throw(ArgumentError("no 1-D solution for λ = $λ: the critical value is about 3.51"))
end

# ============================================================================
#   Discretization on the DMDA
# ============================================================================
unit(d, dim) = CartesianIndex(ntuple(k -> Int(k == d), dim))
on_boundary(I, N) = any(Tuple(I) .== 1) || any(Tuple(I) .== N)

# The values of a local array on the points of `box`, indexed by grid index
grid_array(a, box) = OffsetArray(reshape(a, Tuple(box.size)), Tuple(box.lower) .- 1)

# Row I of F(ψ), times the cell volume V = ∏h, and its entries ∂Fᵢ/∂ψⱼ as
# (J, value) pairs. Boundary rows are ψ = 0. Interior rows are
#   Σ_d V/h_d² (2ψ_I − ψ_{I−e_d} − ψ_{I+e_d}) − V λ e^{ψ_I}
function bratu_row(ψ, I, N, h, λ)
    on_boundary(I, N) && return ψ[I], ((I, 1.0),)
    V = prod(h)
    source = V * λ * exp(ψ[I])
    w = V ./ h .^ 2
    e = ntuple(d -> unit(d, length(h)), length(h))
    F = sum(d -> w[d] * (2ψ[I] - ψ[I - e[d]] - ψ[I + e[d]]), eachindex(h)) - source
    diagonal = (I, 2sum(w) - source)
    neighbors = ntuple(k -> (I + (-1)^k * e[(k + 1) ÷ 2], -w[(k + 1) ÷ 2]), 2length(h))
    return F, (diagonal, neighbors...)
end

# Call f(I, row) for each point I this rank owns, with ψ from the global Vec x
function foreach_row(f, dm, x, λ)
    N = PETSc.info(dm).global_size
    h = 1 ./ (N .- 1)
    x_local = PETSc.global_to_local!(PETSc.local_vec(dm), dm, x)
    PETSc.with_local_array!(x_local; write = false) do x_array
        ψ = grid_array(x_array, PETSc.ghost_corners(dm))
        own = PETSc.corners(dm)
        foreach(I -> f(I, bratu_row(ψ, I, N, h, λ)), own.lower:own.upper)
    end
    PETSc.destroy!(x_local)
end

function residual!(F, dm, x, λ)
    PETSc.with_local_array!(F; read = false) do F_array
        F_grid = grid_array(F_array, PETSc.corners(dm))
        foreach_row((I, row) -> F_grid[I] = row[1], dm, x, λ)
    end
    return F
end

# The Jacobian from COO entries in local numbering, index[J] for grid point J
function jacobian!(J, dm, x, λ)
    ghost = PETSc.ghost_corners(dm)
    index = grid_array(0:prod(ghost.size) - 1, ghost)
    rows, cols, vals = Int[], Int[], Float64[]
    foreach_row(dm, x, λ) do I, (_, entries)
        for (K, value) in entries
            push!(rows, index[I]); push!(cols, index[K]); push!(vals, value)
        end
    end
    # The pattern is set at every call: a multigrid level brings its own matrix
    PETSc.set_preallocation_coo_local!(J, rows, cols)
    PETSc.set_values_coo!(J, vals)
    return J
end

# ============================================================================
#   Solve
# ============================================================================
const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -snes_monitor and the like apply
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

toint(n) = n isa Integer ? Int(n) : parse(Int, n)
toreal(a) = a isa Real ? Float64(a) : parse(Float64, a)

"""
    solve_bratu(N = 17; dim = 2, lambda = 3, opts...)

Solve the Bratu problem on `N` points per direction in `dim` dimensions; `opts` are PETSc options for the DMDA and the SNES.
Returns `(; N, niter, ψ_max, max_error)`, where `max_error` is the error against the exact solution in 1-D and `nothing` otherwise.
"""
function solve_bratu(N = 17; dim = 2, lambda = 3.0, opts...)
    comm = MPI.COMM_WORLD
    N, dim, λ = toint(N), toint(dim), toreal(lambda)
    1 <= dim <= 3 || throw(ArgumentError("-dim takes 1, 2 or 3, got $dim"))
    da = PETSc.DMDA(
        petsclib, comm, ntuple(_ -> PETSc.DM_BOUNDARY_NONE, dim), ntuple(_ -> N, dim), 1;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...,
    )
    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, da)

    F, J = PETSc.global_vec(da), PETSc.PetscMat(da)
    PETSc.set_function!((F, snes, x) -> (residual!(F, PETSc.dm(snes), x, λ); 0), snes, F)
    PETSc.set_snes_jacobian!((J, snes, x) -> (jacobian!(J, PETSc.dm(snes), x, λ); 0), snes, J)

    x = PETSc.global_vec(da)
    fill!(x, 0)
    PETSc.solve!(x, snes)
    niter = PETSc.iteration_number(snes)
    ψ_max = norm(x, Inf)                    # ψ > 0 inside

    # 1-D: max |ψ − ψ_exact| over the points
    max_error = nothing
    if dim == 1
        ψ_exact = bratu_1d_exact(λ)
        own = PETSc.corners(da)
        local_error = PETSc.with_local_array!(x; write = false) do x_array
            maximum(abs.(x_array .- ψ_exact.(((own.lower[1]:own.upper[1]) .- 1) ./ (N - 1))))
        end
        max_error = MPI.Allreduce(local_error, max, comm)
    end

    if MPI.Comm_rank(comm) == 0
        @printf("%d-D, N = %d, λ = %g: %d Newton iterations, max ψ = %.10f\n", dim, N, λ, niter, ψ_max)
    end
    foreach(PETSc.destroy!, (x, J, F, snes, da))
    return (; N, niter, ψ_max, max_error)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # Without -N, grids that solve in a few seconds in every dimension
    N = toint(get(db, :N, 17))
    params = (; dim = get(db, :dim, 2), lambda = get(db, :lambda, 3.0))
    r = [solve_bratu(n; opts..., params...) for n in (N, 2N - 1, 4N - 3)]
    # h halves from one grid to the next: errors e₁/e₂ = 2^p in 1-D, and in
    # Richardson form (ψ₁ − ψ₂)/(ψ₂ − ψ₃) = 2^p for ψ_max in any dimension
    order = isnothing(r[1].max_error) ?
        log2((r[1].ψ_max - r[2].ψ_max) / (r[2].ψ_max - r[3].ψ_max)) :
        log2(r[2].max_error / r[3].max_error)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)
    1.8 < order < 2.2 || error("observed order $order, expected 2")
    PETSc.finalize(petsclib)
end
