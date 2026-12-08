# INCLUDE IN MPI TEST
#=
  Liouville_Bratu_Gelfand.jl: the Bratu problem −∇²ψ = λ e^ψ on the unit
  interval, square or cube, ψ = 0 on the boundary, solved with Newton.
  PETSc's snes/tutorials/ex5.c (2-D) and ex14.c (3-D) solve the same problem.

  Solutions exist for λ below a critical value (about 3.51 in 1-D, 6.81 in 2-D),
  and Newton from ψ = 0 finds the lower branch. Central differences on N points
  per direction, analytic Jacobian assembled from COO entries.

  In 1-D the exact solution is
    ψ(x) = −2 ln[cosh((x − ½) θ/2) / cosh(θ/4)],   θ = √(2λ) cosh(θ/4)
  with θ the smallest root, and the max error must fall as h². In 2-D and 3-D
  the script checks h² convergence of max ψ instead, by Richardson
  extrapolation over N, 2N − 1 and 4N − 3 points.

  Usage (from the examples/ directory):
    julia --project dmda/Liouville_Bratu_Gelfand.jl -dim 1 -lambda 3.5
    mpiexec -n 4 julia --project dmda/Liouville_Bratu_Gelfand.jl -dim 3 -N 17 \
        -snes_monitor -ksp_type cg -pc_type gamg
=#
using PETSc, MPI, Printf, OffsetArrays
using LinearAlgebra: norm

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

# ============================================================================
#   Physics
# ============================================================================
# Smallest root of θ = √(2λ) cosh(θ/4): the fixed-point iteration from θ = 0
# converges to it
function bratu_θ(λ)
    0 <= λ || throw(ArgumentError("the 1-D exact solution needs λ ≥ 0, got λ = $λ"))
    θ = 0.0
    for _ in 1:1000
        θ_new = sqrt(2λ) * cosh(θ / 4)
        # <=, so that λ = 0 returns θ = 0 at once
        abs(θ_new - θ) <= 1e-15 * θ_new && return θ_new
        θ = θ_new
    end
    throw(ArgumentError("no 1-D solution for λ = $λ: the critical value is about 3.51"))
end

bratu_1d_exact(x, θ) = -2log(cosh((x - 0.5) * θ / 2) / cosh(θ / 4))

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
    lower = ntuple(d -> (I - e[d], -w[d]), length(h))
    upper = ntuple(d -> (I + e[d], -w[d]), length(h))
    return F, (diagonal, lower..., upper...)
end

# Call f(I, row) for each point I this rank owns, with ψ from the global Vec x
function foreach_row(f, dm, x, λ)
    N = PETSc.info(dm).global_size
    h = 1 ./ (N .- 1)
    x_local = PETSc.global_to_local!(PETSc.local_vec(dm), dm, x)
    PETSc.with_local_array!(x_local; write = false) do x_array
        ψ = grid_array(x_array, PETSc.ghost_corners(dm))
        own = PETSc.corners(dm)
        for I in own.lower:own.upper
            f(I, bratu_row(ψ, I, N, h, λ))
        end
    end
    PETSc.destroy!(x_local)
end

# F(ψ) on the points this rank owns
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
    # 0-based local index of each point of the ghosted box
    index = grid_array(0:prod(ghost.size) - 1, ghost)
    rows, cols, vals = Int[], Int[], Float64[]
    foreach_row(dm, x, λ) do I, (_, entries)
        for (K, value) in entries
            push!(rows, index[I])
            push!(cols, index[K])
            push!(vals, value)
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
# Max ψ on N points per direction, and in 1-D the max error (nothing otherwise)
function solve_bratu(N; dim = get(db, :dim, 2), lambda = get(db, :lambda, 3.0), opts...)
    1 <= dim <= 3 || throw(ArgumentError("-dim takes 1, 2 or 3, got $dim"))
    λ = lambda
    comm = MPI.COMM_WORLD

    boundaries = ntuple(_ -> PETSc.DM_BOUNDARY_NONE, dim)
    da = PETSc.DMDA(petsclib, comm, boundaries, ntuple(_ -> N, dim), 1;
                    stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...)
    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, da)

    F = PETSc.global_vec(da)
    J = PETSc.PetscMat(da)
    PETSc.set_function!(snes, F) do F, snes, x
        residual!(F, PETSc.dm(snes), x, λ)
    end

    PETSc.set_snes_jacobian!(snes, J) do J, snes, x
        jacobian!(J, PETSc.dm(snes), x, λ)
    end

    x = PETSc.global_vec(da)
    fill!(x, 0)
    PETSc.solve!(x, snes)
    niter = PETSc.iteration_number(snes)
    # ψ is positive inside, so its max norm is max ψ
    ψ_max = norm(x, Inf)

    max_error = nothing
    if dim == 1
        θ = bratu_θ(λ)
        own = PETSc.corners(da)
        xs = ((own.lower[1]:own.upper[1]) .- 1) ./ (N - 1)
        local_error = PETSc.with_local_array!(x; write = false) do x_array
            maximum(abs, x_array .- bratu_1d_exact.(xs, θ))
        end
        max_error = MPI.Allreduce(local_error, max, comm)
    end

    if MPI.Comm_rank(comm) == 0
        @printf("%d-D, N = %d, λ = %g: %d Newton iterations, max ψ = %.10f\n",
                dim, N, λ, niter, ψ_max)
    end

    foreach(PETSc.destroy!, (x, J, F, snes, da))
    return (; ψ_max, max_error)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = get(db, :N, 17)
    r = [solve_bratu(n) for n in (N, 2N - 1, 4N - 3)]
    # h halves from grid to grid, so e₂/e₃ = 2^p, and for max ψ (ψ₁ − ψ₂)/(ψ₂ − ψ₃) = 2^p
    if isnothing(r[1].max_error)
        order = log2((r[1].ψ_max - r[2].ψ_max) / (r[2].ψ_max - r[3].ψ_max))
    else
        order = log2(r[2].max_error / r[3].max_error)
    end

    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)

    1.8 < order < 2.2 || error("observed order $order, expected 2")

    PETSc.finalize(petsclib)
end
