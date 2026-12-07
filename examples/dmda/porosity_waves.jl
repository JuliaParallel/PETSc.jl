# INCLUDE IN MPI TEST
#=
  porosity_waves.jl: viscoelastic porosity waves in 1, 2 or 3 dimensions
  The equations of Vasilyev et al. (1998), doi:10.1029/98GL52358, for melt
  rising through a compacting matrix, with gravity along x:

    ∂ϕ/∂t = −De ∂Pe/∂t − ϕᵐ Pe
    De ∂Pe/∂t = ∇·(ϕⁿ (∇Pe + eₓ)) − ϕᵐ Pe
  for the porosity ϕ and the effective pressure Pe, with n = 3, m = 2 and the
  Deborah number De = 100. ϕ = 1 and Pe = 0 at both ends in x; the lateral
  sides have zero flux. The initial state is two Gaussian porosity pulses.

  Backward Euler in time. In space, central differences on a DMDA with both
  unknowns at the nodes and the flux ϕ̄ⁿ (∂Pe/∂x_d + δ_d1) at the faces between
  nodes, ϕ̄ the mean of the two nodes. The lateral sides mirror the grid
  (DM_BOUNDARY_MIRROR), which gives zero flux. The Jacobian comes from finite
  differences with a coloring of the stencil (-snes_fd_color).

  Oracle: the spatial error is O(h²). Each run takes the same time steps on
  N, 2N − 1 and 4N − 3 points along x (and matching lateral points), and the
  integrals ∫(ϕ − 1)² dV converge as h² in Richardson form. In 2-D and 3-D a laterally
  uniform initial state must also give the 1-D solution.

  Usage (from the examples/ directory):
    julia --project dmda/porosity_waves.jl -steps 100 -snes_monitor
    mpiexec -n 4 julia --project dmda/porosity_waves.jl -dim 2
=#
using PETSc, MPI, Printf, OffsetArrays

# ============================================================================
#   Physics
# ============================================================================
const n, m, De = 3, 2, 100.0

# Two Gaussian pulses of width λ = 1 in ϕ at x = 0 and x = 40, with
# Pe = −(ϕ − 1)/De. `r²` is the squared lateral distance from the axis.
function initial_state(x, r²)
    pulse = 8exp(-(x^2 + r²)) + exp(-((x - 40)^2 + r²))
    return (1 + pulse, -pulse / De)
end

# ϕ̄ⁿ (∂Pe/∂x_d + δ_d1) on the face between I and I + e_d
flux(u, I, e, h, gravity) = ((u[1, I] + u[1, I + e]) / 2)^n * ((u[2, I + e] - u[2, I]) / h + gravity)

# Residuals at an interior node I, from the state u and the previous state u⁰:
#   (ϕ − ϕ⁰)/Δt + De (Pe − Pe⁰)/Δt + ϕᵐ Pe
#   De (Pe − Pe⁰)/Δt − Σ_d (q_d(I) − q_d(I − e_d))/h_d + ϕᵐ Pe
function interior_residual(u, u⁰, I, h, Δt)
    ϕ, Pe = u[1, I], u[2, I]
    compaction = ϕ^m * Pe
    dPe = De * (Pe - u⁰[2, I]) / Δt
    e = ntuple(d -> CartesianIndex(ntuple(k -> Int(k == d), length(h))), length(h))
    divergence = sum(d -> (flux(u, I, e[d], h[d], d == 1) - flux(u, I - e[d], e[d], h[d], d == 1)) / h[d], eachindex(h))
    return ((ϕ - u⁰[1, I]) / Δt + dPe + compaction, dPe - divergence + compaction)
end

# ============================================================================
#   Discretization on the DMDA
# ============================================================================
# x ∈ [−10, 50], lateral coordinates in [−3, 3]
const X0, LX, HALF_WIDTH = -10.0, 60.0, 3.0

# The values of a local array with 2 unknowns per point, indexed by (unknown, grid index)
grid_array(a, box) = OffsetArray(reshape(a, 2, Tuple(box.size)...), 0, (Tuple(box.lower) .- 1)...)

spacing(dm) = (LX, ntuple(_ -> 2HALF_WIDTH, length(PETSc.info(dm).global_size) - 1)...) ./ (PETSc.info(dm).global_size .- 1)
coordinates(I, h) = (X0, ntuple(_ -> -HALF_WIDTH, length(h) - 1)...) .+ (Tuple(I) .- 1) .* h

function residual!(F, dm, x, x⁰, Δt)
    N, h = PETSc.info(dm).global_size, spacing(dm)
    own = PETSc.corners(dm)
    x_local = PETSc.global_to_local!(PETSc.local_vec(dm), dm, x)
    PETSc.with_local_array!((F, x_local, x⁰); write = (true, false, false)) do F_array, x_array, x⁰_array
        f = grid_array(F_array, own)
        u = grid_array(x_array, PETSc.ghost_corners(dm))
        u⁰ = grid_array(x⁰_array, own)
        for I in own.lower:own.upper
            # ϕ = 1, Pe = 0 at both ends in x
            f[:, I] .= I[1] in (1, N[1]) ? (u[1, I] - 1, u[2, I]) : interior_residual(u, u⁰, I, h, Δt)
        end
    end
    PETSc.destroy!(x_local)
    return F
end

# The initial state; `uniform` drops the lateral dependence
function set_initial_state!(x, dm; uniform)
    h = spacing(dm)
    own = PETSc.corners(dm)
    PETSc.with_local_array!(x; read = false) do x_array
        u = grid_array(x_array, own)
        for I in own.lower:own.upper
            c = coordinates(I, h)
            u[:, I] .= initial_state(c[1], uniform ? 0.0 : sum(abs2, c[2:end]; init = 0.0))
        end
    end
    return x
end

# E = ∫(ϕ − 1)² dV by the trapezoid rule, over all ranks. Not ∫(ϕ − 1) dV: adding
# the two equations gives ∂ϕ/∂t = −∇·q, so the scheme conserves that one exactly.
function porosity_integral(x, dm)
    N, h = PETSc.info(dm).global_size, spacing(dm)
    own = PETSc.corners(dm)
    weight(I) = prod(d -> I[d] in (1, N[d]) ? h[d] / 2 : h[d], eachindex(h))
    local_E = PETSc.with_local_array!(x; write = false) do x_array
        u = grid_array(x_array, own)
        sum(I -> (u[1, I] - 1)^2 * weight(I), own.lower:own.upper)
    end
    return MPI.Allreduce(local_E, +, PETSc.comm(x))
end

# ============================================================================
#   Solve
# ============================================================================
const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -snes_monitor and the like apply
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

toint(n) = n isa Integer ? Int(n) : parse(Int, n)
toreal(a) = a isa Real ? Float64(a) : parse(Float64, a)

# Jacobian by colored finite differences; a solve that fails stops the run
const DEFAULT_SNES = (snes_fd_color = nothing, snes_error_if_not_converged = nothing, snes_rtol = "1e-10")

"""
    solve_porosity_waves(N = 121; dim = 1, steps = 10, dt = 0.01, uniform = false, opts...)

Take `steps` backward-Euler steps of size `dt` on `N` points along x (`N − 1` a multiple of 10);
`opts` are PETSc options for the DMDA and the SNES.
`uniform` starts from a laterally uniform state.
Returns `(; N, M, newton)`, with `E` = ∫(ϕ − 1)² dV and the total number of Newton iterations.
"""
function solve_porosity_waves(N = 121; dim = 1, steps = 10, dt = 0.01, uniform = false, opts...)
    N, dim, steps, Δt = toint(N), toint(dim), toint(steps), toreal(dt)
    1 <= dim <= 3 || throw(ArgumentError("-dim takes 1, 2 or 3, got $dim"))
    # Same spacing in every direction: 2 HALF_WIDTH / LX = 1/10 of the points
    (N - 1) % 10 == 0 || throw(ArgumentError("-N − 1 must be a multiple of 10, got N = $N"))
    0 < Δt < Inf || throw(ArgumentError("-dt must be positive and finite, got $Δt"))
    comm = MPI.COMM_WORLD
    opts = merge(DEFAULT_SNES, NamedTuple(opts))

    boundaries = (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_MIRROR, PETSc.DM_BOUNDARY_MIRROR)[1:dim]
    points = (N, ntuple(_ -> (N - 1) ÷ 10 + 1, dim - 1)...)
    da = PETSc.DMDA(petsclib, comm, boundaries, points, 2;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...)
    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, da)

    x, x⁰, F = PETSc.global_vec(da), PETSc.global_vec(da), PETSc.global_vec(da)
    PETSc.set_function!((F, snes, x) -> (residual!(F, PETSc.dm(snes), x, x⁰, Δt); 0), snes, F)
    set_initial_state!(x, da; uniform)

    newton = 0
    for _ in 1:steps
        copyto!(x⁰, x)
        PETSc.solve!(x, snes)
        newton += PETSc.iteration_number(snes)
    end
    E = porosity_integral(x, da)
    if MPI.Comm_rank(comm) == 0
        @printf("%d-D, N = %d%s: %d steps, %d Newton iterations, ∫(ϕ − 1)² dV = %.10f\n",
            dim, N, uniform ? " (uniform)" : "", steps, newton, E)
    end
    foreach(PETSc.destroy!, (x, x⁰, F, snes, da))
    return (; N, E, newton)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    N = toint(get(db, :N, 121))
    dim = toint(get(db, :dim, 1))
    params = (; dim, steps = get(db, :steps, 10), dt = get(db, :dt, 0.01))
    r = [solve_porosity_waves(k; opts..., params...) for k in (N, 2N - 1, 4N - 3)]
    # h halves from one grid to the next: (E₁ − E₂)/(E₂ − E₃) = 2^p
    order = log2((r[1].E - r[2].E) / (r[2].E - r[3].E))
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)
    1.8 < order < 2.2 || error("observed order $order, expected 2")
    if dim > 1
        # Without lateral variation the lateral fluxes vanish: E is the 1-D one
        # times the lateral area
        lateral = solve_porosity_waves(N; opts..., params..., uniform = true).E / (2HALF_WIDTH)^(dim - 1)
        axial = solve_porosity_waves(N; opts..., params..., dim = 1).E
        isapprox(lateral, axial; rtol = 1e-9) || error("laterally uniform E $lateral per area, 1-D gives $axial")
    end
    PETSc.finalize(petsclib)
end
