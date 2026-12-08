# INCLUDE IN MPI TEST
#=
  porosity_waves.jl: viscoelastic porosity waves in 1, 2 or 3 dimensions, after
  Vasilyev et al. (1998), doi:10.1029/98GL52358. Melt rises along x through a
  compacting matrix:

    ∂ϕ/∂t = −De ∂Pe/∂t − ϕᵐ Pe
    De ∂Pe/∂t = ∇·(ϕⁿ (∇Pe + eₓ)) − ϕᵐ Pe

  for the porosity ϕ and effective pressure Pe, with n = 3, m = 2, De = 100.
  ϕ = 1 and Pe = 0 at both ends in x; the lateral sides mirror the grid
  (DM_BOUNDARY_MIRROR), which gives zero flux. We start from two Gaussian
  porosity pulses.

  Backward Euler in time. Both unknowns sit at the nodes, and the flux
  ϕ̄ⁿ (∂Pe/∂x_d + δ_d1) lives on the faces, ϕ̄ the mean of the two nodes. The
  Jacobian is finite differences with a coloring of the stencil
  (-snes_fd_color).

  The same time steps are taken on N, 2N − 1 and 4N − 3 points along x, and
  ∫(ϕ − 1)² dV must converge as h² (Richardson). In 2-D and 3-D a laterally
  uniform start must also reproduce the 1-D result.

  Usage (from the examples/ directory):
    julia --project dmda/porosity_waves.jl -steps 100 -snes_monitor
    mpiexec -n 4 julia --project dmda/porosity_waves.jl -dim 2
=#
using PETSc, MPI, Printf

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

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

# ϕ̄ⁿ (∂Pe/∂x_d + δ) on the face between I and I + e_d, with δ = δ_d1 the buoyancy
function flux(u, I, e, h, δ)
    ϕ̄ = (u[1, I] + u[1, I + e]) / 2
    return ϕ̄^n * ((u[2, I + e] - u[2, I]) / h + δ)
end

unit(d, dim) = CartesianIndex(ntuple(k -> Int(k == d), dim))

# Residuals at an interior node I, from the state u and the previous state u⁰:
#   (ϕ − ϕ⁰)/Δt + De (Pe − Pe⁰)/Δt + ϕᵐ Pe
#   De (Pe − Pe⁰)/Δt − Σ_d (q_d(I) − q_d(I − e_d))/h_d + ϕᵐ Pe
function interior_residual(u, u⁰, I, h, Δt)
    ϕ, Pe = u[1, I], u[2, I]
    compaction = ϕ^m * Pe
    dPe = De * (Pe - u⁰[2, I]) / Δt
    divergence = 0.0
    for d in eachindex(h)
        e = unit(d, length(h))
        δ = d == 1 ? 1.0 : 0.0
        divergence += (flux(u, I, e, h[d], δ) - flux(u, I - e, e, h[d], δ)) / h[d]
    end

    return ((ϕ - u⁰[1, I]) / Δt + dPe + compaction, dPe - divergence + compaction)
end

# ============================================================================
#   Discretization on the DMDA
# ============================================================================
# x ∈ [−10, 50], lateral coordinates in [−3, 3]
const X0, LX, HALF_WIDTH = -10.0, 60.0, 3.0

function spacing(dm)
    N = PETSc.info(dm).global_size
    lengths = (LX, ntuple(_ -> 2HALF_WIDTH, length(N) - 1)...)
    return lengths ./ (N .- 1)
end

function coordinates(I, h)
    origin = (X0, ntuple(_ -> -HALF_WIDTH, length(h) - 1)...)
    return origin .+ (Tuple(I) .- 1) .* h
end

function residual!(F, dm, x, x⁰, Δt)
    N   = PETSc.info(dm).global_size
    h   = spacing(dm)
    own = PETSc.corners(dm)
    x_local = PETSc.global_to_local!(PETSc.local_vec(dm), dm, x)
    arrays  = (F, x_local, x⁰)
    PETSc.with_local_array!(arrays; write = (true, false, false)) do F_array, x_array, x⁰_array
        # Indexed by (unknown, global grid index); u has the ghost points too
        f  = PETSc.reshape_local_array(F_array, dm)
        u  = PETSc.reshape_local_array(x_array, dm)
        u⁰ = PETSc.reshape_local_array(x⁰_array, dm)
        for I in own.lower:own.upper
            if I[1] in (1, N[1])
                # ϕ = 1, Pe = 0 at both ends in x
                f[:, I] .= (u[1, I] - 1, u[2, I])
            else
                f[:, I] .= interior_residual(u, u⁰, I, h, Δt)
            end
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
        u = PETSc.reshape_local_array(x_array, dm)
        for I in own.lower:own.upper
            c = coordinates(I, h)
            r² = uniform ? 0.0 : sum(abs2, c[2:end]; init = 0.0)
            u[:, I] .= initial_state(c[1], r²)
        end
    end
    return x
end

# E = ∫(ϕ − 1)² dV by the trapezoid rule, over all ranks. Not ∫(ϕ − 1) dV: adding
# the two equations gives ∂ϕ/∂t = −∇·q, so the scheme conserves that one exactly.
function porosity_integral(x, dm)
    N   = PETSc.info(dm).global_size
    h   = spacing(dm)
    own = PETSc.corners(dm)
    weight(I) = prod(d -> I[d] in (1, N[d]) ? h[d] / 2 : h[d], eachindex(h))
    local_E = PETSc.with_local_array!(x; write = false) do x_array
        u = PETSc.reshape_local_array(x_array, dm)
        sum(I -> (u[1, I] - 1)^2 * weight(I), own.lower:own.upper)
    end
    return MPI.Allreduce(local_E, +, PETSc.comm(x))
end

# ============================================================================
#   Solve
# ============================================================================
# ∫(ϕ − 1)² dV after `steps` backward-Euler steps of dt on N points along x, and dim.
# uniform = true drops the lateral variation of the initial state.
function solve_porosity_waves(N; dim     = get(db, :dim, 1),
                                  steps   = get(db, :steps, 10),
                                  dt      = get(db, :dt, 0.01),
                                  uniform = false,
                                  opts...)
    1 <= dim <= 3 || throw(ArgumentError("-dim takes 1, 2 or 3, got $dim"))
    0 <  dt < Inf || throw(ArgumentError("-dt must be positive and finite, got $dt"))
    # Same spacing in every direction: the lateral width is 1/10 of the length
    (N - 1) % 10 == 0 || throw(ArgumentError("N − 1 must be a multiple of 10, got N = $N"))
    Δt = dt
    comm = MPI.COMM_WORLD

    boundaries = (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_MIRROR, PETSc.DM_BOUNDARY_MIRROR)[1:dim]
    points = (N, ntuple(_ -> (N - 1) ÷ 10 + 1, dim - 1)...)
    da = PETSc.DMDA(petsclib, comm, boundaries, points, 2;
                    stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...)

    # Colored finite-difference Jacobian
    snes = PETSc.SNES(petsclib, comm; snes_fd_color = true, snes_rtol = 1e-10, opts...)
    PETSc.set_dm!(snes, da)

    x  = PETSc.global_vec(da)
    x⁰ = PETSc.global_vec(da)
    F  = PETSc.global_vec(da)
    PETSc.set_function!(snes, F) do F, snes, x
        residual!(F, PETSc.dm(snes), x, x⁰, Δt)
    end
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
    return (; E, dim)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = get(db, :N, 121)
    r = [solve_porosity_waves(k) for k in (N, 2N - 1, 4N - 3)]
    E = [rₖ.E for rₖ in r]
    # h halves from grid to grid: (E₁ − E₂)/(E₂ − E₃) = 2^p
    order = log2((E[1] - E[2]) / (E[2] - E[3]))

    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)

    1.8 < order < 2.2 || error("observed order $order, expected 2")

    dim = r[1].dim
    if dim > 1
        # No lateral variation, no lateral flux: E is the 1-D value times the lateral area
        lateral = solve_porosity_waves(N; uniform = true).E / (2HALF_WIDTH)^(dim - 1)
        axial   = solve_porosity_waves(N; dim = 1).E
        isapprox(lateral, axial; rtol = 1e-9) ||
            error("laterally uniform E $lateral per area, 1-D gives $axial")
    end

    PETSc.finalize(petsclib)
end
