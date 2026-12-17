# INCLUDE IN MPI TEST
#=
  dmstag_stokes.jl: 2D incompressible Stokes flow on a staggered grid (DMStag),

    −∇·(2ηε̇) + ∇P = f,   −∇·v = 0,   ε̇ = ½(∇v + ∇vᵀ)

  on the unit square with free-slip walls. Each matrix row is the gradient of a
  pointwise residual, taken with ForwardDiff. The solver is FGMRES with an upper
  Schur fieldsplit, −1/(2η) as the pressure Schur approximation and a Galerkin
  multigrid V-cycle on the velocity built from DMStag's coarse grids.
  docs/src/guide/dmstag_stokes.md walks through the code.

  -problem sinker (default) is a disc of radius 0.15 in the middle, ρ = 1 and
  η = contrast inside, ρ = 0 and η = 1 outside, f = −ρ ŷ. -problem mms is the
  manufactured solution vx = 2π sin πx cos 2πy, vy = −π cos πx sin 2πy,
  P = cos πx cos πy with η = exp(x + y).

  The run fails if the velocity isn't divergence free to 1e-6 (relative), and
  for mms if the L² errors don't drop by 4 from n to 2n cells.

  Usage (from the examples/ directory):
    julia --project dmstag/dmstag_stokes.jl -n 64 -contrast 1e4 -ksp_monitor
    julia --project dmstag/dmstag_stokes.jl -problem mms -n 32
    mpiexec -n 4 julia --project dmstag/dmstag_stokes.jl -n 128
    julia --project dmstag/dmstag_stokes.jl -gpu hip -n 256
=#
using PETSc, MPI, ForwardDiff
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

# Defines gpu, backend and gpu_options() from -gpu
include(joinpath(@__DIR__, "..", "shared", "gpu.jl"))

# The multigrid smoothers must run on the GPU too: Chebyshev with Jacobi instead of SOR
const gpu_smoother = gpu == "none" ? (;) : (; fieldsplit_u_mg_levels_pc_type = "jacobi")

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

# ============================================================================
#   Physics
# ============================================================================
# The sinker: body force f = (0, −ρg) with g = 1
in_disc(x, y) = (x - 0.5)^2 + (y - 0.5)^2 < 0.15^2
sinker(contrast) = (η  = (x, y) -> in_disc(x, y) ? contrast : 1.0,
                    fx = (x, y) -> 0.0,
                    fy = (x, y) -> in_disc(x, y) ? -1.0 : 0.0,
                    exact = nothing)

# The manufactured solution. v = (∂ψ/∂y, −∂ψ/∂x) with ψ = sin πx sin 2πy is divergence
# free, and vₙ = 0 and τxy = 0 on the walls.
v_mms(x) = [2π * sin(π * x[1]) * cos(2π * x[2]), -π * cos(π * x[1]) * sin(2π * x[2])]
P_mms(x) = cos(π * x[1]) * cos(π * x[2])
η_mms(x) = exp(x[1] + x[2])

# τ = 2η ε̇ = η(∇v + ∇vᵀ), flattened column-major: (τxx, τyx, τxy, τyy)
function τ_mms(x)
    L = ForwardDiff.jacobian(v_mms, x)
    return vec(η_mms(x) * (L + L'))
end

# f = −∇·τ + ∇P
function f_mms(x)
    D = ForwardDiff.jacobian(τ_mms, x)
    divτ = [D[1, 1] + D[3, 2], D[2, 1] + D[4, 2]]
    return ForwardDiff.gradient(P_mms, x) - divτ
end

manufactured() = (η  = (x, y) -> η_mms((x, y)),
                  fx = (x, y) -> f_mms([x, y])[1],
                  fy = (x, y) -> f_mms([x, y])[2],
                  exact = (vx = (x, y) -> v_mms((x, y))[1],
                           vy = (x, y) -> v_mms((x, y))[2],
                           P  = (x, y) -> P_mms((x, y))))

# ============================================================================
#   Discretization
# ============================================================================
# Where the unknowns of cell (i, j) live:
#
#              Vy(i,j+1)
#         +-------↑-------+
#         |               |
#   Vx(i,j) →   P(i,j)    → Vx(i+1,j)
#         |               |
#         +-------↑-------+
#    (i,j)     Vy(i,j)
#
# Vx sits on the left face, Vy on the bottom face, P in the center, and the shear stress τxy
# on the lower-left vertex. With n cells per side, Vx runs to i = n + 1 and Vy to j = n + 1.
const VX = LibPETSc.DMSTAG_LEFT
const VY = LibPETSc.DMSTAG_DOWN
const PC = LibPETSc.DMSTAG_ELEMENT

# Coordinates of the unknowns, with h the cell width
x_vx(g, i, j) = ((i - 1) * g.h, (j - 0.5) * g.h)
x_vy(g, i, j) = ((i - 0.5) * g.h, (j - 1) * g.h)
x_cell(g, i, j) = ((i - 0.5) * g.h, (j - 0.5) * g.h)

on_wall(g, i, j) = i in (1, g.n + 1) || j in (1, g.n + 1)

# Each equation is the residual of one row, written with the unknowns as functions
# vx(i, j), vy(i, j) and p(i, j). `g` holds the grid (n cells per side of width h)
# and the problem (η, fx, fy).

η_cell(g, i, j) = g.η(x_cell(g, i, j)...)

# Zero on the walls, so τxy vanishes there: the free-slip condition
η_vertex(g, i, j) = on_wall(g, i, j) ? 0.0 : g.η((i - 1) * g.h, (j - 1) * g.h)

# Stresses: τxx and τyy in the cell centers, τxy on the vertices
τxx(g, vx, i, j)     = 2η_cell(g, i, j) * (vx(i + 1, j) - vx(i, j)) / g.h
τyy(g, vy, i, j)     = 2η_cell(g, i, j) * (vy(i, j + 1) - vy(i, j)) / g.h
τxy(g, vx, vy, i, j) = η_vertex(g, i, j) * ((vx(i, j) - vx(i, j - 1)) / g.h +
                                             (vy(i, j) - vy(i - 1, j)) / g.h)

# x momentum at Vx(i, j): −∂τxx/∂x − ∂τxy/∂y + ∂P/∂x − fx = 0
x_momentum(g, vx, vy, p, i, j) =
    -(τxx(g, vx, i, j) - τxx(g, vx, i - 1, j)) / g.h -
     (τxy(g, vx, vy, i, j + 1) - τxy(g, vx, vy, i, j)) / g.h +
     (p(i, j) - p(i - 1, j)) / g.h - g.fx(x_vx(g, i, j)...)

# y momentum at Vy(i, j): −∂τxy/∂x − ∂τyy/∂y + ∂P/∂y − fy = 0
y_momentum(g, vx, vy, p, i, j) =
    -(τxy(g, vx, vy, i + 1, j) - τxy(g, vx, vy, i, j)) / g.h -
     (τyy(g, vy, i, j) - τyy(g, vy, i, j - 1)) / g.h +
     (p(i, j) - p(i, j - 1)) / g.h - g.fy(x_vy(g, i, j)...)

# Mass in cell (i, j): −∂Vx/∂x − ∂Vy/∂y = 0
mass(g, vx, vy, p, i, j) = -(vx(i + 1, j) - vx(i, j)) / g.h - (vy(i, j + 1) - vy(i, j)) / g.h

# The wall-normal velocities, which are zero
is_wall(g, loc, i, j) = (loc == VX && i in (1, g.n + 1)) || (loc == VY && j in (1, g.n + 1))

# The unknowns a row can reach: each field in the 3×3 box of cells around the row's cell
const BOX = [(loc, di, dj) for loc in (VX, VY, PC) for dj in -1:1 for di in -1:1]

# Row (i, j) of a linear `equation` as `stencil => coefficient` pairs plus its
# constant part, the coefficients being the ForwardDiff gradient over BOX. Wall
# velocities are read as the constant 0, so their columns drop out and the matrix
# stays symmetric.
function linearize(equation, g, dm, i, j)
    function residual(u)
        function unknown(loc, k, l)
            is_wall(g, loc, k, l) && return 0.0
            return u[findfirst(==((loc, k - i, l - j)), BOX)]
        end
        vx(k, l) = unknown(VX, k, l)
        vy(k, l) = unknown(VY, k, l)
        p( k, l) = unknown(PC, k, l)
        return equation(g, vx, vy, p, i, j)
    end
    u0 = zeros(length(BOX))
    coefficients = ForwardDiff.gradient(residual, u0)
    entries = [PETSc.stencil(dm, loc, (i + di, j + dj)) => c
               for ((loc, di, dj), c) in zip(BOX, coefficients) if c != 0]
    return entries, residual(u0)
end

# The DMStag, A, b, and the preconditioning matrix P for `problem` (sinker(contrast)
# or manufactured()) on n × n cells. P is A plus −1/(2η) in the pressure block,
# the Schur complement approximation. `opts` go to the DMStag.
function stokes_system(petsclib, comm, n, problem; opts...)
    ghosted = PETSc.DM_BOUNDARY_GHOSTED
    dm = PETSc.DMStag(petsclib, comm,
                      (ghosted, ghosted),           # boundary type
                      (n, n),                       # cells per side
                      (0, 1, 1);                    # nothing on vertices, 1 per face, 1 per cell
                      stencil_width = 1, stencil_type = PETSc.DMSTAG_STENCIL_BOX, opts...)

    # -stag_grid_x and -stag_grid_y override n
    n, ny = size(dm)
    n == ny || error("dmstag_stokes needs a square grid, got $n × $ny")
    A = PETSc.PetscMat(dm)
    P = PETSc.PetscMat(dm)
    b = PETSc.global_vec(dm)
    g = (; n, h = 1 / n, problem...)

    # The face range along an axis is the vertex range: the last rank owns the upper wall
    (; center, vertex) = PETSc.global_indices(dm)
    rows = ((VX, x_momentum, vertex.x, center.y),
            (VY, y_momentum, center.x, vertex.y),
            (PC, mass,       center.x, center.y))
    for (loc, equation, irange, jrange) in rows, j in jrange, i in irange
        row = PETSc.stencil(dm, loc, (i, j))
        if is_wall(g, loc, i, j)
            entries, constant = [row => 1.0], 0.0
        else
            entries, constant = linearize(equation, g, dm, i, j)
        end
        PETSc.set_values!(A, dm, [row], first.(entries), last.(entries))
        if loc == PC
            push!(entries, row => -1 / (2η_cell(g, i, j)))
        end
        PETSc.set_values!(P, dm, [row], first.(entries), last.(entries))
        PETSc.set_values!(b, dm, [row], [-constant])
    end

    foreach(PETSc.assemble!, (A, P, b))
    return dm, A, P, b
end

# ============================================================================
#   Solver
# ============================================================================
# FGMRES with a Schur fieldsplit: a geometric multigrid V-cycle on `levels` levels
# for the velocity, Jacobi on P's pressure block for the Schur complement.
# `options` go to the KSP and override these.
function stokes_solver(dm, A, P; levels, options...)
    ksp = PETSc.KSP(A, P;
        ksp_type = "fgmres",
        ksp_rtol = 1e-8,
        pc_type  = "fieldsplit",
        pc_fieldsplit_type = "schur",
        pc_fieldsplit_schur_fact_type = "upper",
        # The Schur approximation is P's pressure block
        pc_fieldsplit_schur_precondition = "a11",
        fieldsplit_u_ksp_type = "preonly",
        fieldsplit_p_ksp_type = "preonly",
        fieldsplit_p_pc_type = "jacobi",
        gpu_smoother...,
        options...)

    # The options are applied at the first solve, and `set_fieldsplit_is!` needs the type now
    PETSc.set_type!(PETSc.pc(ksp), :fieldsplit)

    velocity = LibPETSc.IS(dm, VX => 0, VY => 0)
    pressure = LibPETSc.IS(dm, PC => 0)

    # In a closed box only pressure differences are determined: tell the pressure split
    PETSc.compose_constant_nullspace!(pressure)
    PETSc.set_fieldsplit_is!(PETSc.pc(ksp), "u", velocity)
    PETSc.set_fieldsplit_is!(PETSc.pc(ksp), "p", pressure)
    # The fieldsplit keeps its own references
    PETSc.destroy!(velocity)
    PETSc.destroy!(pressure)

    # The velocity split's solver exists only once the fieldsplit has been set up
    PETSc.set_post_setup!(PETSc.pc(ksp)) do fieldsplit
        velocity_multigrid!(fieldsplit, dm, levels)
    end
    return ksp
end

# Geometric multigrid on the velocity block. Each level's interpolation is DMStag's,
# cut down to the velocity unknowns; the coarse operators are Galerkin, RᵀAR.
function velocity_multigrid!(fieldsplit, dm, levels)
    _, split_ksps = LibPETSc.PCFieldSplitGetSubKSP(petsclib, fieldsplit)
    mg = PETSc.pc(split_ksps[1])
    # Done at an earlier setup
    PETSc.type_name(mg) === :mg && return nothing
    PETSc.set_type!(mg, :mg)
    LibPETSc.PCMGSetLevels(petsclib, mg, levels, C_NULL)
    LibPETSc.PCMGSetGalerkin(petsclib, mg, LibPETSc.PC_MG_GALERKIN_BOTH)

    fine = dm
    # Level 0 is the coarsest
    for level in (levels - 1):-1:1
        coarse = LibPETSc.DMCoarsen(petsclib, fine, PETSc.comm(dm))
        interp, scaling = LibPETSc.DMCreateInterpolation(petsclib, coarse, fine)
        fine_u   = LibPETSc.IS(PETSc.narrow(fine), VX => 0, VY => 0)
        coarse_u = LibPETSc.IS(PETSc.narrow(coarse), VX => 0, VY => 0)
        # Keep the velocity rows and columns only
        interp_u = LibPETSc.MatCreateSubMatrix(petsclib, interp, fine_u, coarse_u,
                                               LibPETSc.MAT_INITIAL_MATRIX)
        set_interpolation!(mg, level, interp_u)
        foreach(PETSc.destroy!, (interp_u, coarse_u, fine_u, scaling, interp))
        fine === dm || PETSc.destroy!(fine)
        fine = coarse
    end
    fine === dm || PETSc.destroy!(fine)

    # Let -fieldsplit_u_mg_* options reach the levels just made
    LibPETSc.PCSetFromOptions(petsclib, mg)
    return nothing
end

# The interpolation of one level, as a GPU matrix when the DM has one
function set_interpolation!(mg, level, interp)
    if gpu == "none"
        LibPETSc.PCMGSetInterpolation(petsclib, mg, level, interp)
    else
        mat_type = gpu_options().dm_mat_type
        device = LibPETSc.MatConvert(petsclib, interp, mat_type, LibPETSc.MAT_INITIAL_MATRIX)
        LibPETSc.PCMGSetInterpolation(petsclib, mg, level, device)
        PETSc.destroy!(device)
    end
    return nothing
end

# ============================================================================
#   Solution
# ============================================================================
# This rank's Vx, Vy and P from the global vector x as host matrices, and ∇·v in
# its cells
function owned_fields(dm, x, h)
    xl = PETSc.local_vec(dm)
    PETSc.global_to_local!(xl, dm, x; mode = PETSc.INSERT_VALUES)
    (; center, vertex) = PETSc.global_indices(dm)
    fields = (VX => 0, VY => 0, PC => 0)
    sol = PETSc.with_field_views!(dm, xl; fields, write = false, memtype = :host) do (Vx, Vy, P)
        divergence(i, j) = (Vx[i + 1, j] - Vx[i, j] + Vy[i, j + 1] - Vy[i, j]) / h
        (Vx  = [Vx[i, j] for i in vertex.x, j in center.y],
         Vy  = [Vy[i, j] for i in center.x, j in vertex.y],
         P   = [P[i, j]  for i in center.x, j in center.y],
         div = [divergence(i, j) for i in center.x, j in center.y])
    end
    PETSc.destroy!(xl)
    return sol
end

# L² errors h (Σ e²)^½ of the fields against `exact`. Only pressure differences
# are determined, so the pressure error has its mean removed.
function l2_errors(dm, sol, exact, h, comm)
    (; center, vertex) = PETSc.global_indices(dm)
    n = size(dm)[1]
    Vx = [exact.vx((i - 1  ) * h, (j - 0.5) * h) for i in vertex.x, j in center.y]
    Vy = [exact.vy((i - 0.5) * h, (j - 1  ) * h) for i in center.x, j in vertex.y]
    P  = [exact.P( (i - 0.5) * h, (j - 0.5) * h) for i in center.x, j in center.y]

    # mean(P − P_exact) over all n² cells
    shift = MPI.Allreduce(sum(sol.P - P), +, comm) / n^2

    l2(e) = h * sqrt(MPI.Allreduce(sum(abs2, e), +, comm))
    return (; vx = l2(sol.Vx - Vx), vy = l2(sol.Vy - Vy), P = l2(sol.P .- shift - P))
end

# ============================================================================
#   Solve
# ============================================================================
# Multigrid levels: halve the grid while it stays even and at least 8 cells per side
function default_levels(n)
    levels = 1
    while iseven(n) && n ≥ 16
        n ÷= 2
        levels += 1
    end
    return levels
end

# Returns the iteration count, max |v|, the largest |∇·v| h / max|v|, and for mms
# the L² errors (vx, vy, P)
function solve_stokes(; n        = get(db, :n, 32),
                        problem  = get(db, :problem, "sinker"),
                        contrast = get(db, :contrast, 1e4),
                        opts...)
    problem in ("sinker", "mms") ||
        throw(ArgumentError("-problem takes sinker or mms, got $problem"))
    comm = MPI.COMM_WORLD

    setup = problem == "sinker" ? sinker(contrast) : manufactured()
    dm, A, P, b = stokes_system(petsclib, comm, n, setup; opts..., gpu_options()...)
    # -stag_grid_x can change n
    n = size(dm)[1]

    ksp = stokes_solver(dm, A, P; levels = get(db, :levels, default_levels(n)), opts...)
    x = PETSc.global_vec(dm)
    PETSc.solve!(x, ksp, b)
    iterations = PETSc.iteration_number(ksp)

    sol = owned_fields(dm, x, 1 / n)
    max_v = MPI.Allreduce(max(maximum(abs, sol.Vx), maximum(abs, sol.Vy)), max, comm)
    max_div = MPI.Allreduce(maximum(abs, sol.div), max, comm) / n / max_v
    errors = isnothing(setup.exact) ? nothing : l2_errors(dm, sol, setup.exact, 1 / n, comm)

    foreach(PETSc.destroy!, (ksp, x, b, P, A, dm))
    return (; n, iterations, max_v, max_div, errors)
end

if abspath(PROGRAM_FILE) == @__FILE__
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    r = solve_stokes()

    if rank0
        println("$(r.n)² cells: $(r.iterations) FGMRES iterations, max |v| = $(r.max_v)")
        println("max |∇·v| h/max|v| = $(r.max_div)")
    end

    r.max_div < 1e-6 ||
        error("the velocity is not divergence free, max |∇·v| h/max|v| = $(r.max_div)")

    if !isnothing(r.errors)
        r2 = solve_stokes(; n = 2r.n)
        orders = map((e, e2) -> log2(e / e2), r.errors, r2.errors)

        if rank0
            println("L² errors at $(r.n)²: $(r.errors)")
            println("observed orders to $(r2.n)²: $orders")
        end

        all(o -> 1.8 < o < 2.3, orders) || error("observed orders $orders, expected 2")
    end

    PETSc.finalize(petsclib)
end
