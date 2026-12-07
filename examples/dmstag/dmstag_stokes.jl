# INCLUDE IN MPI TEST
#=
  dmstag_stokes.jl: 2D incompressible Stokes flow on a staggered grid (DMStag)

    −∇·(2ηε̇) + ∇P = f,   −∇·v = 0,   ε̇ = ½(∇v + ∇vᵀ)

  on the unit square with free-slip walls. Finite differences on the staggered
  grid, rows from ForwardDiff of pointwise residuals. FGMRES with an upper Schur
  fieldsplit: Ŝ = −1/(2η) for the pressure, a Galerkin multigrid V-cycle on the
  velocity built from DMStag's coarse grids. Walkthrough: docs/src/man/dmstag_stokes.md.

  `-problem sinker` (default): a disc of radius 0.15 in the middle with ρ = 1 and
  η = contrast inside, ρ = 0 and η = 1 outside, f = −ρg ŷ with g = 1.
  `-problem mms`: the manufactured solution vx = 2π sin πx cos 2πy,
  vy = −π cos πx sin 2πy, P = cos πx cos πy, η = exp(x + y), with f from it; the run
  checks second-order convergence of the L² errors from n to 2n cells.

  Usage (from the examples/ directory):
    julia --project dmstag/dmstag_stokes.jl -n 64 -contrast 1e4 -ksp_monitor
    julia --project dmstag/dmstag_stokes.jl -problem mms -n 32
    mpiexec -n 4 julia --project dmstag/dmstag_stokes.jl -n 128

    # One GPU per rank, as in dmda/ex45.jl (`-gpu cuda` or `-gpu hip`)
    julia --project dmstag/dmstag_stokes.jl -gpu hip -n 256
=#
using PETSc, MPI, ForwardDiff
using PETSc: LibPETSc

# The command line, when this file runs as the program and not from `include`
const args = (!isinteractive() && abspath(PROGRAM_FILE) == @__FILE__) ? ARGS : String[]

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
# Vx sits on the left face, Vy on the bottom face, P in the centre, and the shear stress τxy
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

# Zero on the walls, so τxy vanishes there: the free-slip condition
η_cell(g, i, j)   = g.η(x_cell(g, i, j)...)
η_vertex(g, i, j) = on_wall(g, i, j) ? 0.0 : g.η((i - 1) * g.h, (j - 1) * g.h)

# Stresses: τxx and τyy in the cell centres, τxy on the vertices
τxx(g, vx, i, j)     = 2η_cell(g, i, j) * (vx(i + 1, j) - vx(i, j)) / g.h
τyy(g, vy, i, j)     = 2η_cell(g, i, j) * (vy(i, j + 1) - vy(i, j)) / g.h
τxy(g, vx, vy, i, j) = η_vertex(g, i, j) * ((vx(i, j) - vx(i, j - 1)) / g.h + (vy(i, j) - vy(i - 1, j)) / g.h)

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

"""
    linearize(equation, g, dm, i, j) -> entries, constant

Row (i, j) of a linear `equation`, as `stencil => coefficient` pairs, and its constant
part: the equation's value is `Σ coefficient * unknown + constant`.
The coefficients are the gradient with respect to the unknowns in `BOX`, from ForwardDiff.
A wall velocity is read as the constant 0, so its column is left out, which keeps the matrix symmetric.
"""
function linearize(equation, g, dm, i, j)
    function residual(u)
        unknown(loc, k, l) = is_wall(g, loc, k, l) ? 0.0 : u[findfirst(==((loc, k - i, l - j)), BOX)]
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

# The cells and faces this rank owns. The last rank along an axis also owns the faces on
# the upper wall: `nextra` is 1 there.
function owned(dm)
    c = PETSc.corners(dm)
    cells_i = c.lower[1]:c.upper[1]
    cells_j = c.lower[2]:c.upper[2]
    faces_i = c.lower[1]:(c.upper[1] + c.nextra[1])
    faces_j = c.lower[2]:(c.upper[2] + c.nextra[2])
    return (; cells_i, cells_j, faces_i, faces_j)
end

"""
    stokes_system(petsclib, comm, n, problem; opts...) -> dm, A, P, b

Assemble the Stokes equations of `problem` (`sinker(contrast)` or `manufactured()`) on
an `n × n` grid: the matrix `A`, the right-hand side `b`, and `P`, the matrix the
preconditioner is built from. `P` is `A` plus −1/(2η) in the pressure block, the
approximation of the Schur complement. `opts` are PETSc options for the DMStag, which
the options database overrides (`-stag_grid_x`). The caller destroys all four.
"""
function stokes_system(petsclib, comm, n, problem; opts...)
    ghosted = PETSc.DM_BOUNDARY_GHOSTED
    dm = PETSc.DMStag(petsclib, comm,
                      (ghosted, ghosted),           # boundary type
                      (n, n),                       # cells per side
                      (0, 1, 1);                    # nothing on vertices, 1 per face, 1 per cell
                      stencil_width = 1, stencil_type = PETSc.DMSTAG_STENCIL_BOX, opts...)
    n, ny = size(dm)
    n == ny || error("dmstag_stokes needs a square grid, got $n × $ny")
    A = PETSc.PetscMat(dm)
    P = PETSc.PetscMat(dm)
    b = PETSc.global_vec(dm)
    g = (; n, h = 1 / n, problem...)

    o = owned(dm)
    rows = ((VX, x_momentum, o.faces_i, o.cells_j),
            (VY, y_momentum, o.cells_i, o.faces_j),
            (PC, mass, o.cells_i, o.cells_j))
    for (loc, equation, irange, jrange) in rows, j in jrange, i in irange
        row = PETSc.stencil(dm, loc, (i, j))
        if is_wall(g, loc, i, j)
            entries, constant = [row => 1.0], 0.0
        else
            entries, constant = linearize(equation, g, dm, i, j)
        end
        PETSc.set_values!(A, dm, [row], first.(entries), last.(entries))
        loc == PC && push!(entries, row => -1 / (2η_cell(g, i, j)))
        PETSc.set_values!(P, dm, [row], first.(entries), last.(entries))
        PETSc.set_values!(b, dm, [row], [-constant])
    end

    foreach(PETSc.assemble!, (A, P, b))
    return dm, A, P, b
end

# ============================================================================
#   GPU selection (-gpu cuda or -gpu hip)
# ============================================================================
# Rank number within its node, to give each rank of a node its own GPU
function node_rank()
    MPI.Initialized() || MPI.Init()
    node = MPI.Comm_split_type(MPI.COMM_WORLD, MPI.COMM_TYPE_SHARED, 0)
    r = MPI.Comm_rank(node)
    MPI.free(node)
    return r
end

const gpu = get(PETSc.parse_options(args), :gpu, "none")
if gpu == "cuda"
    using CUDA
elseif gpu == "hip"
    using AMDGPU
elseif gpu != "none"
    error("-gpu takes cuda or hip, got $gpu")
end

# Each rank picks a GPU, and the DM gets GPU Vec and Mat types. PETSc uses the GPU
# selected here, so this comes before PETSc.initialize. The multigrid smoothers
# must run on the GPU too: Chebyshev with Jacobi instead of SOR.
if gpu == "cuda"
    CUDA.device!(node_rank() % length(CUDA.devices()))
    const gpu_options = (; dm_vec_type = "cuda", dm_mat_type = "aijcusparse")
elseif gpu == "hip"
    AMDGPU.device!(AMDGPU.devices()[node_rank() % length(AMDGPU.devices()) + 1])
    const gpu_options = (; dm_vec_type = "hip", dm_mat_type = "aijhipsparse")
else
    const gpu_options = (;)
end
const gpu_smoother = gpu == "none" ? (;) : (; fieldsplit_u_mg_levels_pc_type = "jacobi")

const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -stag_grid_x, -log_view and the like apply
PETSc.initialize(petsclib; options = args)

# ============================================================================
#   Solver
# ============================================================================
"""
    stokes_solver(dm, A, P; levels, options...) -> ksp

FGMRES with a Schur-complement fieldsplit: a geometric multigrid V-cycle with `levels`
levels for the velocity, the diagonal of `P`'s pressure block for the Schur complement.
`options` go to the KSP and override these.
"""
function stokes_solver(dm, A, P; levels, options...)
    ksp = PETSc.KSP(A, P;
        ksp_type = "fgmres",
        ksp_rtol = 1e-8,
        pc_type  = "fieldsplit",
        pc_fieldsplit_type = "schur",
        pc_fieldsplit_schur_fact_type = "upper",
        pc_fieldsplit_schur_precondition = "a11",   # the Schur approximation is P's pressure block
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
    PETSc.destroy!(velocity)                # the fieldsplit keeps its own reference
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
    PETSc.type_name(mg) === :mg && return nothing      # done at an earlier setup
    PETSc.set_type!(mg, :mg)
    LibPETSc.PCMGSetLevels(petsclib, mg, levels, C_NULL)
    LibPETSc.PCMGSetGalerkin(petsclib, mg, LibPETSc.PC_MG_GALERKIN_BOTH)

    fine = dm
    for level in (levels - 1):-1:1         # level 0 is the coarsest
        coarse = LibPETSc.DMCoarsen(petsclib, fine, PETSc.comm(dm))
        interp, scaling = LibPETSc.DMCreateInterpolation(petsclib, coarse, fine)
        fine_u   = LibPETSc.IS(PETSc.narrow(fine), VX => 0, VY => 0)
        coarse_u = LibPETSc.IS(PETSc.narrow(coarse), VX => 0, VY => 0)
        interp_u = LibPETSc.MatCreateSubMatrix(petsclib, interp, fine_u, coarse_u, LibPETSc.MAT_INITIAL_MATRIX)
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
    if haskey(gpu_options, :dm_mat_type)
        device = LibPETSc.MatConvert(petsclib, interp, gpu_options.dm_mat_type, LibPETSc.MAT_INITIAL_MATRIX)
        LibPETSc.PCMGSetInterpolation(petsclib, mg, level, device)
        PETSc.destroy!(device)
    else
        LibPETSc.PCMGSetInterpolation(petsclib, mg, level, interp)
    end
    return nothing
end

# ============================================================================
#   Solution
# ============================================================================
"""
    owned_fields(dm, x, h) -> (; Vx, Vy, P, div)

The owned Vx, Vy and P of the global vector `x`, as host matrices over the faces and
cells of `owned(dm)`, and the discrete divergence ∇·v in the owned cells of width `h`.
"""
function owned_fields(dm, x, h)
    xl = PETSc.local_vec(dm)
    PETSc.global_to_local!(xl, dm, x; mode = PETSc.INSERT_VALUES)
    o = owned(dm)
    fields = PETSc.with_field_views!(dm, xl; fields = (VX => 0, VY => 0, PC => 0), write = false, memtype = :host) do (Vx, Vy, P)
        (Vx  = [Vx[i, j] for i in o.faces_i, j in o.cells_j],
         Vy  = [Vy[i, j] for i in o.cells_i, j in o.faces_j],
         P   = [P[i, j] for i in o.cells_i, j in o.cells_j],
         div = [(Vx[i + 1, j] - Vx[i, j] + Vy[i, j + 1] - Vy[i, j]) / h for i in o.cells_i, j in o.cells_j])
    end
    PETSc.destroy!(xl)
    return fields
end

"""
    l2_errors(dm, sol, exact, h, comm) -> (; vx, vy, P)

The L² errors ‖u − u_exact‖ ≈ h (Σ e²)^½ of the owned fields `sol` against `exact`.
Both pressures have their mean removed first, since only pressure differences are
determined.
"""
function l2_errors(dm, sol, exact, h, comm)
    o = owned(dm)
    n = size(dm)[1]
    Vx = [exact.vx((i - 1) * h, (j - 0.5) * h) for i in o.faces_i, j in o.cells_j]
    Vy = [exact.vy((i - 0.5) * h, (j - 1) * h) for i in o.cells_i, j in o.faces_j]
    P  = [exact.P((i - 0.5) * h, (j - 0.5) * h) for i in o.cells_i, j in o.cells_j]

    # mean(P − P_exact) over all n² cells
    shift = MPI.Allreduce(sum(sol.P - P), +, comm) / n^2

    l2(e) = h * sqrt(MPI.Allreduce(sum(abs2, e), +, comm))
    return (; vx = l2(sol.Vx - Vx), vy = l2(sol.Vy - Vy), P = l2(sol.P .- shift - P))
end

# ============================================================================
#   Solve
# ============================================================================
toint(n)   = n isa Integer ? Int(n) : parse(Int, n)
tofloat(x) = x isa Real ? Float64(x) : parse(Float64, x)

# Multigrid levels: halve the grid while it stays even and at least 8 cells per side
default_levels(n) = iseven(n) && n ≥ 16 ? 1 + default_levels(n ÷ 2) : 1

"""
    solve_stokes(; n = 32, problem = "sinker", contrast = 1e4, levels = nothing, opts...)

Solve the Stokes problem `"sinker"` or `"mms"` on an `n × n` grid; `opts` are PETSc
options for the DMStag and the KSP. Numbers may be given as strings, as on the command line.
`levels = nothing` halves the grid down to 8 cells per side or an odd count.
Returns `(; n, iterations, max_v, max_div, errors)`: the largest |v|, the largest
|∇·v| h / max|v| over the cells, and the L² errors `(; vx, vy, P)` for `"mms"`
(`nothing` for `"sinker"`).
"""
function solve_stokes(; n = 32, problem = "sinker", contrast = 1e4, levels = nothing, opts...)
    comm = MPI.COMM_WORLD
    setup = problem == "sinker" ? sinker(tofloat(contrast)) :
            problem == "mms"    ? manufactured() :
            error("-problem takes sinker or mms, got $problem")
    opts = (; opts..., gpu_options...)
    dm, A, P, b = stokes_system(petsclib, comm, toint(n), setup; opts...)
    n = size(dm)[1]
    levels = isnothing(levels) ? default_levels(n) : toint(levels)

    ksp = stokes_solver(dm, A, P; levels, opts...)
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

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    params = (;
        n        = get(db, :n, 32),
        problem  = get(db, :problem, "sinker"),
        contrast = get(db, :contrast, 1e4),
        levels   = get(db, :levels, nothing),
    )
    rank0 = MPI.Comm_rank(MPI.COMM_WORLD) == 0
    r = solve_stokes(; opts..., params...)
    rank0 && println("$(r.n)² cells: $(r.iterations) FGMRES iterations, max |v| = $(r.max_v), max |∇·v| h/max|v| = $(r.max_div)")
    r.max_div < 1e-6 || error("dmstag_stokes: the velocity is not divergence free, max |∇·v| h/max|v| = $(r.max_div)")

    # Second order: the L² errors drop by 4 from n to 2n cells
    if params.problem == "mms"
        r2 = solve_stokes(; opts..., params..., n = 2r.n)
        orders = map((e, e2) -> log2(e / e2), r.errors, r2.errors)
        rank0 && println("L² errors at $(r.n)²: $(r.errors)\nobserved orders to $(r2.n)²: $orders")
        all(o -> 1.8 < o < 2.3, orders) || error("dmstag_stokes: observed orders $orders, expected 2")
    end
    PETSc.finalize(petsclib)
end
