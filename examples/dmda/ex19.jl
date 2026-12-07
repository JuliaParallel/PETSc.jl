# INCLUDE IN MPI TEST
#=
  ex19.jl: 2-D driven cavity in the velocity–vorticity–temperature formulation
  Port of PETSc snes/tutorials/ex19.c

  On the unit square, with the unknowns (u, v, ω, T) at every grid point:
    −∇²u − ∂ω/∂y            = 0
    −∇²v + ∂ω/∂x            = 0
    −∇²ω + u·∇ω − Gr ∂T/∂x  = 0
    −∇²T + Pr u·∇T          = 0
  5-point finite differences, with first-order upwinding for u·∇. All walls are
  no-slip, and the top lid moves with u = lid. The left wall is cold (T = 0), the
  right one hot (T = 1 when Gr > 0), top and bottom are insulated, and ω follows
  from no-slip at each wall. Newton's method, with a Jacobian from finite
  differences and a coloring of the stencil.

  The residual is a KernelAbstractions kernel, so it runs on the CPU or the GPU.
  On the finest grid the Jacobian values come from the same kernel, on the device;
  coarser multigrid levels use PETSc's own coloring, on the host.

  Oracle: with ex19.c's defaults (25 × 25 grid, lid = 1/(25·25), Pr = Gr = 1) the
  initial residual norm is 0.0406612 and Newton converges in 2 iterations, as in
  PETSc's reference output snes/tutorials/output/ex19_1.out, on any number of ranks.
  On ex19.c's 4 × 4 grid Newton also takes 2 iterations on 4 ranks.

  Usage (from the examples/ directory):
    mpiexec -n 4 julia --project dmda/ex19.jl -snes_monitor -snes_converged_reason

    # Multigrid with Chebyshev/Jacobi smoothers, with PETSc's log
    mpiexec -n 4 julia --project dmda/ex19.jl -da_grid_x 257 -da_grid_y 257 \
        -pc_type mg -pc_mg_levels 4 -mg_levels_ksp_type chebyshev \
        -mg_levels_pc_type jacobi -snes_monitor -log_view

    # One GPU per rank: PETSc built with CUDA (e.g. PETSc.set_library!(:cuda)) and
    # CUDA.jl, or `-gpu hip` with HIP and AMDGPU.jl
    julia --project dmda/ex19.jl -gpu cuda -da_grid_x 257 -da_grid_y 257 \
        -pc_type mg -pc_mg_levels 4 -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi

  Physical parameters: -lidvelocity, -prandtl, -grashof.
=#
using PETSc, MPI, KernelAbstractions, Printf
using LinearAlgebra: norm
using PETSc: LibPETSc

# ============================================================================
#   Physics
# ============================================================================
const U, V, Ω, T = 1, 2, 3, 4   # the four unknowns at every grid point

# The residual (F_u, F_v, F_ω, F_T) at global grid point (i, j), with every
# equation multiplied by hx hy, as in ex19.c. The point is at (a, b) in the
# ghosted array x_ghost, which also holds its neighbors.
# The helpers are anonymous functions (`f = q -> ...`): Julia would create a named
# one (`f(q) = ...`) before its variables are set and box them, which GPUs reject.
@inline function cavity_residual(x_ghost, a, b, i, j, grid, params)
    hx, hy = grid.hx, grid.hy
    # X(q) is unknown q at this point, X(q, di, dj) at the neighbor (i + di, j + dj)
    X = (q, di = 0, dj = 0) -> x_ghost[q, a + di, b + dj]

    # Walls: u = v = 0 (u = lid on top), ω = ∂v/∂x − ∂u/∂y by one-sided
    # differences, T fixed left and right, ∂T/∂y = 0 at the bottom and top.
    # Corners count as left or right wall.
    T_right = params.grashof > 0 ? 1.0 : 0.0
    if i == 1               # left
        return (X(U), X(V), X(Ω) - (X(V, 1, 0) - X(V)) / hx, X(T))
    elseif i == grid.mx     # right
        return (X(U), X(V), X(Ω) - (X(V) - X(V, -1, 0)) / hx, X(T) - T_right)
    elseif j == 1           # bottom
        return (X(U), X(V), X(Ω) + (X(U, 0, 1) - X(U)) / hy, X(T) - X(T, 0, 1))
    elseif j == grid.my     # top
        return (X(U) - params.lid, X(V), X(Ω) + (X(U) - X(U, 0, -1)) / hy, X(T) - X(T, 0, -1))
    end

    # Interior. −∇²q, ∂q/∂x and ∂q/∂y by centered differences, times hx hy
    laplacian = q -> (2X(q) - X(q, -1, 0) - X(q, 1, 0)) * hy / hx +
                     (2X(q) - X(q, 0, -1) - X(q, 0, 1)) * hx / hy
    d_dx = q -> (X(q, 1, 0) - X(q, -1, 0)) / 2 * hy
    d_dy = q -> (X(q, 0, 1) - X(q, 0, -1)) / 2 * hx

    # u·∇q times hx hy, upwinded: a backward difference where the velocity is
    # positive, a forward one where it is negative
    u, v = X(U), X(V)
    u⁺, u⁻ = max(u, 0), min(u, 0)
    v⁺, v⁻ = max(v, 0), min(v, 0)
    advection = q -> (u⁺ * (X(q) - X(q, -1, 0)) + u⁻ * (X(q, 1, 0) - X(q))) * hy +
                     (v⁺ * (X(q) - X(q, 0, -1)) + v⁻ * (X(q, 0, 1) - X(q))) * hx

    return (laplacian(U) - d_dy(Ω),
            laplacian(V) + d_dx(Ω),
            laplacian(Ω) + advection(Ω) - params.grashof * d_dx(T),
            laplacian(T) + params.prandtl * advection(T))
end

# One thread per grid point (li, lj) of this rank: writes its residual to F[:, li, lj]
@kernel function cavity_residual_kernel!(F, x_ghost, grid, params)
    li, lj = @index(Global, NTuple)
    i = grid.i_first + li - 1               # global grid index
    j = grid.j_first + lj - 1
    r = cavity_residual(x_ghost, li + grid.i_shift, lj + grid.j_shift, i, j, grid, params)
    for q in 1:4
        F[q, li, lj] = r[q]
    end
end

# ============================================================================
#   Discretization on the DMDA
# ============================================================================
# The grid of one multigrid level, as this rank sees it
function grid_metrics(dm)
    mx, my = PETSc.info(dm).global_size
    own = PETSc.corners(dm)                 # the points this rank owns
    ghost = PETSc.ghost_corners(dm)         # the same, plus one layer of neighbors
    return (;
        mx, my,                             # points in the whole grid
        hx = 1 / (mx - 1), hy = 1 / (my - 1),
        i_first = own.lower[1], j_first = own.lower[2],   # global index of this rank's first point
        nx = own.size[1], ny = own.size[2],               # number of points this rank owns
        # The ghosted array starts with the neighbor layer, except at a wall:
        # this rank's first point sits at (1 + i_shift, 1 + j_shift) in it.
        i_shift = own.lower[1] - ghost.lower[1], j_shift = own.lower[2] - ghost.lower[2],
        nx_ghost = ghost.size[1], ny_ghost = ghost.size[2],
    )
end

# F = F(x) on the grid of dm, any multigrid level. The kernel needs the
# neighbors of this rank's points too, so x is first copied into a ghosted Vec.
function residual!(F, dm, x, params)
    grid = grid_metrics(dm)
    x_local = PETSc.global_to_local!(PETSc.local_vec(dm), dm, x)
    # Both arrays come out on the same side: on the GPU when either Vec is there
    # (PETSc's coloring on coarser levels can pass a host Vec)
    PETSc.with_local_arrays!(F, x_local) do F_array, x_array
        backend = get_backend(F_array)
        cavity_residual_kernel!(backend, 64)(
            reshape(F_array, 4, grid.nx, grid.ny),
            reshape(x_array, 4, grid.nx_ghost, grid.ny_ghost),
            grid, params;
            ndrange = (grid.nx, grid.ny),       # one thread per owned point
        )
        KernelAbstractions.synchronize(backend)
    end
    PETSc.destroy!(x_local)
    return F
end

# Motionless fluid, and T linear in x when Gr > 0, as in ex19.c
function initial_guess!(x, da, params)
    grid = grid_metrics(da)
    PETSc.with_local_array!(x; read = false, memtype = :host) do x_array
        X = reshape(x_array, 4, grid.nx, grid.ny)   # X[q, i, j]: unknown q at point (i, j)
        fill!(X, 0)
        params.grashof > 0 && (X[T, :, :] .= (grid.i_first - 1 .+ (0:grid.nx - 1)) .* grid.hx)
    end
    return x
end

# ============================================================================
#   Finite-difference Jacobian with a stencil coloring
# ============================================================================
# Columns of one color share no row, so one residual evaluation per color gives
# all their Jacobian entries: (F(x + h eₖ) − F(x)) / h for the columns k.

@kernel function perturb!(x, cols, h)
    k = @index(Global)
    x[cols[k]] += h
end

@kernel function difference!(vals, f0, f1, slots, rows, inv_h)
    k = @index(Global)
    vals[slots[k]] = (f1[rows[k]] - f0[rows[k]]) * inv_h
end

# The Jacobian matrix, the coloring of the grid of da and the work Vecs
function fd_jacobian_setup(da, x)
    coloring = PETSc.star_fd_coloring(da)
    # The Jacobian with the sparsity pattern of the stencil, filled in COO order
    J = PETSc.PetscMat(da)
    PETSc.set_preallocation_coo_local!(J, coloring.row_coo_local_0b, coloring.col_coo_local_0b)

    # The Jacobian values, on the device for a device matrix. MatSetValuesCOO
    # takes an Array and reads device memory for a device matrix, so on the GPU
    # it gets an Array over the device memory, which Julia code must never index.
    vals = to_device(zeros(coloring.nnz_coo))
    coo_vals = gpu == "none" ? vals :
        unsafe_wrap(Array, Ptr{Float64}(UInt(pointer(vals))), length(vals))

    return (; J, vals, coo_vals,
              # for each color: the columns to perturb, the COO entries they
              # fill, and the residual rows those entries come from
              cols  = map(to_device, coloring.perturb_cols_1b),
              slots = map(to_device, coloring.coo_idxs_1b),
              rows  = map(to_device, coloring.local_rows_1b),
              # x + h eₖ, F(x) and F(x + h eₖ)
              x1 = similar(x), f0 = similar(x), f1 = similar(x),
              # shortcut: h is not scaled by |xₖ|, fine for unknowns of order 1;
              # scale it per column for problems with large values
              h = sqrt(eps()))
end

# Fill fd.vals with the finite-difference Jacobian at x. Every rank evaluates
# the residual for every color, also one with no column on this rank: the
# residual is collective, and this rank's rows can still hold columns of that
# color owned by a neighbor.
function fd_jacobian!(fd, dm, x, params)
    residual!(fd.f0, dm, x, params)
    PETSc.with_local_array!(fd.f0; write = false) do f0
        for c in eachindex(fd.cols)
            copyto!(fd.x1, x)
            PETSc.with_local_array!(fd.x1) do x1
                backend = get_backend(x1)
                perturb!(backend, 64)(x1, fd.cols[c], fd.h; ndrange = length(fd.cols[c]))
                KernelAbstractions.synchronize(backend)
            end
            residual!(fd.f1, dm, fd.x1, params)
            PETSc.with_local_array!(fd.f1; write = false) do f1
                backend = get_backend(f1)
                difference!(backend, 64)(fd.vals, f0, f1, fd.slots[c], fd.rows[c], 1 / fd.h;
                                         ndrange = length(fd.slots[c]))
                KernelAbstractions.synchronize(backend)
            end
        end
    end
    return nothing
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

# Without -gpu, everything runs on the CPU
const gpu = get(PETSc.parse_options(ARGS), :gpu, "none")
if gpu == "cuda"
    using CUDA
elseif gpu == "hip"
    using AMDGPU
elseif gpu != "none"
    error("-gpu takes cuda or hip, got $gpu")
end

# Each rank picks a GPU, and the DM gets GPU Vec and Mat types, which every
# multigrid level inherits. PETSc uses the GPU selected here, so this comes
# before PETSc.initialize. (A separate block from the `using` above, so that
# the functions of CUDA.jl or AMDGPU.jl are available.)
if gpu == "cuda"
    CUDA.device!(node_rank() % length(CUDA.devices()))
    const gpu_options = (; dm_vec_type = "cuda", dm_mat_type = "aijcusparse")
elseif gpu == "hip"
    AMDGPU.device!(AMDGPU.devices()[node_rank() % length(AMDGPU.devices()) + 1])
    const gpu_options = (; dm_vec_type = "hip", dm_mat_type = "aijhipsparse")
else
    const gpu_options = (;)
end

# A copy of the array `a` on the GPU, or `a` itself on the CPU
function to_device(a)
    gpu == "cuda" && return CuArray(a)
    gpu == "hip" && return ROCArray(a)
    return a
end

const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, which the DMDA and the SNES
# read: -da_grid_x, -snes_monitor, -log_view and the like
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

# ============================================================================
#   Solve
# ============================================================================
toint(n) = n isa Integer ? Int(n) : parse(Int, n)
toreal(a) = a isa Real ? Float64(a) : parse(Float64, a)

"""
    solve_ex19(N = 25; lidvelocity = 1/(mx·my), prandtl = 1, grashof = 1, opts...)

Solve the driven cavity on an `N × N` grid (`-da_grid_x` and `-da_refine` change it); `opts` are PETSc options for the DMDA and the SNES.
The lid velocity defaults to 1/(mx·my) of the final grid, as in ex19.c, and stays the same on every multigrid level.
Returns `(; grid, params, fnorm0, fnorm, niter)`, with the residual norm before and after the solve.
"""
function solve_ex19(N = 25; lidvelocity = nothing, prandtl = 1.0, grashof = 1.0, opts...)
    comm = MPI.COMM_WORLD
    opts = (; opts..., gpu_options...)
    da = PETSc.DMDA(
        petsclib, comm, (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE), (toint(N), toint(N)), 4;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...,
    )
    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, da)

    grid = PETSc.info(da).global_size
    lid = isnothing(lidvelocity) ? 1 / prod(grid) : toreal(lidvelocity)
    params = (; lid, prandtl = toreal(prandtl), grashof = toreal(grashof))

    x = initial_guess!(PETSc.global_vec(da), da, params)
    F = similar(x)
    PETSc.set_function!((F, snes, x) -> (residual!(F, PETSc.dm(snes), x, params); 0), snes, F)

    # Multigrid calls this for every level, each with its own SNES and DM: on
    # the finest grid (da) the kernels above fill the Jacobian, on coarser grids
    # PETSc's own finite-difference coloring does.
    fd = fd_jacobian_setup(da, x)
    PETSc.set_snes_jacobian!(snes, fd.J) do J, snes, x
        dm = PETSc.dm(snes)
        if dm.ptr == da.ptr
            fd_jacobian!(fd, dm, x, params)
            PETSc.set_values_coo!(J, fd.coo_vals)
        else
            LibPETSc.SNESComputeJacobianDefaultColor(petsclib, snes, x, J, J, C_NULL)
        end
        return 0
    end

    fnorm0 = norm(residual!(F, da, x, params))
    PETSc.solve!(x, snes)
    niter, fnorm = PETSc.iteration_number(snes), PETSc.function_norm(snes)
    if MPI.Comm_rank(comm) == 0
        @printf("lid velocity = %g, prandtl # = %g, grashof # = %g\n", params...)
        @printf("Grid %d × %d: ‖F‖ = %g → %g in %d Newton iterations\n", grid..., fnorm0, fnorm, niter)
    end

    foreach(PETSc.destroy!, (snes, fd.J, fd.x1, fd.f0, fd.f1, x, F, da))
    return (; grid, params, fnorm0, fnorm, niter)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # Without -N, the grid of ex19.c's tests (4 × 4 refined three times)
    params = (; lidvelocity = get(db, :lidvelocity, nothing), prandtl = get(db, :prandtl, 1.0), grashof = get(db, :grashof, 1.0))
    r = solve_ex19(get(db, :N, 25); opts..., params...)
    # ex19.c's defaults and its reference output, snes/tutorials/output/ex19_1.out
    if r.grid == (25, 25) && r.params == (; lid = 1 / 625, prandtl = 1.0, grashof = 1.0)
        isapprox(r.fnorm0, 0.0406612; rtol = 1e-5) ||
            error("initial residual norm $(r.fnorm0), ex19.c has 0.0406612")
        r.niter == 2 || error("Newton took $(r.niter) iterations, ex19.c takes 2")
        # ex19.c's own 4 × 4 grid: on 4 ranks some ranks own no column of some
        # colors, which the Jacobian must still get right
        r4 = solve_ex19(4)
        r4.niter == 2 || error("Newton took $(r4.niter) iterations on the 4 × 4 grid, not 2")
    end
    PETSc.finalize(petsclib)
end
