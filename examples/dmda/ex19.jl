# INCLUDE IN MPI TEST
#=
  ex19.jl: 2-D driven cavity in the velocity–vorticity–temperature formulation.
  Port of PETSc snes/tutorials/ex19.c.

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

  With ex19.c's defaults (25 × 25 grid, lid = 1/(25·25), Pr = Gr = 1) the
  initial residual norm must be 0.0406612 and Newton must take 2 iterations,
  as in PETSc's snes/tutorials/output/ex19_1.out, on any number of ranks. Same
  for ex19.c's own 4 × 4 grid.

  Usage (from the examples/ directory):
    mpiexec -n 4 julia --project dmda/ex19.jl -snes_monitor -snes_converged_reason

  Multigrid with Chebyshev/Jacobi smoothers, with PETSc's log:

    mpiexec -n 4 julia --project dmda/ex19.jl -da_grid_x 257 -da_grid_y 257 \
        -pc_type mg -pc_mg_levels 4 -mg_levels_ksp_type chebyshev \
        -mg_levels_pc_type jacobi -snes_monitor -log_view

  On a GPU, with a PETSc built for CUDA (PETSc.set_library!(:cuda)) and CUDA.jl
  loaded, or -gpu hip with AMDGPU.jl:

    julia --project dmda/ex19.jl -gpu cuda -da_grid_x 257 -da_grid_y 257 \
        -pc_type mg -pc_mg_levels 4 -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi

  The physical parameters are -lidvelocity, -prandtl and -grashof.
=#
using PETSc, MPI, KernelAbstractions, Printf
using LinearAlgebra: norm
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

# ============================================================================
#   Physics
# ============================================================================
const U, V, Ω, T = 1, 2, 3, 4   # the four unknowns at every grid point

# The residual (F_u, F_v, F_ω, F_T) at global grid point (i, j), with every
# equation multiplied by hx hy, as in ex19.c. The point is at (a, b) in the
# ghosted array x_ghost, which also holds its neighbors.
# The helpers below are written `f = q -> ...` on purpose: a local `f(q) = ...`
# is defined before the variables it uses, Julia boxes them, and a GPU kernel
# can't take a box.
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
    own = PETSc.corners(dm)
    ghost = PETSc.ghost_corners(dm)

    # The ghosted array starts with a layer of neighbors, except at a wall, so
    # this rank's first point sits at (1 + i_shift, 1 + j_shift) in it
    i_shift, j_shift = Tuple(own.lower - ghost.lower)

    return (; mx, my, hx = 1 / (mx - 1), hy = 1 / (my - 1),
              i_first = own.lower[1], j_first = own.lower[2],
              nx = own.size[1], ny = own.size[2],
              nx_ghost = ghost.size[1], ny_ghost = ghost.size[2],
              i_shift, j_shift)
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
        X = reshape(x_array, 4, grid.nx, grid.ny)
        fill!(X, 0)
        if params.grashof > 0
            # T = x
            X[T, :, :] .= (grid.i_first - 1 .+ (0:grid.nx - 1)) .* grid.hx
        end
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
    if gpu == "none"
        coo_vals = vals
    else
        coo_vals = unsafe_wrap(Array, Ptr{Float64}(UInt(pointer(vals))), length(vals))
    end

    # For each color: the columns to perturb, the COO entries they fill and the
    # residual rows those entries come from
    cols  = map(to_device, coloring.perturb_cols_1b)
    slots = map(to_device, coloring.coo_idxs_1b)
    rows  = map(to_device, coloring.local_rows_1b)

    # Not scaled by |xₖ|, which is fine while the unknowns are of order 1
    h = sqrt(eps())

    # x1 = x + h eₖ, f0 = F(x) and f1 = F(x + h eₖ)
    return (; J, vals, coo_vals, cols, slots, rows, h,
              x1 = similar(x), f0 = similar(x), f1 = similar(x))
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

# Defines gpu, backend and gpu_options() from -gpu
include(joinpath(@__DIR__, "..", "gpu.jl"))

# A copy of the array `a` in the memory of `backend`
to_device(a) = copyto!(KA.allocate(backend, eltype(a), size(a)), a)

const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

# ============================================================================
#   Solve
# ============================================================================
# Driven cavity on an N × N grid (-da_grid_x and -da_refine change it). The lid
# velocity defaults to 1/(mx·my) of the final grid, as in ex19.c.
function solve_ex19(N; prandtl = get(db, :prandtl, 1.0),
                        grashof = get(db, :grashof, 1.0),
                        opts...)
    comm = MPI.COMM_WORLD
    da = PETSc.DMDA(
        petsclib, comm, (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE), (N, N), 4;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts..., gpu_options()...,
    )
    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, da)

    grid = PETSc.info(da).global_size
    lid = get(db, :lidvelocity, 1 / prod(grid))
    params = (; lid, prandtl, grashof)

    x = initial_guess!(PETSc.global_vec(da), da, params)
    F = similar(x)
    PETSc.set_function!(snes, F) do F, snes, x
        residual!(F, PETSc.dm(snes), x, params)
    end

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

if abspath(PROGRAM_FILE) == @__FILE__
    # 25 × 25 by default, the grid of ex19.c's tests (4 × 4 refined three times)
    r = solve_ex19(get(db, :N, 25))
    # Check against ex19.c's reference output only for its parameters
    if r.grid == (25, 25) && r.params == (; lid = 1 / 625, prandtl = 1.0, grashof = 1.0)
        isapprox(r.fnorm0, 0.0406612; rtol = 1e-5) || error("initial residual norm $(r.fnorm0), ex19.c has 0.0406612")
        r.niter == 2 || error("Newton took $(r.niter) iterations, ex19.c takes 2")
        # On 4 ranks some ranks own no column of some colors, and the Jacobian must still be right
        r4 = solve_ex19(4)
        r4.niter == 2 || error("Newton took $(r4.niter) iterations on the 4 × 4 grid, not 2")
    end
    PETSc.finalize(petsclib)
end
