# INCLUDE IN MPI TEST
#=
  ex50.jl: −∇²p = f on the unit square with zero-flux walls, a singular system
  Port of PETSc ksp/tutorials/ex50.c

    −∇²p = −cos(πx) cos(πy),   ∂p/∂n = 0 on every wall
  The solution is p = −cos(πx) cos(πy) / (2π²) + C for any constant C, so the
  matrix has the constants as its null space, which the KSP is told about.
  Cell-centered finite differences on N × N cells: the 5-point stencil, with no
  flux through a face on the wall. CG with algebraic multigrid by default.

  Oracle: the error against the exact solution, after removing its mean, falls
  as h². The script solves on N × N and 2N × 2N cells and checks the order.

  With -gpu cuda or -gpu hip, the matrix and the vectors live on the GPU and the
  solve runs there. Assembly runs on the host: PETSc copies the matrix values
  and the right-hand side over once.

  Usage (from the examples/ directory):
    julia --project dmda/ex50.jl -N 64 -ksp_monitor
    mpiexec -n 4 julia --project dmda/ex50.jl -N 128 -pc_type mg -pc_mg_levels 4 \
        -ksp_converged_reason
    julia --project dmda/ex50.jl -gpu cuda -N 512 -pc_type mg -pc_mg_levels 6 \
        -mg_levels_ksp_type chebyshev -mg_levels_pc_type jacobi
  -N sets the grid; -da_grid_x would override both grids of the order check.
=#
using PETSc, MPI, Printf, OffsetArrays

# ============================================================================
#   Physics
# ============================================================================
forcing(x, y) = -cos(π * x) * cos(π * y)
p_exact(x, y) = -cos(π * x) * cos(π * y) / (2π^2)

# ============================================================================
#   Discretization on the DMDA
# ============================================================================
# Center of cell I of an M[1] × M[2] grid of cells on the unit square
cell_center(I, M) = (Tuple(I) .- 0.5) ./ M

# 0-based local index of every point of this rank's ghosted box, by grid index
function local_indices(dm)
    ghost = PETSc.ghost_corners(dm)
    return OffsetArray(LinearIndices(Tuple(ghost.size)) .- 1, Tuple(ghost.lower) .- 1)
end

# −∇²p hx hy for the rows this rank owns, as COO entries in local numbering.
# Each face between cells I and J adds w (pᵢ − pⱼ) to row I, with w = hy/hx for
# an x face and hx/hy for a y face. A face on the wall carries no flux, so it
# adds nothing: that is ∂p/∂n = 0. Repeated entries add up.
function laplacian_coo(dm)
    own = PETSc.corners(dm)
    M = PETSc.info(dm).global_size
    hx, hy = 1 ./ M
    w = (hy / hx, hx / hy)
    index = local_indices(dm)
    rows, cols, vals = Int[], Int[], Float64[]
    for I in own.lower:own.upper, d in 1:2, s in (-1, 1)
        J = I + s * CartesianIndex(ntuple(k -> k == d, 2))
        1 <= J[d] <= M[d] || continue
        append!(rows, (index[I], index[I]))
        append!(cols, (index[I], index[J]))
        append!(vals, (w[d], -w[d]))
    end
    return rows, cols, vals
end

# Fill the global vector v of dm with g(x, y) at the centers of this rank's cells
function fill_cells!(v, dm, g)
    own = PETSc.corners(dm)
    M = PETSc.info(dm).global_size
    PETSc.with_local_array!(v; read = false, memtype = :host) do v_array
        reshape(v_array, own.size) .= (I -> g(cell_center(I, M)...)).(own.lower:own.upper)
    end
    return v
end

# L² and max norm of p − p_exact over the cells, after removing its mean, which
# the null space leaves free
function errors(p, dm)
    own = PETSc.corners(dm)
    M = PETSc.info(dm).global_size
    comm = PETSc.comm(dm)
    e = PETSc.with_local_array!(p; write = false, memtype = :host) do p_array
        vec(p_array) .- vec((I -> p_exact(cell_center(I, M)...)).(own.lower:own.upper))
    end

    # e − ē, with ē the mean over all cells
    e .-= MPI.Allreduce(sum(e), +, comm) / prod(M)

    L2 = sqrt(MPI.Allreduce(sum(abs2, e), +, comm) / prod(M))
    max_error = MPI.Allreduce(maximum(abs, e), max, comm)
    return L2, max_error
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

const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -ksp_monitor and the like apply
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

# ============================================================================
#   Solve
# ============================================================================
toint(n) = n isa Integer ? Int(n) : parse(Int, n)

"""
    solve_ex50(N = 32; opts...)

Solve the Neumann problem on `N × N` cells; `opts` are PETSc options for the DMDA and the KSP, on top of CG with GAMG.
Returns `(; final_grid, niter, L2, max_error)`, with the errors after removing the mean.
"""
function solve_ex50(N = 32; opts...)
    comm = MPI.COMM_WORLD
    # CG and GAMG unless opts or the command line choose another solver
    opts = (; ksp_type = "cg", pc_type = "gamg", ksp_rtol = 1e-12, opts..., gpu_options...)
    da = PETSc.DMDA(
        petsclib, comm, (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE), (toint(N), toint(N)), 1;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...,
    )
    ksp = PETSc.KSP(da; opts...)

    # Called once per multigrid level, with that level's DM
    PETSc.set_compute_operators!(ksp) do _, jac, ksp
        rows, cols, vals = laplacian_coo(PETSc.dm(ksp))
        PETSc.set_preallocation_coo_local!(jac, rows, cols)
        PETSc.set_values_coo!(jac, vals)
        nullspace = PETSc.mat_nullspace_create(petsclib, comm; has_const = true)
        PETSc.set_nullspace!(jac, nullspace)
        PETSc.destroy!(nullspace)               # jac keeps its own reference
        return 0
    end

    # b = f hx hy. Its cell sum is zero by symmetry, so b is in the range of
    # the singular matrix and CG converges.
    final_grid = PETSc.info(da).global_size
    b = fill_cells!(PETSc.global_vec(da), da, (x, y) -> forcing(x, y) / prod(final_grid))
    p = PETSc.global_vec(da)
    PETSc.solve!(p, ksp, b)
    niter = PETSc.iteration_number(ksp)
    L2, max_error = errors(p, da)

    if MPI.Comm_rank(comm) == 0
        @printf("%d × %d cells: %d iterations, L2 error %.4e, max error %.4e\n",
                final_grid..., niter, L2, max_error)
    end

    foreach(PETSc.destroy!, (p, b, ksp, da))
    return (; final_grid, niter, L2, max_error)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # Without -N, a grid that solves in well under a second
    N = toint(get(db, :N, 32))
    coarse, fine = solve_ex50(N; opts...), solve_ex50(2N; opts...)
    order = log(coarse.L2 / fine.L2) / log(fine.final_grid[1] / coarse.final_grid[1])
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)
    1.8 < order < 2.2 || error("observed order $order, expected 2")
    PETSc.finalize(petsclib)
end
