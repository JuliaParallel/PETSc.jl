# INCLUDE IN MPI TEST
#=
  dmda_laplacian.jl: −∇²u = 8π² sin 2πx sin 2πy on the unit square, u = 0 on the
  boundary, with a DMDA and the KSP callbacks set_compute_operators! and
  set_compute_rhs!.

  The 5-point stencil is set entry by entry, A[I, J] = v on grid indices. On the
  boundary the row is d·u = 0, d = 2/h_x² + 2/h_y² the interior diagonal, so all
  rows have the same scale (multigrid cares). Interior rows skip the boundary
  columns, which multiply zeros anyway; that keeps A symmetric positive definite
  for CG. The script solves on N and 2N − 1 points and checks that the max error
  against sin 2πx sin 2πy falls as h².

  Usage (from the examples/ directory):
    julia --project dmda/dmda_laplacian.jl -N 129 -ksp_type preonly -pc_type lu
    mpiexec -n 4 julia --project dmda/dmda_laplacian.jl -N 257 -ksp_type cg -pc_type mg -pc_mg_levels 5 -pc_mg_galerkin
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

exact(x, y)   = sin(2π * x) * sin(2π * y)
forcing(x, y) = 8π^2 * exact(x, y)

coordinates(I, N) = (Tuple(I) .- 1) ./ (N .- 1)
on_boundary(I, N) = any(Tuple(I) .== 1) || any(Tuple(I) .== N)
diagonal(h)       = 2 / h[1]^2 + 2 / h[2]^2

# The rows this rank owns: d·u = 0 on the boundary, inside
# −∇²u ≈ (2u_I − u_{I±x})/h_x² + (2u_I − u_{I±y})/h_y²
function assemble_operator!(A, _, ksp)
    da = PETSc.dm(ksp)
    N = PETSc.info(da).global_size
    h = 1 ./ (N .- 1)
    stencil = CartesianIndex.(((-1, 0), (1, 0), (0, -1), (0, 1), (0, 0)))
    weights = (-1 / h[1]^2, -1 / h[1]^2, -1 / h[2]^2, -1 / h[2]^2, diagonal(h))

    own = PETSc.corners(da)
    for I in own.lower:own.upper
        if on_boundary(I, N)
            A[I, I] = diagonal(h)
        else
            for (s, w) in zip(stencil, weights)
                if !on_boundary(I + s, N)
                    A[I, I + s] = w
                end
            end
        end
    end

    PETSc.assemble!(A)
    return A
end

# f on the interior points, 0 on the boundary
function assemble_rhs!(b, ksp)
    da = PETSc.dm(ksp)
    N = PETSc.info(da).global_size
    own = PETSc.corners(da)
    # The owned block is stored x fastest, the order CartesianIndices iterate in
    PETSc.with_local_array!(b; read = false) do b_array
        for (k, I) in enumerate(own.lower:own.upper)
            b_array[k] = on_boundary(I, N) ? 0.0 : forcing(coordinates(I, N)...)
        end
    end
    return b
end

# Max error on N × N points, and the grid -da_grid_x/-da_grid_y may have changed
function solve_dmda_laplacian(N; opts...)
    comm = MPI.COMM_WORLD
    da = PETSc.DMDA(petsclib, comm, (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE), (N, N), 1;
                    stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...)

    # A loose solve would show up in the observed order
    ksp = PETSc.KSP(da; ksp_rtol = 1e-10, opts...)
    PETSc.set_compute_operators!(assemble_operator!, ksp)
    PETSc.set_compute_rhs!(assemble_rhs!, ksp)
    PETSc.solve!(ksp)

    # CG and the Galerkin multigrid of the usage lines need a symmetric A
    A, _ = LibPETSc.KSPGetOperators(petsclib, ksp)
    LibPETSc.MatIsSymmetric(petsclib, A, 0.0) || error("A is not symmetric")

    # max |u − u_exact|, on the grid -da_grid_x/-da_grid_y may have changed
    grid = PETSc.info(da).global_size
    own = PETSc.corners(da)
    u_exact = [exact(coordinates(I, grid)...) for I in own.lower:own.upper]
    local_error = PETSc.with_local_array!(PETSc.solution(ksp); write = false) do u
        maximum(abs, vec(u) .- vec(u_exact))
    end
    max_error = MPI.Allreduce(local_error, max, comm)

    if MPI.Comm_rank(comm) == 0
        @printf("%d × %d points: %d iterations, max error %.4e\n", grid..., PETSc.iteration_number(ksp), max_error)
    end

    foreach(PETSc.destroy!, (ksp, da))
    return (; grid, max_error)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = get(db, :N, 65)
    coarse = solve_dmda_laplacian(N)
    coarse.grid == (N, N) || error("-da_grid_x/-da_grid_y fix both grids; use -N")
    fine   = solve_dmda_laplacian(2N - 1)
    # h halves from N to 2N − 1 points
    order  = log2(coarse.max_error / fine.max_error)

    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)

    1.9 < order < 2.1 || error("observed order $order, expected 2")

    PETSc.finalize(petsclib)
end
