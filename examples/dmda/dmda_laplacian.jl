# INCLUDE IN MPI TEST
#=
  dmda_laplacian.jl: −∇²u = f on the unit square with a DMDA and KSP callbacks

    −∇²u = 8π² sin 2πx sin 2πy,   u = 0 on the boundary,   exact u = sin 2πx sin 2πy
  The 5-point stencil on N × N points, set entry by entry with A[I, J] = v on
  grid indices, from the callbacks of set_compute_operators! and
  set_compute_rhs!. A boundary row is d·u = 0, with d = 2/h_x² + 2/h_y² the
  interior diagonal, so that every row has the same scale for multigrid.
  The interior rows leave out the boundary columns, whose values are 0:
  A is symmetric positive definite and CG works.

  Oracle: the 5-point stencil is O(h²). The script solves on N and 2N − 1
  points and checks the order of the max error.

  Usage (from the examples/ directory):
    julia --project dmda/dmda_laplacian.jl -N 129 -ksp_type preonly -pc_type lu
    mpiexec -n 4 julia --project dmda/dmda_laplacian.jl -N 257 -ksp_type cg -pc_type mg -pc_mg_levels 5 -pc_mg_galerkin
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -ksp_monitor and the like apply
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

exact(x, y) = sin(2π * x) * sin(2π * y)
# f = −∇²u
forcing(x, y) = 8π^2 * exact(x, y)

coordinates(I, N) = (Tuple(I) .- 1) ./ (N .- 1)
on_boundary(I, N) = any(Tuple(I) .== 1) || any(Tuple(I) .== N)
diagonal(h) = 2 / h[1]^2 + 2 / h[2]^2

# 5-point −∇² in the interior without the boundary columns, d times the identity on the boundary
function assemble_operator!(A, _, ksp)
    da = PETSc.dm(ksp)
    N = PETSc.info(da).global_size
    h = 1 ./ (N .- 1)
    stencil = (CartesianIndex(-1, 0), CartesianIndex(1, 0), CartesianIndex(0, -1), CartesianIndex(0, 1), CartesianIndex(0, 0))
    weights = (-1 / h[1]^2, -1 / h[1]^2, -1 / h[2]^2, -1 / h[2]^2, diagonal(h))
    own = PETSc.corners(da)
    for I in own.lower:own.upper
        if on_boundary(I, N)
            A[I, I] = diagonal(h)
        else
            for (s, w) in zip(stencil, weights)
                on_boundary(I + s, N) || (A[I, I + s] = w)
            end
        end
    end
    PETSc.assemble!(A)
    return 0
end

# f inside, 0 on the boundary
function assemble_rhs!(b, ksp)
    da = PETSc.dm(ksp)
    N = PETSc.info(da).global_size
    own = PETSc.corners(da)
    PETSc.with_local_array!(b; read = false) do b_array
        for (k, I) in enumerate(own.lower:own.upper)
            b_array[k] = on_boundary(I, N) ? 0.0 : forcing(coordinates(I, N)...)
        end
    end
    return 0
end

"""
    solve_dmda_laplacian(N = 65; opts...)

Solve on `N` × `N` points; `opts` are PETSc options for the DMDA and the KSP.
Returns `(; N, niter, max_error)`.
"""
function solve_dmda_laplacian(N = 65; opts...)
    comm = MPI.COMM_WORLD
    # Solve well below the O(h²) error, or the observed order measures the solver
    opts = merge((; ksp_rtol = "1e-10"), NamedTuple(opts))
    da = PETSc.DMDA(petsclib, comm, (PETSc.DM_BOUNDARY_NONE, PETSc.DM_BOUNDARY_NONE), (N, N), 1;
        stencil_width = 1, stencil_type = PETSc.DMDA_STENCIL_STAR, opts...)
    ksp = PETSc.KSP(da; opts...)
    PETSc.set_compute_operators!(assemble_operator!, ksp)
    PETSc.set_compute_rhs!(assemble_rhs!, ksp)
    PETSc.solve!(ksp)
    A, _ = LibPETSc.KSPGetOperators(petsclib, ksp)
    LibPETSc.MatIsSymmetric(petsclib, A, 0.0) || error("A is not symmetric")

    # The points this rank owns are in the order of `own.lower:own.upper`
    Nda = PETSc.info(da).global_size
    own = PETSc.corners(da)
    local_error = PETSc.with_local_array!(PETSc.solution(ksp); write = false) do u
        maximum(abs(u[k] - exact(coordinates(I, Nda)...)) for (k, I) in enumerate(own.lower:own.upper))
    end
    max_error = MPI.Allreduce(local_error, max, comm)
    niter = PETSc.iteration_number(ksp)
    MPI.Comm_rank(comm) == 0 && @printf("%d × %d points: %d iterations, max error %.4e\n", Nda..., niter, max_error)
    foreach(PETSc.destroy!, (ksp, da))
    return (; N, niter, max_error)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # Without -N, grids that solve in well under a second
    N = parse(Int, string(get(db, :N, 65)))
    e₁, e₂ = solve_dmda_laplacian(N; opts...).max_error, solve_dmda_laplacian(2N - 1; opts...).max_error
    order = log2(e₁ / e₂)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("Observed order %.3f, expected 2\n", order)
    1.9 < order < 2.1 || error("observed order $order, expected 2")
    PETSc.finalize(petsclib)
end
