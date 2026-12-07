#=
  laplacian.jl: −u″ = f on (0, 1) with a matrix built in Julia and solved by KSP

    −u″ = 4π² sin 2πx,   u(0) = u(1) = 0,   exact u = sin 2πx
  The 3-point finite-difference matrix tridiag(−1, 2, −1)/h² on the interior
  points is a Julia SparseMatrixCSC; PETSc.KSP copies it into a sequential AIJ
  matrix, so the example is serial.

  Oracle: the central difference is O(h²), so the max error falls by 4 when h
  halves. The script solves on N and 2N − 1 points and checks the order.

  Usage (from the examples/ directory):
    julia --project basics/laplacian.jl -N 401 -ksp_monitor -pc_type icc
=#
using PETSc, MPI, Printf
using SparseArrays: spdiagm

const petsclib = PETSc.getlib(; PetscScalar = Float64)
# The command line goes into the options database, so -ksp_monitor and the like apply
PETSc.initialize(petsclib; options = isinteractive() ? String[] : collect(String, ARGS))

exact(x) = sin(2π * x)
forcing(x) = 4π^2 * sin(2π * x)

"""
    solve_laplacian(N)

Solve on `N` points, boundaries included; returns the max error on the interior points.
"""
function solve_laplacian(N)
    3 <= N || throw(ArgumentError("N must be at least 3, got $N"))
    x = range(0, 1; length = N)[2:end-1]
    h, n = step(x), length(x)

    # tridiag(−1, 2, −1)/h²; u = 0 on the boundary adds nothing to the right-hand side
    A = spdiagm(-1 => -ones(n - 1), 0 => fill(2.0, n), 1 => -ones(n - 1)) / h^2
    ksp = PETSc.KSP(petsclib, MPI.COMM_SELF, A)
    u = ksp \ forcing.(x)
    PETSc.destroy!(ksp)
    return maximum(abs.(u .- exact.(x)))
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(ARGS)
    db = PETSc.global_options(petsclib)
    # Without -N, a grid that solves in well under a second
    N = parse(Int, string(get(db, :N, 201)))
    e₁, e₂ = solve_laplacian(N), solve_laplacian(2N - 1)
    order = log2(e₁ / e₂)
    @printf("N = %d: max error %.3e; N = %d: %.3e; observed order %.3f, expected 2\n", N, e₁, 2N - 1, e₂, order)
    1.9 < order < 2.1 || error("observed order $order, expected 2")
    PETSc.finalize(petsclib)
end
