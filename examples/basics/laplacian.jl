#=
  laplacian.jl: solve −u″ = 4π² sin 2πx on (0, 1), u(0) = u(1) = 0, with KSP.

  The matrix is the usual tridiag(−1, 2, −1)/h², built as a Julia
  SparseMatrixCSC; PETSc.KSP copies it into a sequential AIJ matrix, so this
  one runs on a single rank. The exact solution is sin 2πx, and the script
  stops with an error unless the max error drops by 4 when h is halved.

  Usage (from the examples/ directory):
    julia --project basics/laplacian.jl -N 401 -ksp_monitor -pc_type icc
=#
using PETSc, MPI, Printf
using SparseArrays: spdiagm

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)

exact(x)   = sin(2π * x)
forcing(x) = 4π^2 * sin(2π * x)

# Max error on N points, boundaries included
function solve_laplacian(N)
    3 <= N || throw(ArgumentError("N must be at least 3, got $N"))
    x = range(0, 1; length = N)[2:end-1]
    h, n = step(x), length(x)
    A = spdiagm(-1 => -ones(n - 1), 0 => fill(2.0, n), 1 => -ones(n - 1)) / h^2
    ksp = PETSc.KSP(petsclib, MPI.COMM_SELF, A)
    u = ksp \ forcing.(x)
    PETSc.destroy!(ksp)
    return maximum(abs.(u .- exact.(x)))
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = get(PETSc.global_options(petsclib), :N, 201)
    e₁, e₂ = solve_laplacian(N), solve_laplacian(2N - 1)
    order = log2(e₁ / e₂)
    @printf("N = %d: max error %.3e; N = %d: %.3e; order %.3f\n", N, e₁, 2N - 1, e₂, order)
    1.9 < order < 2.1 || error("observed order $order, expected 2")
    PETSc.finalize(petsclib)
end
