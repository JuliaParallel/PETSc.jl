#=
  snes_ex2.jl: Newton's method for u″ + u² = 6x + x⁶ on [0, 1], u(0) = 0, u(1) = 1.
  After PETSc's snes/tutorials/ex2.c.

  Central differences on n points. The Jacobian tridiag(1, −2 + 2h²uᵢ, 1)/h² is
  written out by hand; with -ad_jacobian ForwardDiff computes it from the
  residual instead. That Jacobian is dense, which is fine for a few dozen points
  (dmstag/dmstag_stokes.jl shows one that follows the stencil). The matrix comes
  from a Julia SparseMatrixCSC, so the example is serial.

  The exact solution is x³, and the second difference of a cubic is exact, so
  the discrete solution must match x³ to the Newton tolerance.

  Usage (from the examples/ directory):
    julia --project basics/snes_ex2.jl -snes_monitor
    julia --project basics/snes_ex2.jl -ad_jacobian
=#
using PETSc, MPI, Printf
using ForwardDiff: jacobian
using SparseArrays: sparse

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

function residual!(F, u, x)
    h = step(x)
    F[1] = u[1]
    for i in 2:length(u)-1
        F[i] = (u[i-1] - 2u[i] + u[i+1]) / h^2 + u[i]^2 - (6x[i] + x[i]^6)
    end
    F[end] = u[end] - 1
    return F
end

function hand_jacobian!(J, u, x)
    h = step(x)
    J[1, 1] = 1
    for i in 2:length(u)-1
        J[i, i-1] =  1 / h^2
        J[i, i  ] = -2 / h^2 + 2u[i]
        J[i, i+1] =  1 / h^2
    end
    J[end, end] = 1
    return J
end

# ForwardDiff gives a dense matrix; sparse() drops its zeros, and the rest
# fits the tridiagonal pattern of J
function ad_jacobian!(J, u, x)
    dense = jacobian(v -> residual!(similar(v), v, x), u)
    return copyto!(J, sparse(dense))
end

# Solution and Newton iterations on n points, from the initial guess u = 0.5
function solve_snes_ex2(n; ad_jacobian = get(db, :ad_jacobian, false), opts...)
    x = range(0, 1; length = n)
    jacobian! = ad_jacobian ? ad_jacobian! : hand_jacobian!
    # J gets the nonzero pattern of the hand-written Jacobian
    pattern = hand_jacobian!(zeros(n, n), zeros(n), x) .!= 0
    J = PETSc.PetscMat(petsclib, MPI.COMM_SELF, sparse(Float64.(pattern)))
    u = PETSc.PetscVec(petsclib, fill(0.5, n))
    F = PETSc.PetscVec(petsclib, zeros(n))

    snes = PETSc.SNES(petsclib, MPI.COMM_SELF; snes_rtol = 1e-12, opts...)
    PETSc.set_function!(snes, F) do F, _, u
        PETSc.with_local_array!((F, u); write = (true, false)) do F, u
            residual!(F, u, x)
        end
    end
    PETSc.set_snes_jacobian!(snes, J) do J, _, u
        jacobian!(J, u[:], x)
        PETSc.assemble!(J)
    end
    PETSc.solve!(u, snes)

    result = (; u = u[:], niter = PETSc.iteration_number(snes))
    foreach(PETSc.destroy!, (snes, J, F, u))
    return result
end

if abspath(PROGRAM_FILE) == @__FILE__
    n = 21
    r = solve_snes_ex2(n)
    x = range(0, 1; length = n)
    max_error = maximum(abs.(r.u .- x .^ 3))
    @printf("%d Newton iterations, max |u − x³| = %.3e\n", r.niter, max_error)
    max_error < 1e-10 || error("u differs from x³ by $max_error")
    PETSc.finalize(petsclib)
end
