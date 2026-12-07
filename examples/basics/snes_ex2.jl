#=
  snes_ex2.jl: Newton's method for u″ + u² = f on [0, 1], after PETSc's snes/tutorials/ex2.c

    u″ + u² = 6x + x⁶,   u(0) = 0,   u(1) = 1,   exact u = x³
  Central differences on n points. The Jacobian tridiag(1, −2 + 2h²uᵢ, 1)/h² is
  coded by hand, or with -ad_jacobian computed by ForwardDiff from the residual.
  The ForwardDiff Jacobian is dense, which is fine for a few dozen points;
  dmstag/dmstag_stokes.jl has one that follows the stencil. Serial: the matrix
  is built from a Julia SparseMatrixCSC.

  Oracle: the central second difference is exact for a cubic, so the discrete
  solution is x³ up to the Newton tolerance.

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

# The residual: the boundary values, and u″ + u² − f inside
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

# Only the nonzeros go in: the matrix has the tridiagonal pattern
ad_jacobian!(J, u, x) = copyto!(J, sparse(jacobian(v -> residual!(similar(v), v, x), u)))

"""
    solve_snes_ex2(n = 21; ad_jacobian = false, opts...)

Solve on `n` points from the initial guess u = 0.5; `opts` are PETSc options for the SNES.
Returns `(; u, niter)`.
"""
function solve_snes_ex2(n = 21; ad_jacobian = false, opts...)
    x = range(0, 1; length = n)
    jacobian! = ad_jacobian ? ad_jacobian! : hand_jacobian!

    # The matrix gets the tridiagonal pattern of the hand-coded Jacobian
    pattern = sparse(hand_jacobian!(zeros(n, n), zeros(n), x) .!= 0)
    J = PETSc.PetscMat(petsclib, MPI.COMM_SELF, Float64.(pattern))
    u = PETSc.PetscVec(petsclib, fill(0.5, n))
    F = PETSc.PetscVec(petsclib, zeros(n))

    snes = PETSc.SNES(petsclib, MPI.COMM_SELF; snes_rtol = 1e-12, opts...)

    PETSc.set_function!(snes, F) do F, _, u
        PETSc.with_local_array!((F, u); write = (true, false)) do F, u
            residual!(F, u, x)
        end
    end

    PETSc.set_snes_jacobian!(snes, J) do J, _, u
        # u[:] copies the iterate into a Vector; J[i, j] = v sets one entry
        jacobian!(J, u[:], x)
        PETSc.assemble!(J)
    end

    PETSc.solve!(u, snes)

    result = (; u = u[:], niter = PETSc.iteration_number(snes))
    foreach(PETSc.destroy!, (snes, J, F, u))
    return result
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    r = solve_snes_ex2(; ad_jacobian = get(PETSc.global_options(petsclib), :ad_jacobian, false))
    max_error = maximum(abs.(r.u .- range(0, 1; length = length(r.u)) .^ 3))
    @printf("%d Newton iterations, max |u − x³| = %.3e\n", r.niter, max_error)
    max_error < 1e-10 || error("u differs from x³ by $max_error")
    PETSc.finalize(petsclib)
end
