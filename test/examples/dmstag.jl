# Checks examples/dmstag/dmstag_stokes.jl: second-order convergence to a manufactured
# solution, the iterative solve against a direct one at 16², and iteration counts that
# stay flat under refinement.
# In its own module: the example defines its globals (petsclib, PC, ...) at top level
module DMStagStokesTest
using Test
using PETSc, MPI
using PETSc: LibPETSc

include(joinpath(pkgdir(PETSc), "examples", "dmstag", "dmstag_stokes.jl"))

# The fields of the example's iterative solve of the sinker
function iterative(n; options...)
    comm = MPI.COMM_WORLD
    dm, A, P, b = stokes_system(petsclib, comm, n, sinker(1e4))
    ksp = stokes_solver(dm, A, P; levels = default_levels(n), options...)
    x = PETSc.global_vec(dm)
    PETSc.solve!(x, ksp, b)
    sol = owned_fields(dm, x, 1 / n)
    foreach(PETSc.destroy!, (ksp, x, b, P, A, dm))
    return sol
end

# LU on A. In a closed box A is singular, since the pressure is defined up to a constant,
# so the pressure in the first cell is fixed at zero. The zero pressure block needs a
# pivoting LU, so A is factored dense through LAPACK, which every PETSc build has.
function direct(n)
    comm = MPI.COMM_WORLD
    dm, A, P, b = stokes_system(petsclib, comm, n, sinker(1e4))
    PETSc.zero_rows_local!(A, dm, [PETSc.stencil(dm, PC, (1, 1))]; diag = 1.0)
    Ad = LibPETSc.MatConvert(petsclib, A, LibPETSc.MATDENSE, LibPETSc.MAT_INITIAL_MATRIX)
    ksp = PETSc.KSP(Ad; ksp_type = "preonly", pc_type = "lu")
    x = PETSc.global_vec(dm)
    PETSc.solve!(x, ksp, b)
    sol = owned_fields(dm, x, 1 / n)
    foreach(PETSc.destroy!, (ksp, x, b, P, Ad, A, dm))
    return sol
end

demean(P) = P .- sum(P) / length(P)

@testset "dmstag_stokes" begin
    @testset "second order on a manufactured solution" begin
        coarse = solve_stokes(; n = 16, problem = "mms")
        fine   = solve_stokes(; n = 32, problem = "mms")
        for field in (:vx, :vy, :P)
            order = log2(coarse.errors[field] / fine.errors[field])
            @test 1.9 < order < 2.1
        end
        @test fine.max_div < 1e-8
    end
    @testset "matches a direct solve" begin
        it = iterative(16; ksp_rtol = 1e-10)
        lu = direct(16)
        V = maximum(abs, lu.Vy)
        @test maximum(abs, it.Vx - lu.Vx) < 1e-7 * V
        @test maximum(abs, it.Vy - lu.Vy) < 1e-7 * V
        @test maximum(abs, demean(it.P) - demean(lu.P)) < 1e-7 * maximum(abs, lu.P)
        @test abs(sum(it.P)) / length(it.P) < 1e-10 * maximum(abs, it.P)  # the null space is removed
    end
    @testset "iterations do not grow with the grid" begin
        # From 64² on the sinker's outline is resolved and the count settles
        n64  = solve_stokes(; n = 64).iterations
        n128 = solve_stokes(; n = 128).iterations
        @test n64 < 40
        @test n128 <= 1.2 * n64
    end
end
end
