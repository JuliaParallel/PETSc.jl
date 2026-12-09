using Test
using PETSc

# Initialized before the include, so the example's own `initialize` does not
# read this process's ARGS
PETSc.initialize(PETSc.getlib(; PetscScalar = Float64))
module Ex51
include(joinpath(@__DIR__, "..", "..", "examples", "ts", "ex51.jl"))
end

@testset "TS ex51 example" begin
    # Observed order from the errors at t = 1 for dt = 0.25 and 0.125
    order(; kwargs...) = log2(Ex51.solve_ex51(; kwargs...).error / Ex51.solve_ex51(; kwargs..., dt = 0.125).error)

    @testset "$(kw) has order ≥ $p" for (kw, p) in (
            ((;), 3),                                       # ra34pw2
            ((; ts_type = "rk", ts_rk_type = "3bs"), 3),
            ((; ts_type = "rk", ts_rk_type = "5dp"), 5),
        )
        @test order(; kw...) > p - 0.2
    end

    # s-stage Gauss has order 2s; at s = 3 the default SNES tolerance caps the accuracy
    @testset "Gauss, $s stages" for s in 1:3
        @test order(; form = "implicit", ts_irk_nstages = s, snes_rtol = "1e-14", snes_atol = "1e-14") > 2s - 0.2
    end

    # Repeated solves give the same answer
    @test Ex51.solve_ex51().error == Ex51.solve_ex51().error

    # The matrix-free Jacobian matches the assembled one
    @test Ex51.solve_ex51(; form = "implicit", ts_irk_nstages = 2, snes_mf = "").error ≈
          Ex51.solve_ex51(; form = "implicit", ts_irk_nstages = 2).error rtol = 1e-3

    # TSIRK needs the assembled Jacobian to build its KAIJ stage matrix
    @test_throws "not of type KAIJ" Ex51.solve_ex51(; form = "implicit", snes_mf_operator = "")

    # PETSc keeps TSIRKRegisterAllCalled set after PetscFinalize, so without the
    # reset in `initialize` Gauss would be unknown after a reinit
    e = Ex51.solve_ex51(; form = "implicit", ts_irk_nstages = 2).error
    PETSc.finalize(Ex51.petsclib)
    PETSc.initialize(Ex51.petsclib)
    @test Ex51.solve_ex51(; form = "implicit", ts_irk_nstages = 2).error == e
end

PETSc.finalize(PETSc.getlib(; PetscScalar = Float64))
