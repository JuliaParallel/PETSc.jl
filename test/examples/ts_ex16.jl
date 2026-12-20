using Test
using PETSc

# Initialized before the include, so the example's own `initialize` does not
# read this process's ARGS
PETSc.initialize(PETSc.getlib(; PetscScalar = Float64))
module Ex16
include(joinpath(@__DIR__, "..", "..", "examples", "ts", "ex16.jl"))
end

@testset "TS ex16 example" begin
    # No closed form: the reference is an adaptive ARKIMEX 5 run with tight
    # tolerances that stops at t = 0.5 exactly
    ref = Ex16.solve_ex16(; ts_type = "arkimex", ts_arkimex_type = "5", ts_rtol = "1e-12",
        ts_atol = "1e-12", ts_exact_final_time = "matchstep")
    @test ref.final_time == 0.5
    err(r) = maximum(abs.(r.u .- ref.u))
    order(e₁, e₂) = log2(e₁ / e₂)
    fixed_step(method; kwargs...) = Ex16.solve_ex16(;
        ts_type = "arkimex", ts_arkimex_type = method, ts_adapt_type = "none", kwargs...)

    @testset "backward Euler, imex = $imex" for imex in (true, false)
        r₁ = Ex16.solve_ex16(; imex)
        r₂ = Ex16.solve_ex16(; imex, dt = 0.005)
        @test r₁.type == :beuler
        @test r₁.steps == 50
        @test r₁.final_time ≈ 0.5 atol = 100 * eps()
        @test 0.9 < order(err(r₁), err(r₂)) < 1.2
    end

    # Backward Euler solves the same discrete system for both forms
    @test Ex16.solve_ex16(; imex = true).u ≈ Ex16.solve_ex16(; imex = false).u rtol = 1e-7
    @test Ex16.solve_ex16(; mu = 100, imex = true).u ≈
          Ex16.solve_ex16(; mu = 100, imex = false).u rtol = 1e-7

    @testset "ARKIMEX $method, imex = $imex" for method in ("myark2", "ars122"), imex in (true, false)
        e₁ = err(fixed_step(method; imex))
        e₂ = err(fixed_step(method; imex, dt = 0.005))
        @test 1.8 < order(e₁, e₂) < 2.3
    end

    # The higher-order schemes lose order on this stiff problem (μ = 1000),
    # so only their accuracy at dt = 0.01 is checked
    @testset "ARKIMEX $method, imex = $imex" for method in ("ars443", "3", "4", "5"), imex in (true, false)
        @test err(fixed_step(method; imex)) < 5e-5
    end

    output = mktemp() do path, io
        redirect_stdout(() -> Ex16.solve_ex16(; monitor = true), io)
        close(io)
        read(path, String)
    end
    @test occursin("[0.0]", output)
    @test occursin("[0.5]", output)
    @test count('\n', output) == 6
end

PETSc.finalize(PETSc.getlib(; PetscScalar = Float64))
