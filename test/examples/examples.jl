using PETSc
using Test

using .PETScTestUtils: find_sources, run_script

@testset "examples" begin
  examples_dir = joinpath(pkgdir(PETSc), "examples")
  examples = find_sources(examples_dir)
  filter!(file -> readline(file) != "# EXCLUDE FROM TESTING", examples)

  @testset "$(basename(example))" for example in examples
    @info "Example $example"
    @test run_script(example)
  end

  # The runs above pass no options; ex19 takes PETSc options on its command line
  @testset "ex19.jl with options" begin
    args = `-da_grid_x 9 -da_grid_y 9 -pc_type mg -pc_mg_levels 2 -snes_converged_reason`
    @test run_script(joinpath(examples_dir, "dmda", "ex19.jl"), args)
  end

  # An option nothing reads fails the run, so a misspelled option cannot pass unnoticed
  @testset "an unread option fails run_script" begin
    @test !run_script(joinpath(examples_dir, "basics", "laplacian.jl"), `-N 21 -not_an_option 1`)
  end

  # The lateral fluxes and boundaries exist only from 2-D on
  @testset "porosity_waves.jl -dim 2" begin
    @test run_script(joinpath(examples_dir, "dmda", "porosity_waves.jl"), `-dim 2`)
  end
end
