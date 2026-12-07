using PETSc
using Test

using .PETScTestUtils: find_sources, run_script

@testset "mpi examples" begin
  examples_dir = joinpath(pkgdir(PETSc), "examples")
  examples = find_sources(examples_dir)
  filter!(file -> readline(file) == "# INCLUDE IN MPI TEST", examples)

  @testset "$(basename(example))" for example in examples
    @info "MPI example $example"
    @test run_script(example; nranks = 4)
  end
end
