using PETSc
using Test

using .PETScTestUtils: find_sources, has_mumps, run_script

# Without MUMPS, PETSc has no parallel LU: the Stokes examples (those that
# include stokes_fe.jl) factor each fieldsplit block on every rank instead
const REDUNDANT_LU = `-fieldsplit_velocity_pc_type redundant -fieldsplit_pressure_pc_type redundant`
stokes_args(file) = !has_mumps() && occursin("stokes_fe.jl", read(file, String)) ? REDUNDANT_LU : ``

@testset "mpi examples" begin
  examples_dir = joinpath(pkgdir(PETSc), "examples")
  examples = find_sources(examples_dir)
  filter!(file -> readline(file) == "# INCLUDE IN MPI TEST", examples)

  @testset "$(basename(example))" for example in examples
    @info "MPI example $example"
    @test run_script(example, stokes_args(example); nranks = 4)
  end
end
