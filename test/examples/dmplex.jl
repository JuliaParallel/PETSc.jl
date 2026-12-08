# Runs the DMPlex examples with the options that change their physics or their
# solver. Each run checks itself against its oracle (an observed convergence
# order, or an exact solution in the element space) and exits with an error
# when the check fails.
using PETSc
using PETSc: LibPETSc
using Test

using .PETScTestUtils: run_script

const DMPLEX = joinpath(pkgdir(PETSc), "examples", "dmplex")

# Q2 velocity with discontinuous P1 pressure
const P1_DISC = `-pres_petscspace_poly_tensor 0 -pres_petscdualspace_lagrange_continuity 0`

# The 3D Stokes examples factor the velocity block with MUMPS, which a PETSc
# built without it (scripts/build_petsc.sh) lacks: there they use PETSc's LU
const VELOCITY_LU =
    LibPETSc.PetscHasExternalPackage(PETSc.getlib(; PetscScalar = Float64), "mumps") ? `` :
    `-fieldsplit_velocity_pc_factor_mat_solver_type petsc`

@testset "dmplex examples with options" begin
    @testset "ex12.jl $args" for args in (
            `-coeff nonlinear`,
            `-bc neumann`,
            `-bc neumann -petscspace_degree 2`,
            `-dim 3 -N 4`,
            `-coeff nonlinear -dm_refine_hierarchy 2 -snes_type fas -fas_levels_snes_type newtonls -fas_coarse_pc_type lu`,
        )
        @test run_script(joinpath(DMPLEX, "ex12.jl"), args)
    end

    @testset "ex17.jl $args" for args in (
            `-sol_type elas_trig`,
            `-sol_type elas_trig -displacement_petscspace_degree 2`,
            `-sol_type elas_quad -displacement_petscspace_degree 2`,
            `-sol_type elas_axial_disp`,
            `-dim 3 -N 4`,
        )
        @test run_script(joinpath(DMPLEX, "ex17.jl"), args)
    end

    @testset "ex62.jl $args" for args in (
            `-sol quadratic`,
            `-sol quadratic -dim 3 -N 2`,
            `-sol quadratic -mu 3`,
            `-simplex 0 $P1_DISC`,
            `-dm_refine_hierarchy 2 -ksp_type fgmres -pc_use_amat -pc_type fieldsplit -pc_fieldsplit_type schur
             -pc_fieldsplit_schur_fact_type full -fieldsplit_velocity_pc_type mg -fieldsplit_velocity_pc_mg_galerkin
             -fieldsplit_pressure_ksp_rtol 1e-10 -fieldsplit_pressure_pc_type jacobi`,
        )
        @test run_script(joinpath(DMPLEX, "ex62.jl"), args)
    end

    @testset "ex69.jl $args" for args in (
            `-m 2 -n 1 -B 3`,
            `-vel_petscspace_degree 1 -pres_petscspace_degree 0`,
            P1_DISC,
            `-simplex 1`,
        )
        @test run_script(joinpath(DMPLEX, "ex69.jl"), args)
    end

    # The default run, the trig order check, is in examples.jl. Each bg run checks
    # τ_II = 2η ε_II (1 − r^k) in every cell: power law, cutoffs, Maxwell, 3D
    @testset "ex62b.jl $args" for args in (
            `-sol bg -n_bg 3 -G_bg 1 -dt 0.1 -nsteps 5`,
            `-sol bg -n_bg 3 -eps0_bg 0.5 -eta_min_bg 0.1 -eta_max_bg 3 -G_bg 2 -dt 0.05 -nsteps 3 -exx_bg 0.3 -eyy_bg -0.3`,
            `-sol bg -dim 3 -mesh_h 1.0 -exx_bg 1 -eyy_bg 0.5 -G_bg 1 -nsteps 2 $VELOCITY_LU`,
        )
        @test run_script(joinpath(DMPLEX, "ex62b.jl"), args)
    end

    # The default run, a dense inclusion sinking for 2 steps, is in examples.jl
    @testset "ex62b_sinking.jl $args" for args in (`-dim 3 -mesh_h 1.0 -nsteps 1 $VELOCITY_LU`,)
        @test run_script(joinpath(DMPLEX, "ex62b_sinking.jl"), args)
    end

    # ex69.c's q2p1fetidp test: FETI-DP on a MATIS operator, one subdomain per rank
    @testset "ex69.jl FETI-DP, 4 ranks" begin
        args = `-dm_mat_type is -mat_is_localmat_type aij -petscpartitioner_type simple $P1_DISC
                -pres_petscdualspace_lagrange_node_endpoints 0 -ksp_error_if_not_converged
                -ksp_type fetidp -ksp_fetidp_saddlepoint -fetidp_ksp_type cg -fetidp_ksp_norm_type natural
                -fetidp_ksp_rtol 1e-12 -fetidp_bddc_pc_bddc_detect_disconnected -fetidp_bddc_pc_bddc_symmetric
                -fetidp_bddc_pc_bddc_vertex_size 3 -fetidp_bddc_pc_bddc_graph_maxcount 2
                -fetidp_bddc_pc_bddc_coarse_redundant_pc_type svd -fetidp_bddc_pc_bddc_dirichlet_pc_type svd
                -fetidp_bddc_pc_bddc_neumann_pc_type svd`
        @test run_script(joinpath(DMPLEX, "ex69.jl"), args; nranks = 4)
    end
end
