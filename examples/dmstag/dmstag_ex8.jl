# INCLUDE IN MPI TEST
#=
  dmstag_ex8.jl: −u″ = x − ½ on [0, 1], u(0) = u(1) = 0, with geometric
  multigrid on a 1D DMStag. Port of PETSc dm/impls/stag/tutorials/ex8.c.

  u on the vertices, the 3-point stencil, CG with a Galerkin V-cycle whose
  levels come from coarsening the DMStag. The exact solution
  u = x²/4 − x³/6 − x/12 is a cubic, which the stencil reproduces exactly at the
  vertices (its error is h²u⁗/12 = 0), so anything above roundoff is a bug.

  Usage (from the examples/ directory):
    julia --project dmstag/dmstag_ex8.jl -ksp_monitor
    mpiexec -n 4 julia --project dmstag/dmstag_ex8.jl -stag_grid_x 512 -pc_mg_levels 7 -ksp_converged_reason
=#
using PETSc, MPI
using LinearAlgebra: norm, axpy!

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
PETSc.initialize(petsclib; options = cli)

# ============================================================================
#   Physics
# ============================================================================
forcing(x) = x - 0.5
u_exact(x) = x^2 / 4 - x^3 / 6 - x / 12

# ============================================================================
#   Discretization
# ============================================================================
# The vertices this rank owns: the last rank also owns vertex N + 1, at x = 1
function owned_vertices(dm)
    c = PETSc.corners(dm)
    return c.lower[1]:(c.upper[1] + c.nextra[1])
end

# Global vector with f(i) at each vertex i
function fill_vertices!(v, dm, f)
    vertices = owned_vertices(dm)
    vl = PETSc.local_vec(dm)
    fields = (PETSc.vertex_location(dm) => 0,)
    PETSc.with_field_views!(dm, vl; fields, read = false) do (U,)
        U[vertices] .= f.(vertices)
    end
    PETSc.local_to_global!(v, dm, vl)
    PETSc.destroy!(vl)
    return v
end

# (−uᵢ₋₁ + 2uᵢ − uᵢ₊₁) inside, the identity on the two boundary vertices. The
# boundary values are zero, so leaving their columns out keeps A symmetric.
function assemble_laplacian(dm)
    N = size(dm)[1]
    A = PETSc.PetscMat(dm)
    vertex(i) = PETSc.stencil(dm, PETSc.vertex_location(dm), (i,))
    for i in owned_vertices(dm)
        if i in (1, N + 1)
            PETSc.set_values!(A, dm, [vertex(i)], [vertex(i)], [1.0])
        else
            cols, vals = [vertex(i)], [2.0]
            for k in (i - 1, i + 1)
                if 1 < k < N + 1
                    push!(cols, vertex(k))
                    push!(vals, -1.0)
                end
            end
            PETSc.set_values!(A, dm, [vertex(i)], cols, vals)
        end
    end
    PETSc.assemble!(A)
    return A
end

# ============================================================================
#   Solve
# ============================================================================
# Max error relative to max |u| on N elements, unless -stag_grid_x says otherwise
function solve_ex8(N; opts...)
    dm = PETSc.DMStag(petsclib, MPI.COMM_WORLD, (PETSc.DM_BOUNDARY_NONE,), (N,), (1, 0);
                      stencil_width = 1, stencil_type = :box, opts...)
    N = size(dm)[1]
    x(i) = (i - 1) / N

    # h² f on the interior vertices, the boundary values 0 on the others
    A = assemble_laplacian(dm)
    rhs(i) = i in (1, N + 1) ? 0.0 : forcing(x(i)) / N^2
    b = fill_vertices!(PETSc.global_vec(dm), dm, rhs)

    # The KSP keeps the DM for the multigrid hierarchy only; A and b are ours
    ksp = PETSc.KSP(dm; ksp_type = "cg", ksp_rtol = 1e-12,
                    pc_type = "mg", pc_mg_galerkin = true, pc_mg_levels = 4, opts...)
    PETSc.set_operators!(ksp, A)
    PETSc.set_dm_active!(ksp, false)
    u = PETSc.global_vec(dm)
    PETSc.solve!(u, ksp, b)
    niter = PETSc.iteration_number(ksp)

    # max |u − u_exact| / max |u_exact|
    err = fill_vertices!(PETSc.global_vec(dm), dm, i -> u_exact(x(i)))
    scale = norm(err, Inf)
    axpy!(-1, u, err)
    rel_error = norm(err, Inf) / scale

    foreach(PETSc.destroy!, (err, u, ksp, b, A, dm))
    return (; N, rel_error, niter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = solve_ex8(get(PETSc.global_options(petsclib), :N, 64))
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        println("$(r.N) elements, $(r.niter) CG iterations, relative error $(r.rel_error)")
    end
    # Only the solver's 1e-12 residual is left, amplified by κ(A) ~ N²
    r.rel_error < 1e-12 * r.N^2 || error("relative error $(r.rel_error) is above roundoff")
    PETSc.finalize(petsclib)
end
