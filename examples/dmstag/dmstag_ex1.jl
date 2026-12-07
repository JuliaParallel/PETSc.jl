# INCLUDE IN MPI TEST
#=
  dmstag_ex1.jl: u″ = c on [0, 1] in mixed form on a 1D staggered grid
  Port of PETSc dm/impls/stag/tutorials/ex1.c

    p′ = c,   p − u′ = 0,   u(0) = a,   u(1) = b

  u lives on the vertices and p on the elements, with centered differences.
  GMRES with a Schur fieldsplit: the p′ = c rows have a zero diagonal, and
  eliminating p, whose block is the identity, leaves a Laplacian on u, solved by
  algebraic multigrid. (ex1.c uses Jacobi, which stalls beyond 15 elements.)
  Shows the stencil API: `stencil`, `set_values!` and `with_field_views!`.

  Check: the scheme is exact for the solution
    u = a + (b − a − c/2) x + c x²/2,   p = b − a − c/2 + c x,
  so the error is roundoff, on any number of ranks.

  Usage (from the examples/ directory):
    julia --project dmstag/dmstag_ex1.jl -stag_grid_x 20 -a 1.33 -b 7.22 -c 347.2
    mpiexec -n 4 julia --project dmstag/dmstag_ex1.jl -stag_grid_x 1000 -ksp_monitor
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
u_exact(x, a, b, c) = a + (b - a - c / 2) * x + c / 2 * x^2
p_exact(x, a, b, c) = b - a - c / 2 + c * x

# ============================================================================
#   Discretization
# ============================================================================
# The vertices and elements this rank owns. The last rank also owns the vertex
# at x = 1, the lower vertex of the partial element nx + 1.
function owned(dm)
    c = PETSc.corners(dm)
    return (; vertices = c.lower[1]:(c.upper[1] + c.nextra[1]), elements = c.lower[1]:c.upper[1])
end

# Global vector with u(i, x) at vertex i and p(i, x) at element i, x its coordinate
function fill_fields!(v, dm, u, p)
    o = owned(dm)
    fields = (PETSc.vertex_location(dm) => 0, PETSc.element_location(dm) => 0)
    vl = PETSc.local_vec(dm)
    PETSc.with_product_coordinates(dm) do X
        PETSc.with_field_views!(dm, vl; fields, read = false) do (U, P)
            # X[i, 1] is the lower vertex of element i, X[i, 2] its centre
            U[o.vertices] .= u.(o.vertices, X[o.vertices, 1])
            P[o.elements] .= p.(o.elements, X[o.elements, 2])
        end
    end
    PETSc.local_to_global!(v, dm, vl)
    PETSc.destroy!(vl)
    return v
end

"""
    assemble_operator(dm, h) -> A

The matrix of the mixed problem on the elements of width `h`: the identity on
the two boundary vertices, (pᵢ − pᵢ₋₁)/h at the other vertices and pᵢ − (uᵢ₊₁ − uᵢ)/h
on the elements.
"""
function assemble_operator(dm, h)
    nx = size(dm)[1]
    A = PETSc.PetscMat(dm)
    vertex(i)  = PETSc.stencil(dm, PETSc.vertex_location(dm), (i,))
    element(i) = PETSc.stencil(dm, PETSc.element_location(dm), (i,))
    o = owned(dm)

    for i in o.vertices
        if i in (1, nx + 1)
            PETSc.set_values!(A, dm, [vertex(i)], [vertex(i)], [1.0])
        else
            # (pᵢ − pᵢ₋₁)/h = c; the explicit zero diagonal lets a direct solver pivot
            PETSc.set_values!(A, dm, [vertex(i)], [element(i), element(i - 1), vertex(i)], [1 / h, -1 / h, 0.0])
        end
    end

    for i in o.elements
        PETSc.set_values!(A, dm, [element(i)], [element(i), vertex(i + 1), vertex(i)], [1.0, -1 / h, 1 / h])
    end

    PETSc.assemble!(A)
    return A
end

# ============================================================================
#   Solve
# ============================================================================
"""
    solve_ex1(; nx = 10, a = 1.0, b = 2.0, c = 1.0, opts...)

Solve the mixed problem on `nx` elements (`-stag_grid_x` overrides it); `opts` are PETSc options for the DMStag and the KSP.
Returns `(; nx, rel_error, niter)`, `rel_error` being ‖x − x_exact‖₂ / ‖x_exact‖₂ over all unknowns.
"""
function solve_ex1(; nx = 10, a = 1.0, b = 2.0, c = 1.0, opts...)
    dm = PETSc.DMStag(petsclib, MPI.COMM_WORLD, (PETSc.DM_BOUNDARY_NONE,), (nx,), (1, 1);
                      stencil_width = 1, stencil_type = :box, opts...)
    PETSc.set_uniform_coordinates!(dm, (0.0,), (1.0,))
    nx = size(dm)[1]

    # Boundary values on the end vertices, p′ = c on the others, p − u′ = 0 on the elements
    rhs_u(i, _) = i == 1 ? a : i == nx + 1 ? b : c
    rhs = fill_fields!(PETSc.global_vec(dm), dm, rhs_u, (_, _) -> 0.0)
    A = assemble_operator(dm, 1 / nx)

    x = PETSc.global_vec(dm)
    # Split by the zero diagonal: Ŝ = A₁₁ − A₁₀ diag(A₀₀)⁻¹ A₀₁ is exact, since A₀₀ = I
    ksp = PETSc.KSP(A; ksp_type = "gmres", ksp_rtol = 1e-12,
                    pc_type = "fieldsplit", pc_fieldsplit_detect_saddle_point = true,
                    pc_fieldsplit_type = "schur", pc_fieldsplit_schur_precondition = "selfp",
                    fieldsplit_0_ksp_type = "preonly", fieldsplit_1_ksp_type = "preonly",
                    fieldsplit_1_pc_type = "gamg", opts...)
    PETSc.solve!(x, ksp, rhs)
    niter = PETSc.iteration_number(ksp)

    # ‖x − x_exact‖ / ‖x_exact‖
    x_exact = fill_fields!(PETSc.global_vec(dm), dm, (_, x) -> u_exact(x, a, b, c), (_, x) -> p_exact(x, a, b, c))
    scale = norm(x_exact)
    axpy!(-1, x_exact, x)
    rel_error = norm(x) / scale

    foreach(PETSc.destroy!, (x_exact, ksp, x, A, rhs, dm))
    return (; nx, rel_error, niter)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    db = PETSc.global_options(petsclib)
    params = (; nx = get(db, :nx, 10), a = get(db, :a, 1.0), b = get(db, :b, 2.0), c = get(db, :c, 1.0))
    result = solve_ex1(; PETSc.parse_options(cli)..., params...)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 &&
        println("$(result.nx) elements, $(result.niter) GMRES iterations, relative error $(result.rel_error)")
    # Exact for a quadratic: only the solver's 10⁻¹² residual remains, times κ(A) ~ nx²
    result.rel_error < 1e-12 * result.nx^2 || error("dmstag_ex1: relative error $(result.rel_error) is above roundoff")
    PETSc.finalize(petsclib)
end
