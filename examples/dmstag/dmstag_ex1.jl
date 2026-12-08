# INCLUDE IN MPI TEST
#=
  dmstag_ex1.jl: u″ = c on [0, 1] in mixed form, p′ = c and p − u′ = 0, with
  u(0) = a and u(1) = b, on a 1D staggered grid.
  Port of PETSc dm/impls/stag/tutorials/ex1.c.

  u sits on the vertices and p on the elements. The p′ = c rows have a zero
  diagonal, so we use GMRES with a Schur fieldsplit: the p block is the
  identity, and eliminating it leaves a Laplacian on u for algebraic multigrid.
  (ex1.c uses Jacobi, which stalls past 15 elements.) The point of the example
  is the stencil API: stencil, set_values! and with_field_views!.

  The scheme is exact for u = a + (b − a − c/2) x + c x²/2, p = b − a − c/2 + c x,
  so the script fails on anything above roundoff, on any number of ranks.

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
const db = PETSc.global_options(petsclib)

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
    vertices = c.lower[1]:(c.upper[1] + c.nextra[1])
    elements = c.lower[1]:c.upper[1]
    return (; vertices, elements)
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

# Identity on the two boundary vertices, (pᵢ − pᵢ₋₁)/h at the other vertices,
# pᵢ − (uᵢ₊₁ − uᵢ)/h on the elements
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
# Relative error ‖x − x_exact‖ / ‖x_exact‖ over all unknowns, on nx elements
# unless -stag_grid_x says otherwise
function solve_ex1(; nx = get(db, :nx, 10),
                     a  = get(db, :a, 1.0),
                     b  = get(db, :b, 2.0),
                     c  = get(db, :c, 1.0),
                     opts...)
    dm = PETSc.DMStag(petsclib, MPI.COMM_WORLD, (PETSc.DM_BOUNDARY_NONE,), (nx,), (1, 1);
                      stencil_width = 1, stencil_type = :box, opts...)
    PETSc.set_uniform_coordinates!(dm, (0.0,), (1.0,))
    nx = size(dm)[1]

    # Boundary values on the end vertices, p′ = c on the others, p − u′ = 0 on the elements
    function rhs_u(i, _)
        i == 1      && return a
        i == nx + 1 && return b
        return c
    end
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
    u(_, x) = u_exact(x, a, b, c)
    p(_, x) = p_exact(x, a, b, c)
    x_exact = fill_fields!(PETSc.global_vec(dm), dm, u, p)
    scale = norm(x_exact)
    axpy!(-1, x_exact, x)
    rel_error = norm(x) / scale

    foreach(PETSc.destroy!, (x_exact, ksp, x, A, rhs, dm))
    return (; nx, rel_error, niter)
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = solve_ex1()
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        println("$(r.nx) elements, $(r.niter) GMRES iterations, relative error $(r.rel_error)")
    end
    # Only the solver's 1e-12 residual is left, amplified by κ(A) ~ nx²
    r.rel_error < 1e-12 * r.nx^2 || error("relative error $(r.rel_error) is above roundoff")
    PETSc.finalize(petsclib)
end
