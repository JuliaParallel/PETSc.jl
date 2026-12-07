#=
  ex62b_sinking.jl: a dense inclusion sinking through a Maxwell matrix, on a moving mesh

  The model of ex62b.jl (see its header and inclusion_stokes.jl) with the body
  force f = −ρ g ŷ (−ẑ in 3D) and no slip on the walls. After each step the mesh
  moves with the flow, x ← x + Δt u at the vertices, and carries the phase and
  τ_old along. -vtk_output writes velocity, pressure, τ and τ_II at every step,
  with a ParaView .pvd collection.

  Check: the inclusion is denser than the matrix, so the velocity at its center
  points down at every step.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62b_sinking.jl
    julia --project dmplex/ex62b_sinking.jl -dt 0.01 -nsteps 20 -vtk_output sinking.vtu
  Material options as in ex62b.jl; the defaults here are -rho_inclusion 2,
  -mu_inclusion 100 and -G_bg 10.
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]

const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)

# f0_p, the coupling, set_stokes_ds!, SCHUR_LU and field_l2diff!
include("stokes_fe.jl")
# The rheology, the Gmsh mesh, the auxiliary stress and the material options
include("inclusion_stokes.jl")
include("vtk_tensor.jl")

# ============================================================================
#   Physics
# ============================================================================
# f0 = −f = ρg ŷ (3D: ẑ)
function f0_gravity_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    fill!(f0, 0)
    f0[dim] = material(c, phase_of(a, aOff), 6) * gravity(c)
    return
end

zero_fn(t, x, u, ctx) = (fill!(u, 0); nothing)

# Output fields: velocity, pressure, τ as a 3 × 3 tensor (zero padded in 2D), τ_II
out_pressure(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, p) = (p[1] = u[uOff[2]+1]; nothing)
function out_stress(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out)
    τ = old_stress(a, aOff, dim)
    fill!(out, 0)
    for i in 0:dim-1, j in 0:dim-1
        out[3i+j+1] = τ[i*dim+j+1]
    end
    return
end
out_τII(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out) = (out[1] = sqrt(sum(abs2, old_stress(a, aOff, dim)) / 2); nothing)

copy_velocity(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, v) = (v .= u[1:dim]; nothing)
const zero_fn_ptr       = PETSc.@simple_fn(petsclib, zero_fn)
const f0_gravity_u_ptr  = PETSc.@residual_fn(petsclib, f0_gravity_u, dim_)
const out_pressure_ptr  = PETSc.@residual_fn(petsclib, out_pressure, 1)
const out_stress_ptr    = PETSc.@residual_fn(petsclib, out_stress, 9)
const out_τII_ptr       = PETSc.@residual_fn(petsclib, out_τII, 1)
const copy_velocity_ptr = PETSc.@residual_fn(petsclib, copy_velocity, dim_)

# A dense, stiff-walled inclusion in a viscoelastic matrix
const SINKING_DEFAULTS = (rho_inclusion = 2.0, mu_inclusion = 100.0, G_bg = 10.0)

# ============================================================================
#   Moving mesh and output
# ============================================================================
# The velocity at the vertices: its Q1 interpolant, whose local layout is the local
# coordinate layout, dim values per vertex in point order
function vertex_velocity!(v_q1, v_q1_local, dm_q1, u)
    PETSc.project_field!(v_q1, dm_q1, 0.0, u, [copy_velocity_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.global_to_local!(v_q1_local, dm_q1, v_q1)
    return v_q1_local
end

# x ← x + Δt v at the vertices of `dms`, which share one mesh
function move_mesh!(dms, v_local, Δt)
    x = LibPETSc.DMGetCoordinatesLocal(petsclib, first(dms))
    length(x) == length(v_local) || error("vertex velocity and coordinates differ in layout")
    LibPETSc.VecAXPY(petsclib, x, Δt, v_local)
    foreach(dm -> LibPETSc.DMSetCoordinatesLocal(petsclib, dm, x), dms)
    return
end

# Vertical velocity at the vertex nearest the origin, over all ranks
function center_velocity(dm, v_local, dim)
    x = LibPETSc.DMGetCoordinatesLocal(petsclib, dm)
    nearest = PETSc.with_local_array!((x, v_local); write = (false, false)) do x, v
        X, V = reshape(x, dim, :), reshape(v, dim, :)
        k = argmin(vec(sum(abs2, X; dims = 1)))
        (sum(abs2, X[:, k]), V[dim, k])
    end
    return last(minimum(MPI.Allgather(nearest, PETSc.comm(dm))))
end

# ParaView collection of the .vtu files written so far, `entries` of (t, path)
function write_pvd(file, entries)
    open(file, "w") do io
        println(io, """<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>""")
        for (t, vtu) in entries
            println(io, """    <DataSet timestep="$(round(t; sigdigits = 10))" file="$(relpath(vtu, dirname(abspath(file))))"/>""")
        end
        println(io, "  </Collection>\n</VTKFile>")
    end
end

# Write velocity, pressure and τ at the vertices, τ_II and the phase per cell, to `file`
function write_output(dm_out, u, file, dim)
    out = PETSc.global_vec(dm_out)
    PETSc.set_name!(out, "")
    PETSc.project_field!(out, dm_out, 0.0, u, [copy_velocity_ptr, out_pressure_ptr, out_stress_ptr, out_τII_ptr, keep_phase_ptr];
        mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.save_vtk(out, file)
    PETSc.destroy!(out)
    MPI.Comm_rank(PETSc.comm(dm_out)) == 0 && vtk_merge_tensor(file, "tau")
    return
end

# ============================================================================
#   Solve
# ============================================================================
"""
    solve_sinking(; dim = 2, mesh_h = 0.25, mesh_h_inclusion = mesh_h / 2, R = 0.3, gravity = 1.0,
                  dt = 0.05, nsteps = 2, vel_degree = 2, pres_degree = 1, vtk_output = nothing,
                  materials = material_constants(PETSc.global_options(petsclib); defaults = SINKING_DEFAULTS), opts...)

Take `nsteps` steps of `dt`, moving the mesh after each; `opts` are PETSc options for the mesh and the solver.
Returns `(; iterations, w_center, τII)`: the Newton iterations and the vertical velocity at the inclusion center of each step, and the τ_II range after the last.
"""
function solve_sinking(; dim = 2, mesh_h = 0.25, mesh_h_inclusion = mesh_h / 2, R = 0.3, gravity = 1.0,
        dt = 0.05, nsteps = 2, vel_degree = 2, pres_degree = 1, vtk_output = nothing,
        materials = material_constants(PETSc.global_options(petsclib); defaults = SINKING_DEFAULTS), opts...)
    matrix, inclusion = materials
    dim in (2, 3)     || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    0 < R < 1         || throw(ArgumentError("-R must lie in (0, 1), got $R"))
    0 < dt < Inf      || throw(ArgumentError("-dt must be positive and finite, got $dt"))
    0 < nsteps        || throw(ArgumentError("-nsteps must be positive, got $nsteps"))
    comm = MPI.COMM_WORLD
    opts = solver_options(NamedTuple(opts), dim)

    p = inclusion_problem(comm; dim, h = mesh_h, h_inclusion = mesh_h_inclusion, R,
                          constants = [matrix; inclusion; gravity; dt], f0_u = f0_gravity_u_ptr, u_b = zero_fn_ptr,
                          vel_degree, pres_degree, opts...)

    # Vertex velocity for moving the mesh, and the output fields
    dm_q1 = clone_with_fields(p.dm, p.fe_u, (PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, dim, false, 1),))
    v_q1, v_q1_local = PETSc.global_vec(dm_q1), PETSc.local_vec(dm_q1)
    fes_out = (PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, ncomp, false, 1) for ncomp in (dim, 1, 9))
    fes_out = (fes_out..., discontinuous_fe(dim, 1, 0, "tau_ii_"), discontinuous_fe(dim, 1, 0, "phase_"))
    foreach(PETSc.set_name!, fes_out, ("velocity", "pressure", "tau", "tau_II", "phase"))
    dm_out = clone_with_fields(p.dm, p.fe_u, fes_out)
    PETSc.set_auxiliary_vec!(dm_out, p.aux)
    PETSc.destroy!(p.fe_u)

    iterations, w_center, pvd = Int[], Float64[], Tuple{Float64,String}[]
    rank0 = MPI.Comm_rank(comm) == 0
    stem = vtk_output === nothing ? nothing : splitext(string(vtk_output))[1]
    for step in 1:nsteps
        PETSc.solve!(p.u, p.snes)
        push!(iterations, PETSc.iteration_number(p.snes))
        update_stress!(p)

        if stem !== nothing
            file = nsteps == 1 ? string(vtk_output) : string(stem, "_", lpad(step, 4, '0'), ".vtu")
            write_output(dm_out, p.u, file, dim)
            rank0 && (push!(pvd, (step * dt, abspath(file))); write_pvd(stem * ".pvd", pvd))
        end
        vertex_velocity!(v_q1, v_q1_local, dm_q1, p.u)
        push!(w_center, center_velocity(p.dm, v_q1_local, dim))
        move_mesh!((p.dm, p.dm_aux, dm_q1, dm_out), v_q1_local, dt)
        τII = stress_range(p.aux, dim, comm)
        rank0 && @printf("step %d: %d Newton iterations, center velocity %.6g, τ_II in [%.6g, %.6g]\n",
                         step, iterations[end], w_center[end], τII...)
    end

    τII = stress_range(p.aux, dim, comm)
    foreach(PETSc.destroy!, (p.u, p.snes, p.aux, p.aux_next, v_q1, v_q1_local, dm_out, dm_q1, p.dm_aux, p.dm))
    return (; iterations, w_center, τII)
end

if !isinteractive() && abspath(PROGRAM_FILE) == @__FILE__
    opts = PETSc.parse_options(cli)
    db = PETSc.global_options(petsclib)
    params = (;
        dim              = get(db, :dim, 2),
        mesh_h           = get(db, :mesh_h, 0.25),
        mesh_h_inclusion = get(db, :mesh_h_inclusion, get(db, :mesh_h, 0.25) / 2),
        R                = get(db, :R, 0.3),
        gravity          = get(db, :gravity, 1.0),
        dt               = get(db, :dt, 0.05),
        nsteps           = get(db, :nsteps, 2),
        vel_degree       = get(db, :vel_degree, 2),
        pres_degree      = get(db, :pres_degree, 1),
        vtk_output       = get(db, :vtk_output, nothing),
    )
    r = solve_sinking(; opts..., params...)
    matrix, inclusion = material_constants(db; defaults = SINKING_DEFAULTS)
    # Denser than the matrix with g > 0: f points down at the inclusion, so it sinks
    if inclusion[6] > matrix[6] && params.gravity > 0
        all(<(0), r.w_center) || error("ex62b_sinking: center velocity $(r.w_center), expected downward")
    end
    PETSc.finalize(petsclib)
end
