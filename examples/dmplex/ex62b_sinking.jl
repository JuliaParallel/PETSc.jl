#=
  ex62b_sinking.jl: a dense inclusion sinking through a Maxwell matrix, on a
  mesh that moves with the flow.

  The model of ex62b.jl (see its header and ../shared/inclusion_stokes.jl), with body force
  f = −ρg ŷ (−ẑ in 3D) and no slip on the walls. After each step the vertices
  move by Δt u and carry the phase and τ_old with them. The inclusion is denser
  than the matrix, so the run fails unless the velocity at its center points
  down at every step.

  -vtk_output writes velocity, pressure, τ and τ_II at every step, plus a
  ParaView .pvd collection. Material options as in ex62b.jl; the defaults here
  are -rho_inclusion 2, -mu_inclusion 100 and -G_bg 10.

  Usage (from the examples/ directory):
    julia --project dmplex/ex62b_sinking.jl
    julia --project dmplex/ex62b_sinking.jl -dt 0.01 -nsteps 20 -vtk_output sinking.vtu
=#
using PETSc, MPI, Printf
using PETSc: LibPETSc

# The command line when this file runs as a script, none when it is included
const cli = abspath(PROGRAM_FILE) == (@__FILE__) ? ARGS : String[]
const petsclib = PETSc.getlib(; PetscScalar = Float64)
const PetscInt = PETSc.inttype(petsclib)
PETSc.initialize(petsclib; options = cli)
const db = PETSc.global_options(petsclib)

include(joinpath(@__DIR__, "..", "shared", "stokes_fe.jl"))
include(joinpath(@__DIR__, "..", "shared", "inclusion_stokes.jl"))
include(joinpath(@__DIR__, "..", "shared", "vtk_tensor.jl"))

# ============================================================================
#   Physics
# ============================================================================
# f0 = −f = ρg ŷ (3D: ẑ)
function f0_gravity_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    fill!(f0, 0)
    f0[dim] = law(c, phase_of(a, aOff)).ρ * gravity(c)
    return
end

zero_fn(t, x, u, ctx) = (fill!(u, 0); nothing)

# Output fields: velocity, pressure, τ as a 3 × 3 tensor (zero padded in 2D), τ_II
function out_pressure(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, p)
    p[1] = u[uOff[2]+1]
    return
end

function out_stress(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out)
    τ = old_stress(a, aOff, dim)
    fill!(out, 0)
    for i in 0:dim-1, j in 0:dim-1
        out[3i+j+1] = τ[i*dim+j+1]
    end
    return
end

function out_τII(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out)
    out[1] = sqrt(sum(abs2, old_stress(a, aOff, dim)) / 2)
    return
end

function copy_velocity(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, v)
    v .= view(u, 1:dim)
    return
end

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
    PETSc.project_field!(v_q1, dm_q1, 0.0, u, [copy_velocity_ptr];
                         mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.global_to_local!(v_q1_local, dm_q1, v_q1)
    return v_q1_local
end

# x ← x + Δt v at the vertices of `dms`, which share one mesh
function move_mesh!(dms, v_local, Δt)
    x = LibPETSc.DMGetCoordinatesLocal(petsclib, first(dms))
    length(x) == length(v_local) || error("vertex velocity and coordinates differ in layout")
    LibPETSc.VecAXPY(petsclib, x, Δt, v_local)
    for dm in dms
        LibPETSc.DMSetCoordinatesLocal(petsclib, dm, x)
    end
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
    # Each rank's (distance², w); the nearest vertex of all wins
    _, w = minimum(MPI.Allgather(nearest, PETSc.comm(dm)))
    return w
end

# ParaView collection of the .vtu files written so far, `entries` of (t, path)
function write_pvd(file, entries)
    dir = dirname(abspath(file))
    open(file, "w") do io
        println(io, """<?xml version="1.0"?>""")
        println(io, """<VTKFile type="Collection" version="0.1">""")
        println(io, "  <Collection>")
        for (t, vtu) in entries
            timestep = round(t; sigdigits = 10)
            println(io, """    <DataSet timestep="$timestep" file="$(relpath(vtu, dir))"/>""")
        end
        println(io, "  </Collection>")
        println(io, "</VTKFile>")
    end
end

# Write velocity, pressure and τ at the vertices, τ_II and the phase per cell, to `file`
function write_output(dm_out, u, file)
    out = PETSc.global_vec(dm_out)
    # No name, so the VTK arrays are named after the fields alone, as vtk_merge_tensor expects
    PETSc.set_name!(out, "")
    fields = [copy_velocity_ptr, out_pressure_ptr, out_stress_ptr, out_τII_ptr, keep_phase_ptr]
    PETSc.project_field!(out, dm_out, 0.0, u, fields; mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.save_vtk(out, file)
    PETSc.destroy!(out)
    MPI.Comm_rank(PETSc.comm(dm_out)) == 0 && vtk_merge_tensor(file, "tau")
    return
end

# ============================================================================
#   Solve
# ============================================================================
# Take nsteps steps of dt, moving the mesh after each. Returns the Newton
# iterations and the vertical velocity at the inclusion center of each step, and
# the materials and gravity used.
function solve_sinking(; dim              = get(db, :dim, 2),
                         mesh_h           = get(db, :mesh_h, 0.25),
                         mesh_h_inclusion = get(db, :mesh_h_inclusion, mesh_h / 2),
                         R                = get(db, :R, 0.3),
                         gravity          = get(db, :gravity, 1.0),
                         dt               = get(db, :dt, 0.05),
                         nsteps           = get(db, :nsteps, 2),
                         vel_degree       = get(db, :vel_degree, 2),
                         pres_degree      = get(db, :pres_degree, 1),
                         vtk_output       = get(db, :vtk_output, nothing),
                         opts...)
    dim in (2, 3) || throw(ArgumentError("-dim takes 2 or 3, got $dim"))
    0 < R < 1     || throw(ArgumentError("-R must lie in (0, 1), got $R"))
    0 < dt < Inf  || throw(ArgumentError("-dt must be positive and finite, got $dt"))
    0 < nsteps    || throw(ArgumentError("-nsteps must be positive, got $nsteps"))
    matrix, inclusion = material_constants(db; defaults = SINKING_DEFAULTS)
    comm = MPI.COMM_WORLD
    c = constants(matrix, inclusion, gravity, dt)
    p = inclusion_problem(comm; dim, h = mesh_h, h_inclusion = mesh_h_inclusion, R,
                          refine = 0, constants = c, f0_u = f0_gravity_u_ptr, u_b = zero_fn_ptr,
                          vel_degree, pres_degree, opts...)

    # Vertex velocity for moving the mesh, and the output fields
    q1(ncomp) = PETSc.fe_create_lagrange(petsclib, MPI.COMM_SELF, dim, ncomp, false, 1)
    dm_q1 = clone_with_fields(p.dm, p.fe_u, (q1(dim),))
    v_q1       = PETSc.global_vec(dm_q1)
    v_q1_local = PETSc.local_vec(dm_q1)
    fes_out = (q1(dim), q1(1), q1(9),
               discontinuous_fe(dim, 1, 0, "tau_ii_"), discontinuous_fe(dim, 1, 0, "phase_"))
    for (fe, name) in zip(fes_out, ("velocity", "pressure", "tau", "tau_II", "phase"))
        PETSc.set_name!(fe, name)
    end
    dm_out = clone_with_fields(p.dm, p.fe_u, fes_out)
    PETSc.set_auxiliary_vec!(dm_out, p.aux)
    PETSc.destroy!(p.fe_u)

    iterations = Int[]
    w_center   = Float64[]
    # (t, file) of the .vtu files written so far
    pvd = Tuple{Float64,String}[]
    rank0 = MPI.Comm_rank(comm) == 0
    stem = vtk_output === nothing ? nothing : splitext(string(vtk_output))[1]
    for step in 1:nsteps
        PETSc.solve!(p.u, p.snes)
        push!(iterations, PETSc.iteration_number(p.snes))
        update_stress!(p)

        if stem !== nothing
            file = nsteps == 1 ? string(vtk_output) :
                                 string(stem, "_", lpad(step, 4, '0'), ".vtu")
            write_output(dm_out, p.u, file)
            if rank0
                push!(pvd, (step * dt, abspath(file)))
                write_pvd(stem * ".pvd", pvd)
            end
        end

        vertex_velocity!(v_q1, v_q1_local, dm_q1, p.u)
        push!(w_center, center_velocity(p.dm, v_q1_local, dim))
        move_mesh!((p.dm, p.dm_aux, dm_q1, dm_out), v_q1_local, dt)
        τII = stress_range(p.aux, dim, comm)

        if rank0
            @printf("step %d: %d Newton iterations, center velocity %.6g, τ_II in [%.6g, %.6g]\n",
                    step, iterations[end], w_center[end], τII...)
        end
    end

    foreach(PETSc.destroy!, (p.u, p.snes, p.aux, p.aux_next, v_q1, v_q1_local,
                             dm_out, dm_q1, p.dm_aux, p.dm))
    return (; iterations, w_center, matrix, inclusion, gravity)
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = solve_sinking()

    # Denser than the matrix with g > 0: the net force on the inclusion points down
    if r.inclusion.ρ > r.matrix.ρ && r.gravity > 0
        all(<(0), r.w_center) || error("center velocity $(r.w_center), expected downward")
    end

    PETSc.finalize(petsclib)
end
