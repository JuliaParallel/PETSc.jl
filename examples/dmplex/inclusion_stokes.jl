# EXCLUDE FROM TESTING
# The model of ex62b.jl and ex62b_sinking.jl: Stokes flow with a power-law Maxwell
# rheology on Ω = (−1, 1)^dim with an inclusion of radius R at the origin, meshed
# by Gmsh. The equations are in ex62b.jl's header. Include it once `petsclib` and
# `PetscInt` exist and stokes_fe.jl is included.
import ForwardDiff
import Gmsh: gmsh

# ============================================================================
#   Rheology
# ============================================================================
# PETSc's residual is ∫ v·f0 + ∇v:f1 dx per field; for the momentum equation
# f0 = −f and f1 = τ − pI. Gradients are component-major, u_x[c*dim + d + 1] =
# ∂u_c/∂x_d (0-based c, d). The auxiliary field a holds the phase, then τ_old
# (dim² components). The constants are η₀, ε₀, n, η_min, η_max, ρ, G of the
# matrix, the same of the inclusion, g, Δt.
const LAW = (:η₀, :ε₀, :n, :η_min, :η_max, :ρ, :G)
material(c, phase, k) = c[length(LAW)*(phase-1)+k]
gravity(c) = c[2length(LAW)+1]
timestep(c) = c[2length(LAW)+2]

phase_of(a, aOff) = round(Int, real(a[aOff[1]+1]))
old_stress(a, aOff, dim) = [real(a[aOff[2]+k]) for k in 1:dim*dim]
# ε = ½(∇u + ∇uᵀ)
strain_rate(u_x, dim) = [(u_x[i*dim+j+1] + u_x[j*dim+i+1]) / 2 for i in 0:dim-1 for j in 0:dim-1]

# η_ve and r of one backward Euler step of the Maxwell model, with the creep law at ε_II
function maxwell_factors(ε, c, phase)
    η₀, ε₀, n, η_min, η_max, _, G = ntuple(k -> material(c, phase, k), length(LAW))
    # ε_II = √(½ ε:ε), regularized so that ∂η/∂ε stays finite at ε = 0
    εII = sqrt(sum(abs2, ε) / 2 + (1e-30 * ε₀)^2)
    η = 1 / (1 / (η₀ * (εII / ε₀)^(1 / n - 1)) + 1 / η_max) + η_min
    De = η / (G * timestep(c))
    return η / (1 + De), De / (1 + De)
end

# τ = 2η_ve ε + r τ_old
function deviatoric_stress(ε, τ_old, c, phase)
    η_ve, r = maxwell_factors(ε, c, phase)
    return 2η_ve .* ε .+ r .* τ_old
end

# f1 = τ − pI
function f1_u(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f1)
    τ = deviatoric_stress(strain_rate(u_x, dim), old_stress(a, aOff, dim), c, phase_of(a, aOff))
    p = u[uOff[2]+1]
    for i in 0:dim-1, j in 0:dim-1
        f1[i*dim+j+1] = τ[i*dim+j+1] - (i == j ? p : 0)
    end
    return
end

# ∂f1_ij/∂(∂u_k/∂x_l) = ∂τ_ij/∂(∂u_k/∂x_l), ε(u) and the creep law differentiated together
function g3_uu(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g3)
    τ_old, phase = old_stress(a, aOff, dim), phase_of(a, aOff)
    J = ForwardDiff.jacobian(g -> deviatoric_stress(strain_rate(g, dim), τ_old, c, phase), [u_x[k] for k in 1:dim*dim])
    for i in 0:dim-1, j in 0:dim-1, k in 0:dim-1, l in 0:dim-1
        g3[((i*dim+k)*dim+j)*dim+l+1] = J[i*dim+j+1, k*dim+l+1]
    end
    return
end

# Weight 1/η_ve of the pressure mass matrix in the preconditioner
function g0_pp(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g0)
    g0[1] = 1 / maxwell_factors(strain_rate(u_x, dim), c, phase_of(a, aOff))[1]
    return
end

# The next auxiliary field: the phase, and τ = 2η_ve ε(u) + r τ_old of the step just solved
keep_phase(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, out) = (out[1] = a[aOff[1]+1]; nothing)
function next_stress(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, τ)
    τ .= deviatoric_stress(strain_rate(u_x, dim), old_stress(a, aOff, dim), c, phase_of(a, aOff))
    return
end

const f1_u_ptr        = PETSc.@residual_fn(petsclib, f1_u, dim_ * dim_)
const g3_uu_ptr       = PETSc.@jacobian_fn(petsclib, g3_uu, dim_^4)
const g0_pp_ptr       = PETSc.@jacobian_fn(petsclib, g0_pp, 1)
const keep_phase_ptr  = PETSc.@residual_fn(petsclib, keep_phase, 1)
const next_stress_ptr = PETSc.@residual_fn(petsclib, next_stress, dim_ * dim_)

# ============================================================================
#   Mesh
# ============================================================================
# Ω = (−1, 1)^dim with a disk (ball) of radius R at the origin, written by Gmsh
# to `file`. Physical groups: cells 1 matrix, 2 inclusion; faces 3 outer walls.
# PETSc reads them as the labels "Cell Sets" and "Face Sets". `h` is the element
# size, `h_inclusion` the one on the inclusion edge, before Gmsh splits every
# triangle into 3 quadrilaterals (tetrahedron into 4 hexahedra).
function inclusion_mesh(file; dim, h, h_inclusion, R)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    box = dim == 2 ? occ.addRectangle(-1, -1, 0, 2, 2) : occ.addBox(-1, -1, -1, 2, 2, 2)
    ball = dim == 2 ? occ.addDisk(0, 0, 0, R, R) : occ.addSphere(0, 0, 0, R)
    occ.fragment([(dim, box)], [(dim, ball)])
    occ.synchronize()

    # The inclusion is the smaller of the two regions, its edge the face both share
    volumes = sort([(occ.getMass(dim, tag), tag) for (_, tag) in gmsh.model.getEntities(dim)])
    gmsh.model.addPhysicalGroup(dim, [volumes[2][2]], 1, "matrix")
    gmsh.model.addPhysicalGroup(dim, [volumes[1][2]], 2, "inclusion")
    faces = gmsh.model.getEntities(dim - 1)
    shared(tag) = length(gmsh.model.getAdjacencies(dim - 1, tag)[1]) == 2
    gmsh.model.addPhysicalGroup(dim - 1, [tag for (_, tag) in faces if !shared(tag)], 3, "walls")
    edge = [(dim - 1, tag) for (_, tag) in faces if shared(tag)]

    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), h)
    gmsh.model.mesh.setSize(gmsh.model.getBoundary(edge, false, false, true), h_inclusion)
    gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", dim == 2 ? 1 : 2)
    # New nodes on the inclusion edge stay on the straight edges: moved onto the
    # sphere, they invert hexahedra next to it
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    gmsh.model.mesh.generate(dim)
    gmsh.write(file)
    gmsh.finalize()
    return file
end

# Rank 0 writes the mesh; DMPlex reads it there and distributes it
function load_inclusion_mesh(comm; dim, h, h_inclusion, R, opts...)
    file = MPI.Comm_rank(comm) == 0 ? inclusion_mesh(tempname() * ".msh"; dim, h, h_inclusion, R) : ""
    file = MPI.bcast(file, 0, comm)
    dm = PETSc.DMPlex(petsclib, comm; dm_plex_filename = file, opts...)
    MPI.Comm_rank(comm) == 0 && rm(file)
    PETSc.issimplex(dm) && error("Gmsh wrote simplices; Q2/P1disc needs quadrilaterals or hexahedra")
    return dm
end

# ============================================================================
#   Discretization
# ============================================================================
# Discontinuous Lagrange FE: P_degree on quadrilaterals and hexahedra, not Q_degree
function discontinuous_fe(dim, ncomp, degree, prefix)
    opts = PETSc.PetscOptions(petsclib; Symbol(prefix, "petscdualspace_lagrange_continuity") => 0,
        Symbol(prefix, "petscspace_poly_tensor") => 0)
    fe = PETSc.with_options(opts) do
        PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, ncomp, false; degree, prefix)
    end
    PETSc.destroy!(opts)
    return fe
end

# A clone of `dm` with the given FEs as fields, sharing the quadrature of `fe_q`
function clone_with_fields(dm, fe_q, fes)
    new = PETSc.clone(dm)
    for (k, fe) in enumerate(fes)
        PETSc.copy_quadrature!(fe, fe_q)
        PETSc.set_field!(new, k - 1, fe)
        PETSc.destroy!(fe)
    end
    PETSc.create_ds!(new)
    return new
end

# Velocity and pressure fields, residuals, Jacobians and the Dirichlet condition on `dm`
function set_stokes!(dm, dim, constants, f0_u, u_b; vel_degree, pres_degree)
    fe_u = PETSc.fe_create_default(petsclib, MPI.COMM_SELF, dim, dim, false; degree = vel_degree, prefix = "vel_")
    fe_p = discontinuous_fe(dim, 1, pres_degree, "pres_")
    set_stokes_fields!(dm, fe_u, fe_p)

    ds = PETSc.ds(dm)
    PETSc.set_constants!(ds, constants)
    set_stokes_ds!(ds, f0_u, f1_u_ptr, g3_uu_ptr, g0_pp_ptr)

    PETSc.add_boundary!(dm, LibPETSc.DM_BC_ESSENTIAL, "walls", PETSc.label(dm, "Face Sets"), [3], 0, Int[], u_b)
    PETSc.set_constant_nullspace!(dm, 1)
    return fe_u
end

# Phase 2 on the cells of Gmsh's group 2, phase 1 elsewhere, and τ_old = 0
function initial_aux!(aux, dm_aux)
    section = LibPETSc.DMGetLocalSection(petsclib, dm_aux)
    label = PETSc.label(dm_aux, "Cell Sets")
    first_cell, end_cell = LibPETSc.DMPlexGetHeightStratum(petsclib, dm_aux, 0)
    PETSc.with_local_array!(aux) do a
        fill!(a, 0)
        for cell in first_cell:end_cell-1
            offset = LibPETSc.PetscSectionGetFieldOffset(petsclib, section, cell, 0)
            a[offset+1] = LibPETSc.DMLabelGetValue(petsclib, label, cell) == 2 ? 2 : 1
        end
    end
    return aux
end

# Smallest and largest τ_II over the cells; each cell holds [phase, τ (dim²)]
function stress_range(aux, dim, comm)
    τII = PETSc.with_local_array!(aux; write = false) do a
        [sqrt(sum(abs2, cell[2:end]) / 2) for cell in eachcol(reshape(a, 1 + dim^2, :))]
    end
    # init: a rank may own no cells
    return MPI.Allreduce(minimum(τII; init = Inf), min, comm), MPI.Allreduce(maximum(τII; init = -Inf), max, comm)
end

"""
    inclusion_problem(comm; dim, h, h_inclusion, R, constants, f0_u, u_b, vel_degree, pres_degree, opts...)

The Gmsh mesh, the Stokes problem with momentum term `f0_u` and wall velocity `u_b`, the auxiliary field [phase, τ_old] and a SNES with `opts`.
Returns `(; dm, dm_aux, aux, aux_next, fe_u, snes, u)`; the caller destroys them.
"""
function inclusion_problem(comm; dim, h, h_inclusion, R, constants, f0_u, u_b, vel_degree, pres_degree, opts...)
    dm = load_inclusion_mesh(comm; dim, h, h_inclusion, R, opts...)
    fe_u = set_stokes!(dm, dim, constants, f0_u, u_b; vel_degree, pres_degree)
    dm_aux = clone_with_fields(dm, fe_u, (discontinuous_fe(dim, 1, 0, "phase_"), discontinuous_fe(dim, dim^2, 0, "tau_")))
    aux, aux_next = initial_aux!(PETSc.local_vec(dm_aux), dm_aux), PETSc.global_vec(dm_aux)
    foreach(d -> PETSc.set_auxiliary_vec!(d, aux), (dm, dm_aux))

    snes = PETSc.SNES(petsclib, comm; opts...)
    PETSc.set_dm!(snes, dm)
    PETSc.set_snes_local_fem!(dm)
    return (; dm, dm_aux, aux, aux_next, fe_u, snes, u = PETSc.global_vec(dm))
end

# τ_old ← τ of the step just solved
function update_stress!(p)
    PETSc.project_field!(p.aux_next, p.dm_aux, 0.0, p.u, [keep_phase_ptr, next_stress_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
    PETSc.global_to_local!(p.aux, p.dm_aux, p.aux_next)
    return p
end

# ============================================================================
#   Options
# ============================================================================
# In 3D the velocity block goes to MUMPS, whose ordering factors a Q2 block in a
# fraction of the time of PETSc's LU; in 2D PETSc's LU is the faster
solver_options(opts, dim::Integer) = solver_options(opts,
    (; snes_rtol = "1e-10", (dim == 3 ? (; fieldsplit_velocity_pc_factor_mat_solver_type = "mumps") : (;))...))

# Option names of the material constants, in the order of LAW, with the
# default of the matrix. An inclusion constant left out takes the matrix value.
const MATERIAL_OPTIONS = (
    (:mu, :mu_inclusion, 1.0), (:eps0_bg, :eps0_inclusion, 1.0), (:n_bg, :n_inclusion, 1.0),
    (:eta_min_bg, :eta_min_inclusion, 0.0), (:eta_max_bg, :eta_max_inclusion, Inf),
    (:rho_bg, :rho_inclusion, 1.0), (:G_bg, :G_inclusion, Inf),
)

# Material constants of both phases, from the options database `db`, with
# `defaults` (by option name) in place of those of MATERIAL_OPTIONS
function material_constants(db; defaults = (;))
    matrix    = [get(db, name, get(defaults, name, d)) for (name, _, d) in MATERIAL_OPTIONS]
    inclusion = [get(db, name, get(defaults, name, m)) for ((_, name, _), m) in zip(MATERIAL_OPTIONS, matrix)]
    for (η₀, ε₀, n, η_min, η_max, ρ, G) in (matrix, inclusion)
        0 <  η₀    <  Inf || throw(ArgumentError("-mu must be positive and finite, got $η₀"))
        0 <  ε₀    <  Inf || throw(ArgumentError("-eps0 must be positive and finite, got $ε₀"))
        0 <  n     <  Inf || throw(ArgumentError("-n must be positive and finite, got $n"))
        0 <= η_min <  Inf || throw(ArgumentError("-eta_min must be non-negative and finite, got $η_min"))
        0 <  η_max <= Inf || throw(ArgumentError("-eta_max must be positive, got $η_max"))
        0 <= ρ     <  Inf || throw(ArgumentError("-rho must be non-negative and finite, got $ρ"))
        0 <  G     <= Inf || throw(ArgumentError("-G must be positive, got $G"))
    end
    return matrix, inclusion
end
