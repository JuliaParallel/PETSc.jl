# EXCLUDE FROM TESTING
# What the PetscFE Stokes examples (ex62, ex69, ex62b) share: the mass equation,
# the velocity–pressure coupling, the residual and Jacobian setup, the default
# solver and the L² error of one field. Field 0 is the velocity, field 1 the
# pressure. Include it after `petsclib` and `PetscInt` are defined.

# f0 = −∇·u
function f0_p(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, f0)
    f0[1] = -sum(u_x[d*dim+d+1] for d in 0:dim-1)
    return
end

# ∂f1/∂p = −I and ∂f0_p/∂∇u = −I
function minus_identity(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, s, x, nc, c, g)
    fill!(g, 0)
    for d in 0:dim-1
        g[d*dim+d+1] = -1
    end
    return
end

# Integrand of ∫p dx on the pressure-only subDM
function pressure_density(dim, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nc, c, obj)
    obj[1] = u[uOff[1]+1]
    return
end

const f0_p_ptr             = PETSc.@residual_fn(petsclib, f0_p, 1)
const minus_identity_ptr   = PETSc.@jacobian_fn(petsclib, minus_identity, dim_ * dim_)
const pressure_density_ptr = PETSc.@residual_fn(petsclib, pressure_density, 1)

# Velocity and pressure fields from `fe_u` and `fe_p`, on a common quadrature
function set_stokes_fields!(dm, fe_u, fe_p)
    PETSc.copy_quadrature!(fe_p, fe_u)
    PETSc.set_name!(fe_u, "velocity")
    PETSc.set_name!(fe_p, "pressure")
    PETSc.set_field!(dm, 0, fe_u)
    PETSc.set_field!(dm, 1, fe_p)
    PETSc.create_ds!(dm)
    return dm
end

# Momentum residual ∫ v·f0_u + ∇v:f1_u dx and its Jacobian g3_uu, the mass
# equation, and the preconditioner: g3_uu on the velocity block and the pressure
# mass matrix weighted by g0_pp (1/viscosity), spectrally equivalent to the Schur complement
function set_stokes_ds!(ds, f0_u, f1_u, g3_uu, g0_pp)
    PETSc.set_residual!(ds, 0, f0_u, f1_u)
    PETSc.set_residual!(ds, 1, f0_p_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu)
    PETSc.set_jacobian!(ds, 0, 1, C_NULL, C_NULL, minus_identity_ptr, C_NULL)
    PETSc.set_jacobian!(ds, 1, 0, C_NULL, minus_identity_ptr, C_NULL, C_NULL)
    PETSc.set_jacobian_preconditioner!(ds, 0, 0, C_NULL, C_NULL, C_NULL, g3_uu)
    PETSc.set_jacobian_preconditioner!(ds, 1, 1, g0_pp, C_NULL, C_NULL, C_NULL)
    return ds
end

# GMRES with a full Schur-complement fieldsplit, LU on the velocity block and on
# the weighted pressure mass matrix
const SCHUR_LU = (
    pc_use_amat                            = nothing,
    pc_type                                = "fieldsplit",
    pc_fieldsplit_type                     = "schur",
    pc_fieldsplit_schur_factorization_type = "full",
    pc_fieldsplit_schur_precondition       = "a11",
    fieldsplit_velocity_pc_type            = "lu",
    fieldsplit_pressure_ksp_rtol           = "1e-10",
    fieldsplit_pressure_pc_type            = "lu",
    ksp_rtol                               = "1e-10",
)

# SCHUR_LU and `extra` under `opts`, unless `opts` or the command line pick a
# solver with -ksp_type or -pc_type: then the run gets exactly that
function solver_options(opts, extra = (;))
    opts = NamedTuple(opts)
    db = PETSc.global_options(petsclib)
    chosen(key) = haskey(opts, key) || get(db, key, nothing) !== nothing
    if chosen(:ksp_type) || chosen(:pc_type)
        return opts
    end
    return merge(SCHUR_LU, extra, opts)
end

# L² error of field `field` of `u`, on the subDM of that field. The null space
# leaves the pressure free up to a constant, so it is first shifted by
# ∫offset dx / volume, and the shift stays in `u`. Lagrange basis functions sum
# to 1, so shifting the nodal values shifts p by the same amount.
function field_l2diff!(u, dm, field, exact; offset = pressure_density_ptr, volume = 1.0)
    is, sub = LibPETSc.DMCreateSubDM(petsclib, dm, 1, PetscInt[field])
    usub    = LibPETSc.VecGetSubVector(petsclib, u, is)

    if field == 1
        LibPETSc.PetscDSSetObjective(petsclib, PETSc.ds(sub).ptr, 0, offset)
        shift = only(LibPETSc.DMPlexComputeIntegralFEM(petsclib, sub, usub, C_NULL)) / volume
        PETSc.with_local_array!(a -> a .-= shift, usub)
    end

    err = PETSc.l2diff(sub, 0.0, [exact], nothing, usub)
    LibPETSc.VecRestoreSubVector(petsclib, u, is, usub)
    foreach(PETSc.destroy!, (is, sub))

    return err
end
