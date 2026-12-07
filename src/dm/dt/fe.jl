"""
    fe_create_default(petsclib, comm, dim, Nc, simplex; degree = 1, prefix = "", qorder = -1)

Create a default `PetscFE` (Lagrange) for a single field with `Nc` components on
either a simplex (`simplex == true`) or tensor cell.

`degree` is the polynomial degree (1 = P1/Q1, 2 = P2/Q2, etc.).  It is injected
into the options database under `prefix` as `-\${prefix}petscspace_degree` before
the call to `PetscFECreateDefault`, so any options explicitly set by the user
will take precedence.

# External Links
$(doc_external("FE/PetscFECreateDefault"))
"""
function fe_create_default(
    petsclib::PetscLib,
    comm::MPI.Comm,
    dim::Integer,
    Nc::Integer,
    simplex::Bool;
    degree::Integer  = 1,
    prefix::AbstractString = "",
    qorder::Integer = -1,
) where {PetscLib}
    PetscInt = inttype(PetscLib)
    # PetscFECreateDefault reads the degree from the options database only
    entries = ["-$(prefix)petscspace_degree" => string(degree)]
    fe = with_layered_options(PetscLib, entries) do
        LibPETSc.PetscFECreateDefault(
            petsclib, comm,
            PetscInt(dim), PetscInt(Nc),
            LibPETSc.PetscBool(simplex),
            String(prefix),
            PetscInt(qorder),
        )
    end
    return own_serial!(fe, comm)
end

"""
    fe_create_lagrange(petsclib, comm, dim, Nc, simplex, degree; qorder = -1)

Create a `PetscFE` Lagrange element of polynomial degree `degree` for a single
field with `Nc` components on either a simplex (`simplex == true`) or tensor cell.
Unlike `fe_create_default`, the degree is specified explicitly and does not depend
on the options database.

# External Links
$(doc_external("FE/PetscFECreateLagrange"))
"""
function fe_create_lagrange(
    petsclib::PetscLib,
    comm::MPI.Comm,
    dim::Integer,
    Nc::Integer,
    simplex::Bool,
    degree::Integer;
    qorder::Integer = -1,
) where {PetscLib}
    PetscInt = inttype(PetscLib)
    fe = LibPETSc.PetscFECreateLagrange(
        petsclib, comm,
        PetscInt(dim), PetscInt(Nc),
        LibPETSc.PetscBool(simplex),
        PetscInt(degree),
        PetscInt(qorder),
    )
    return own_serial!(fe, comm)
end

"""
    copy_quadrature!(dst_fe, src_fe)

Copy the quadrature rule from `src_fe` to `dst_fe` so both fields share
the same integration points, and return `dst_fe`.

# External Links
$(doc_external("FE/PetscFECopyQuadrature"))
"""
function copy_quadrature!(
    dst_fe::LibPETSc.AbstractPetscFE{PetscLib},
    src_fe::LibPETSc.AbstractPetscFE{PetscLib},
) where {PetscLib}
    LibPETSc.PetscFECopyQuadrature(getlib(PetscLib), src_fe, dst_fe)
    return dst_fe
end

"""
    compose_constant_nullspace!(obj)

Create a trivial (constant) `MatNullSpace` and attach it to `obj`, a `PetscFE` or
an index set, under the key `"nullspace"` via `PetscObjectCompose`.  This signals to
the fieldsplit preconditioner that the field or split has a constant null space.
Returns `obj`.
"""
function compose_constant_nullspace!(
    obj::Union{LibPETSc.AbstractPetscFE{PetscLib}, LibPETSc.AbstractIS{PetscLib}},
) where {PetscLib}
    petsclib = getlib(PetscLib)
    nsp = mat_nullspace_create(petsclib, LibPETSc.PetscObjectGetComm(petsclib, obj); has_const = true)
    try
        LibPETSc.PetscObjectCompose(petsclib,
            convert(Ptr{Cvoid}, obj), "nullspace", convert(Ptr{Cvoid}, nsp))
    finally
        destroy!(nsp)   # `obj` keeps its own reference
    end
    return obj
end

"""
    set_constant_nullspace!(dm, field)

Tell PETSc that the constants on field `field` (0-based, as in [`set_field!`](@ref)) are the null space of the operators it builds from `dm`: the Jacobian, and the matching block of a fieldsplit.
Use it for a pressure fixed only up to a constant.
The null-space vector sets every degree of freedom of the field to 1, which is the constant function for Lagrange elements, continuous or discontinuous.
Coarse DMs of a multigrid hierarchy need their own call.
Returns `dm`.

# External Links
$(doc_external("DM/DMSetNullSpaceConstructor"))
"""
function set_constant_nullspace! end

# DMSetNullSpaceConstructor callback of set_constant_nullspace!
mutable struct ConstantNullspaceFn{PetscLib} end
function (::ConstantNullspaceFn{PetscLib})(dm_ptr, _, field, nsp_ptr) where {PetscLib}
    run_callback("set_constant_nullspace!") do
        petsclib = getlib(PetscLib)
        dm = LibPETSc.PetscDM{PetscLib}(dm_ptr; own = false)
        _, _, fields = LibPETSc.DMCreateFieldIS(petsclib, dm)
        v = global_vec(dm)
        fill!(v, 0)
        LibPETSc.VecISSet(petsclib, v, fields[field+1], one(petsclib.PetscScalar))
        LibPETSc.VecNormalize(petsclib, v)
        nsp = mat_nullspace_create(petsclib, comm(dm), (v,))
        # PETSc takes over the null space, which keeps its own reference to v
        nsp.own = false
        unsafe_store!(nsp_ptr, nsp.ptr)
        foreach(destroy!, (v, fields...))
        return nothing
    end
end

LibPETSc.@for_petsc function set_constant_nullspace!(dm::LibPETSc.AbstractPetscDM{$PetscLib}, field::Integer)
    fptr = @cfunction(ConstantNullspaceFn{$PetscLib}(), LibPETSc.PetscErrorCode,
        (LibPETSc.CDM, $PetscInt, $PetscInt, Ptr{LibPETSc.CMatNullSpace}))
    LibPETSc.DMSetNullSpaceConstructor($PetscLib, dm, $PetscInt(field), fptr)
    return dm
end

"""
    destroy!(fe::PetscFE)

Destroy a `PetscFE` created by [`fe_create_default`](@ref) or
[`fe_create_lagrange`](@ref). Does nothing on a borrowed handle.

# External Links
$(doc_external("FE/PetscFEDestroy"))
"""
function destroy!(fe::LibPETSc.AbstractPetscFE{PetscLib}) where {PetscLib}
    return destroy_handle!(LibPETSc.PetscFEDestroy, fe, PetscLib)
end
