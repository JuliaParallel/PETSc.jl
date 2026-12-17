"""
    AbstractPetscDS{PetscLib}

Supertype of the Julia handles to a PETSc `PetscDS`, the discrete system that
holds a DM's fields, point functions and boundary conditions.
"""
abstract type AbstractPetscDS{T} end

"""
    PetscDS{PetscLib}(ptr, age = getlib(PetscLib).age; own = false)

Handle to a PETSc `PetscDS`, usually obtained with [`ds`](@ref) from a DM after
[`create_ds!`](@ref). A PetscDS belongs to its DM, so the handle is borrowed by
default (`own = false`): it isn't destroyed with the Julia object, and
[`destroy!`](@ref) on it does nothing.

# External Links
$(doc_external("DT/PetscDS"))
"""
mutable struct PetscDS{PetscLib} <: AbstractPetscDS{PetscLib}
    ptr::LibPETSc.PetscDS   # Ptr{_n_PetscDS}
    age::Int
    own::Bool

    PetscDS{PetscLib}(ptr::LibPETSc.PetscDS, age::Int = getlib(PetscLib).age; own::Bool = false) where {PetscLib} =
        new{PetscLib}(ptr, age, own)
end

Base.unsafe_convert(::Type{LibPETSc.PetscDS}, v::PetscDS) = LibPETSc.live_ptr(v)


# ── PetscDS point-function setters ──────────────────────────────────────────

"""
    set_residual!(ds, field, f0_ptr, f1_ptr)

Attach the pointwise residual point-function pair to field `field` (0-based) of
the `PetscDS` `ds`.  `f0_ptr` and `f1_ptr` must be `@cfunction(...)`-style
function pointers (`Ptr{Cvoid}`) matching PETSc's `PetscPointFn` signature.

# External Links
$(doc_external("DT/PetscDSSetResidual"))
"""
function set_residual!(
    ds::PetscDS{PetscLib},
    field::Integer,
    f0_ptr::Ptr{Cvoid},
    f1_ptr::Ptr{Cvoid},
) where {PetscLib}
    petsclib = getlib(PetscLib)
    LibPETSc.PetscDSSetResidual(petsclib, ds.ptr, inttype(PetscLib)(field), f0_ptr, f1_ptr)
    return ds
end

"""
    set_jacobian!(ds, fieldI, fieldJ, g0_ptr, g1_ptr, g2_ptr, g3_ptr)

Attach the pointwise Jacobian point-function quadruple for the block
`(fieldI, fieldJ)` of the `PetscDS` `ds`.  Pass `C_NULL` for any unused term.

# External Links
$(doc_external("DT/PetscDSSetJacobian"))
"""
function set_jacobian!(
    ds::PetscDS{PetscLib},
    fieldI::Integer,
    fieldJ::Integer,
    g0_ptr::Ptr{Cvoid},
    g1_ptr::Ptr{Cvoid},
    g2_ptr::Ptr{Cvoid},
    g3_ptr::Ptr{Cvoid},
) where {PetscLib}
    petsclib = getlib(PetscLib)
    LibPETSc.PetscDSSetJacobian(petsclib, ds.ptr, inttype(PetscLib)(fieldI), inttype(PetscLib)(fieldJ),
                                g0_ptr, g1_ptr, g2_ptr, g3_ptr)
    return ds
end

"""
    set_jacobian_preconditioner!(ds, field_i, field_j, g0, g1, g2, g3)

Set the Jacobian preconditioner terms for the weak form between fields `field_i` and `field_j`.
Each `gN` argument is either a `Ptr{Cvoid}` function pointer or `C_NULL`.

This is the preconditioner equivalent of [`set_jacobian!`](@ref).

# External Links
$(doc_external("DT/PetscDSSetJacobianPreconditioner"))
"""
function set_jacobian_preconditioner!(
    ds::PetscDS{PetscLib},
    field_i::Integer, field_j::Integer,
    g0::Ptr{Cvoid}, g1::Ptr{Cvoid}, g2::Ptr{Cvoid}, g3::Ptr{Cvoid},
) where {PetscLib}
    LibPETSc.PetscDSSetJacobianPreconditioner(
        getlib(PetscLib), ds.ptr,
        inttype(PetscLib)(field_i), inttype(PetscLib)(field_j),
        g0, g1, g2, g3,
    )
    return ds
end

"""
    set_exact_solution!(ds, field, sol_ptr, ctx = C_NULL)

Register the pointwise exact-solution function `sol_ptr` for field `field`
(0-based) of the `PetscDS` `ds`.  The function pointer must match PETSc's
`PetscSimplePointFn` / `PetscErrorCode f(dim, time, x, Nc, u, ctx)` signature.

`DMComputeExactSolution` reads it. [`l2diff`](@ref) does not: it takes its
functions as arguments.

# External Links
$(doc_external("DT/PetscDSSetExactSolution"))
"""
function set_exact_solution!(
    ds::PetscDS{PetscLib},
    field::Integer,
    sol_ptr::Ptr{Cvoid},
    ctx::Ptr{Cvoid} = C_NULL,
) where {PetscLib}
    petsclib = getlib(PetscLib)
    LibPETSc.PetscDSSetExactSolution(petsclib, ds.ptr, inttype(PetscLib)(field), sol_ptr, ctx)
    return ds
end

"""
    set_constants!(ds::PetscDS, constants)

Set the constants (accessible as `constants[i]` in pointwise functions) on the
`PetscDS` `ds`.  `constants` must be an `AbstractVector` whose elements are convertible
to `PetscScalar`.

# External Links
$(doc_external("DT/PetscDSSetConstants"))
"""
function set_constants!(ds::PetscDS{PetscLib}, constants::AbstractVector) where {PetscLib}
    petsclib = getlib(PetscLib)
    cst_v = collect(scalartype(PetscLib), constants)
    LibPETSc.PetscDSSetConstants(petsclib, ds.ptr, inttype(PetscLib)(length(cst_v)), cst_v)
    return ds
end
