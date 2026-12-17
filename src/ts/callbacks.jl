# TS callbacks. Each setter stores the Julia function in the TS's state and hands
# PETSc a `@cfunction` trampoline plus a pointer to that state as the context, so
# the closure lives as long as the PETSc object (src/core/callbacks.jl). Every
# trampoline runs the user's function through `run_callback`.

"""
    set_rhs_function!(f!, ts::AbstractTS, r = nothing)

Set the right-hand side ``G`` of an explicit problem ``du/dt = G(t, u)``.

`f!` is called as `f!(F, ts, t, u)`, filling the vector `F`.

`r` is an optional template vector for the residual.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetRHSFunction"))

The callback comes first, so `do` block syntax works.
"""
function set_rhs_function! end

mutable struct TSSetRHSFunctionFn{PetscLib, PetscReal} end
function (::TSSetRHSFunctionFn{PetscLib, PetscReal})(
    ts_ptr::CTS,
    t::PetscReal,
    u_ptr::CVec,
    F_ptr::CVec,
    ctx::Ptr{Cvoid},
) where {PetscLib, PetscReal}
    return run_callback("rhs_function!") do
        ts = unsafe_pointer_to_objref(ctx)::TSState
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        u = PetscVec{PetscLib}(u_ptr, getlib(PetscLib).age; own = false)
        F = PetscVec{PetscLib}(F_ptr, getlib(PetscLib).age; own = false)
        ts.rhs_function!(F, actual_ts, t, u)
    end
end

LibPETSc.@for_petsc function set_rhs_function!(
    f!,
    ts::AbstractTS{$PetscLib},
    r::Union{Nothing, AbstractPetscVec{$PetscLib}} = nothing,
)
    fptr = @cfunction(
        TSSetRHSFunctionFn{$PetscLib, $PetscReal}(),
        LibPETSc.PetscErrorCode,
        (CTS, $PetscReal, CVec, CVec, Ptr{Cvoid})
    )
    ts.rhs_function! = f!
    LibPETSc.TSSetRHSFunction($PetscLib, ts, r, fptr, state_pointer(ts))
    return ts
end

"""
    set_rhs_jacobian!(updateJ!, ts::AbstractTS, A, P = A)

Set the Jacobian of the right-hand side ``G``.

`updateJ!` is called as `updateJ!(A, P, ts, t, u)`, filling the Jacobian `A`
and the preconditioning matrix `P`.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetRHSJacobian"))

The callback comes first, so `do` block syntax works.
"""
function set_rhs_jacobian! end

mutable struct TSSetRHSJacobianFn{PetscLib, PetscReal} end
function (::TSSetRHSJacobianFn{PetscLib, PetscReal})(
    ts_ptr::CTS,
    t::PetscReal,
    u_ptr::CVec,
    A_ptr::CMat,
    P_ptr::CMat,
    ctx::Ptr{Cvoid},
) where {PetscLib, PetscReal}
    return run_callback("rhs_jacobian!") do
        ts = unsafe_pointer_to_objref(ctx)::TSState
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        u = PetscVec{PetscLib}(u_ptr, getlib(PetscLib).age; own = false)
        A = PetscMat{PetscLib}(A_ptr, getlib(PetscLib).age; own = false)
        P = PetscMat{PetscLib}(P_ptr, getlib(PetscLib).age; own = false)
        ts.rhs_jacobian!(A, P, actual_ts, t, u)
    end
end

LibPETSc.@for_petsc function set_rhs_jacobian!(
    updateJ!,
    ts::AbstractTS{$PetscLib},
    A::AbstractPetscMat{$PetscLib},
    P::AbstractPetscMat{$PetscLib} = A,
)
    fptr = @cfunction(
        TSSetRHSJacobianFn{$PetscLib, $PetscReal}(),
        LibPETSc.PetscErrorCode,
        (CTS, $PetscReal, CVec, CMat, CMat, Ptr{Cvoid})
    )
    ts.rhs_jacobian! = updateJ!
    LibPETSc.TSSetRHSJacobian(
        $PetscLib,
        ts,
        A,
        P,
        fptr,
        state_pointer(ts),
    )
    return ts
end

"""
    set_ifunction!(f!, ts::AbstractTS, r = nothing)

Set the residual ``F`` of an implicit problem ``F(t, u, du/dt) = 0``.

`f!` is called as `f!(F, ts, t, u, u_t)`, filling the vector `F`.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetIFunction"))

The callback comes first, so `do` block syntax works.
"""
function set_ifunction! end

mutable struct TSSetIFunctionFn{PetscLib, PetscReal} end
function (::TSSetIFunctionFn{PetscLib, PetscReal})(
    ts_ptr::CTS,
    t::PetscReal,
    u_ptr::CVec,
    udot_ptr::CVec,
    F_ptr::CVec,
    ctx::Ptr{Cvoid},
) where {PetscLib, PetscReal}
    return run_callback("ifunction!") do
        ts = unsafe_pointer_to_objref(ctx)::TSState
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        u = PetscVec{PetscLib}(u_ptr, getlib(PetscLib).age; own = false)
        u_t = PetscVec{PetscLib}(udot_ptr, getlib(PetscLib).age; own = false)
        F = PetscVec{PetscLib}(F_ptr, getlib(PetscLib).age; own = false)
        ts.ifunction!(F, actual_ts, t, u, u_t)
    end
end

LibPETSc.@for_petsc function set_ifunction!(
    f!,
    ts::AbstractTS{$PetscLib},
    r::Union{Nothing, AbstractPetscVec{$PetscLib}} = nothing,
)
    fptr = @cfunction(
        TSSetIFunctionFn{$PetscLib, $PetscReal}(),
        LibPETSc.PetscErrorCode,
        (CTS, $PetscReal, CVec, CVec, CVec, Ptr{Cvoid})
    )
    ts.ifunction! = f!
    LibPETSc.TSSetIFunction($PetscLib, ts, r, fptr, state_pointer(ts))
    return ts
end

"""
    set_ijacobian!(updateJ!, ts::AbstractTS, A, P = A)

Set the Jacobian of the implicit residual ``F``.

`updateJ!` is called as `updateJ!(A, P, ts, t, u, u_t, shift)` and should fill
`A` with ``dF/du + shift * dF/du_t``.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetIJacobian"))

The callback comes first, so `do` block syntax works.
"""
function set_ijacobian! end

mutable struct TSSetIJacobianFn{PetscLib, PetscReal} end
function (::TSSetIJacobianFn{PetscLib, PetscReal})(
    ts_ptr::CTS,
    t::PetscReal,
    u_ptr::CVec,
    udot_ptr::CVec,
    shift::PetscReal,
    A_ptr::CMat,
    P_ptr::CMat,
    ctx::Ptr{Cvoid},
) where {PetscLib, PetscReal}
    return run_callback("ijacobian!") do
        ts = unsafe_pointer_to_objref(ctx)::TSState
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        u = PetscVec{PetscLib}(u_ptr, getlib(PetscLib).age; own = false)
        u_t = PetscVec{PetscLib}(udot_ptr, getlib(PetscLib).age; own = false)
        A = PetscMat{PetscLib}(A_ptr, getlib(PetscLib).age; own = false)
        P = PetscMat{PetscLib}(P_ptr, getlib(PetscLib).age; own = false)
        ts.ijacobian!(A, P, actual_ts, t, u, u_t, shift)
    end
end

LibPETSc.@for_petsc function set_ijacobian!(
    updateJ!,
    ts::AbstractTS{$PetscLib},
    A::AbstractPetscMat{$PetscLib},
    P::AbstractPetscMat{$PetscLib} = A,
)
    fptr = @cfunction(
        TSSetIJacobianFn{$PetscLib, $PetscReal}(),
        LibPETSc.PetscErrorCode,
        (CTS, $PetscReal, CVec, CVec, $PetscReal, CMat, CMat, Ptr{Cvoid})
    )
    ts.ijacobian! = updateJ!
    LibPETSc.TSSetIJacobian(
        $PetscLib,
        ts,
        A,
        P,
        fptr,
        state_pointer(ts),
    )
    return ts
end

"""
    set_monitor!(f, ts::AbstractTS)

Call `f` before the first step and after every accepted step.

`f` is called as `f(ts, step, t, u)`, where `step` counts the steps taken, `t`
is the time reached and `u` holds the solution there.
`u` is owned by `ts` and must not be destroyed.

Only one monitor can be set this way; a second call replaces the first. 
The monitors PETSc installs from the options database, such as `-ts_monitor`, 
are unaffected.

$(doc_callback())

# External Links
$(doc_external("TS/TSMonitorSet"))

The callback comes first, so `do` block syntax works.
"""
function set_monitor! end

mutable struct TSMonitorSetFn{PetscLib, PetscInt, PetscReal} end
function (::TSMonitorSetFn{PetscLib, PetscInt, PetscReal})(
    ts_ptr::CTS,
    step::PetscInt,
    t::PetscReal,
    u_ptr::CVec,
    ctx::Ptr{Cvoid},
) where {PetscLib, PetscInt, PetscReal}
    return run_callback("monitor") do
        ts = unsafe_pointer_to_objref(ctx)::TSState
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        u = PetscVec{PetscLib}(u_ptr, getlib(PetscLib).age; own = false)
        ts.monitor(actual_ts, step, t, u)
    end
end

LibPETSc.@for_petsc function set_monitor!(f, ts::AbstractTS{$PetscLib})
    fptr = @cfunction(
        TSMonitorSetFn{$PetscLib, $PetscInt, $PetscReal}(),
        LibPETSc.PetscErrorCode,
        (CTS, $PetscInt, $PetscReal, CVec, Ptr{Cvoid})
    )
    ts.monitor = f
    LibPETSc.TSMonitorSet($PetscLib, ts, fptr, state_pointer(ts))
    return ts
end

"""
    set_pre_step!(f!, ts::AbstractTS)

Call `f!(ts)` at the start of every step [`solve!`](@ref) takes, before the
step is attempted. Unlike a monitor, `f!` may change the state of the run,
for example the time step. [`step!`](@ref) does not call it.

A second call replaces the first. Returns `ts`.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetPreStep"))
"""
function set_pre_step! end

"""
    set_post_step!(f!, ts::AbstractTS)

Call `f!(ts)` after every step [`solve!`](@ref) accepts. Unlike a monitor, `f!` may change the state of the run: the solution from
[`solution`](@ref), auxiliary fields, the time step. [`step!`](@ref) does not
call it.

A second call replaces the first. Returns `ts`.

$(doc_callback())

# External Links
$(doc_external("TS/TSSetPostStep"))
"""
function set_post_step! end

# PETSc passes the pre- and post-step hooks no context, only the TS: the state
# is found from the TS pointer
mutable struct TSStepHookFn{PetscLib, Hook} end
function (::TSStepHookFn{PetscLib, Hook})(ts_ptr::CTS) where {PetscLib, Hook}
    # the return value is ignored: these hooks never took an error code. The
    # lookup is inside run_callback too, so that nothing throws through PETSc.
    run_callback(String(Hook)) do
        actual_ts = TS{PetscLib}(ts_ptr, getlib(PetscLib).age; own = false)
        state = object_state(actual_ts)::TSState
        getfield(state, Hook)(actual_ts)
        return nothing
    end
end

LibPETSc.@for_petsc function set_pre_step!(f!, ts::AbstractTS{$PetscLib})
    fptr = @cfunction(TSStepHookFn{$PetscLib, :pre_step!}(), LibPETSc.PetscErrorCode, (CTS,))
    ts.pre_step! = f!
    LibPETSc.TSSetPreStep($PetscLib, ts, fptr)
    return ts
end

LibPETSc.@for_petsc function set_post_step!(f!, ts::AbstractTS{$PetscLib})
    fptr = @cfunction(TSStepHookFn{$PetscLib, :post_step!}(), LibPETSc.PetscErrorCode, (CTS,))
    ts.post_step! = f!
    LibPETSc.TSSetPostStep($PetscLib, ts, fptr)
    return ts
end
