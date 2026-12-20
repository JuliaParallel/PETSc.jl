module PETScAMDGPUExt

using PETSc
using PETSc: LibPETSc, AbstractPetscVec, AbstractPetscMemBackend
using PETSc.LibPETSc: PETSC_MEMTYPE_HIP
using AMDGPU

# ============================================================================
#   HIP memory backend
# ============================================================================

struct HIPMemBackend <: AbstractPetscMemBackend end

PETSc.memtype_backend(::Val{PETSC_MEMTYPE_HIP}) = HIPMemBackend()
PETSc.array_type(::Val{PETSC_MEMTYPE_HIP}) = ROCArray

# PETSc uses the device AMDGPU.jl has selected, so that the device memory it
# hands out is on the device AMDGPU.jl launches kernels on. Only a PETSc built
# with HIP reads the option; any other build would report it unused at exit.
# AMDGPU.jl counts devices from 1, HIP from 0.
device_options(petsclib) =
    AMDGPU.functional() && PETSc.has_symbol(petsclib, :VecCreateSeqHIP) ?
    ["-device_select_hip" => string(AMDGPU.device_id(AMDGPU.device()) - 1)] : Pair{String, String}[]

# With the extension loaded, `memtype = :native` checkouts wrap device memory.
function __init__()
    push!(PETSc.device_memtypes, PETSC_MEMTYPE_HIP)
    push!(PETSc.device_option_hooks, device_options)
    return nothing
end

# AMDGPU.jl launches kernels on its own stream, PETSc reads on its own.
PETSc.synchronize_device(::HIPMemBackend) = AMDGPU.synchronize()

# A ROCArray over the device memory PETSc handed out. PETSc keeps ownership.
device_array(arr) = unsafe_wrap(ROCArray, pointer(arr), length(arr); own = false)

# ============================================================================
#   set_values_coo!
# ============================================================================

# A hipSPARSE matrix reads the values in place, through a host-typed Vector over
# the device memory that only PETSc touches. A host matrix gets a host copy.
function PETSc.coo_values(A, ::Type{T}, vals::ROCArray{T}) where {T}
    occursin("hipsparse", String(PETSc.type_name(A))) || return Array(vals)
    # PETSc reads on its own stream, after what AMDGPU.jl's stream wrote
    AMDGPU.synchronize()
    return unsafe_wrap(Array, Ptr{T}(UInt(pointer(vals))), length(vals))
end

# ============================================================================
#   with_local_array!
# ============================================================================

PETSc.make_local_array(cpu_arr, ::HIPMemBackend) = device_array(cpu_arr)

# ============================================================================
#   with_local_arrays!
# ============================================================================

# Both Vecs on the device: wrap both, nothing to copy.
function PETSc._local_arrays(
    petsclib, g_fx, l_x, ::Type, fx_arr, lx_arr, ::HIPMemBackend, ::HIPMemBackend,
)
    return device_array(fx_arr), device_array(lx_arr), fx_arr, lx_arr, nothing
end

# One Vec on the host (coarse multigrid levels, FD coloring): the kernel still
# runs on the device. A host `l_x` is copied over; a host `g_fx` gets a device
# copy (the bounce array) that the restore copies back.
function PETSc._local_arrays(
    petsclib, g_fx, l_x, ::Type, fx_arr, lx_arr,
    fx_b::Union{Nothing, HIPMemBackend}, lx_b::Union{Nothing, HIPMemBackend},
)
    lx = lx_b === nothing ? ROCArray(lx_arr) : device_array(lx_arr)
    fx_bounce = fx_b === nothing ? ROCArray(fx_arr) : nothing
    fx = fx_bounce === nothing ? device_array(fx_arr) : fx_bounce
    return fx, lx, fx_arr, lx_arr, fx_bounce
end

function PETSc._restore_local_arrays!(
    petsclib, g_fx, l_x, fx::ROCArray, lx, fx_arr::Array, lx_arr::Array, fx_bounce,
)
    AMDGPU.synchronize()
    fx_bounce === nothing || copyto!(fx_arr, fx_bounce)
    LibPETSc.VecRestoreArrayAndMemType(petsclib, PETSc.as_petsc_vec(g_fx), fx_arr)
    LibPETSc.VecRestoreArrayReadAndMemType(petsclib, PETSc.as_petsc_vec(l_x), lx_arr)
    return nothing
end

end # module PETScAMDGPUExt
