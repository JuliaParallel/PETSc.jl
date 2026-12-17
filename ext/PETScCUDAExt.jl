module PETScCUDAExt

using PETSc
using PETSc: LibPETSc, AbstractPetscVec, AbstractPetscMemBackend
using PETSc.LibPETSc: PETSC_MEMTYPE_DEVICE
using CUDA

# ============================================================================
#   CUDA memory backend
# ============================================================================

struct CUDAMemBackend <: AbstractPetscMemBackend end

PETSc.memtype_backend(::Val{PETSC_MEMTYPE_DEVICE}) = CUDAMemBackend()
PETSc.array_type(::Val{PETSC_MEMTYPE_DEVICE}) = CuArray

# PETSc uses the device CUDA.jl has selected, so that the device memory it hands
# out belongs to the context CUDA.jl launches kernels in. Only a PETSc built with
# CUDA reads the option; any other build would report it unused at exit.
device_options(petsclib) =
    CUDA.functional() && PETSc.has_symbol(petsclib, :VecCreateSeqCUDA) ?
    ["-device_select_cuda" => string(CUDA.deviceid(CUDA.device()))] : Pair{String, String}[]

# With the extension loaded, `memtype = :native` checkouts wrap device memory.
function __init__()
    push!(PETSc.device_memtypes, PETSC_MEMTYPE_DEVICE)
    push!(PETSc.device_option_hooks, device_options)
    return nothing
end

# CUDA.jl launches kernels on its own stream, PETSc reads on its own.
PETSc.synchronize_device(::CUDAMemBackend) = CUDA.synchronize()

# A CuArray over the device memory PETSc handed out. PETSc keeps ownership.
device_array(arr) = CUDA.unsafe_wrap(CuArray,
    reinterpret(CuPtr{eltype(arr)}, UInt(pointer(arr))), length(arr); own = false)

# ============================================================================
#   set_values_coo!
# ============================================================================

# A cuSPARSE matrix reads the values in place, through a host-typed Vector over
# the device memory that only PETSc touches. A host matrix gets a host copy.
function PETSc.coo_values(A, ::Type{T}, vals::CuArray{T}) where {T}
    occursin("cusparse", String(PETSc.type_name(A))) || return Array(vals)
    # PETSc reads on its own stream, after what CUDA.jl's stream wrote
    CUDA.synchronize()
    return unsafe_wrap(Array, Ptr{T}(UInt(pointer(vals))), length(vals))
end

# ============================================================================
#   with_local_array!
# ============================================================================

PETSc.make_local_array(cpu_arr, ::CUDAMemBackend) = device_array(cpu_arr)

# ============================================================================
#   with_local_arrays!
# ============================================================================

# Both Vecs on the device: wrap both, nothing to copy.
function PETSc._local_arrays(
    petsclib, g_fx, l_x, ::Type, fx_arr, lx_arr, ::CUDAMemBackend, ::CUDAMemBackend,
)
    return device_array(fx_arr), device_array(lx_arr), fx_arr, lx_arr, nothing
end

# One Vec on the host (coarse multigrid levels, FD coloring): the kernel still
# runs on the device. A host `l_x` is copied over; a host `g_fx` gets a device
# copy (the bounce array) that the restore copies back.
function PETSc._local_arrays(
    petsclib, g_fx, l_x, ::Type, fx_arr, lx_arr,
    fx_b::Union{Nothing, CUDAMemBackend}, lx_b::Union{Nothing, CUDAMemBackend},
)
    lx = lx_b === nothing ? CuArray(lx_arr) : device_array(lx_arr)
    fx_bounce = fx_b === nothing ? CuArray(fx_arr) : nothing
    fx = fx_bounce === nothing ? device_array(fx_arr) : fx_bounce
    return fx, lx, fx_arr, lx_arr, fx_bounce
end

function PETSc._restore_local_arrays!(
    petsclib, g_fx, l_x, fx::CuArray, lx, fx_arr::Array, lx_arr::Array, fx_bounce,
)
    CUDA.synchronize()
    fx_bounce === nothing || copyto!(fx_arr, fx_bounce)
    LibPETSc.VecRestoreArrayAndMemType(petsclib, PETSc.as_petsc_vec(g_fx), fx_arr)
    LibPETSc.VecRestoreArrayReadAndMemType(petsclib, PETSc.as_petsc_vec(l_x), lx_arr)
    return nothing
end

end # module PETScCUDAExt
