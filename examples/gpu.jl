# EXCLUDE FROM TESTING
# GPU selection shared by the examples: `-gpu cuda` or `-gpu hip` in `cli`.
# Defines `gpu`, the KernelAbstractions `backend` and `gpu_options`, the device Vec
# and Mat types for the DM, which every multigrid level inherits. Each rank of a
# node takes its own GPU. Include it before PETSc.initialize: PETSc uses the GPU
# selected here.
import KernelAbstractions as KA

const gpu = get(PETSc.parse_options(cli), :gpu, "none")
if gpu == "cuda"
    using CUDA
elseif gpu == "hip"
    using AMDGPU
elseif gpu != "none"
    error("-gpu takes cuda or hip, got $gpu")
end

# A separate statement from the `using` above, which defines the backend types
const backend, gpu_options =
    gpu == "cuda" ? (CUDABackend(), (; dm_vec_type = "cuda", dm_mat_type = "aijcusparse")) :
    gpu == "hip"  ? (ROCBackend(),  (; dm_vec_type = "hip",  dm_mat_type = "aijhipsparse")) :
                    (KA.CPU(), (;))

# Rank number within its node
function node_rank()
    MPI.Initialized() || MPI.Init()
    node = MPI.Comm_split_type(MPI.COMM_WORLD, MPI.COMM_TYPE_SHARED, 0)
    r = MPI.Comm_rank(node)
    MPI.free(node)
    return r
end

gpu == "none" || KA.device!(backend, node_rank() % KA.ndevices(backend) + 1)
