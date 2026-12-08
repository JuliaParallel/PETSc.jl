# EXCLUDE FROM TESTING
# GPU selection for the examples: -gpu cuda or -gpu hip on the command line.
# Defines `gpu`, the KernelAbstractions `backend` and gpu_options(). Each rank of
# a node takes its own GPU. Include it before PETSc.initialize, which hands the
# selected device to PETSc.
import KernelAbstractions as KA

const gpu = get(PETSc.parse_options(cli), :gpu, "none")
if gpu == "cuda"
    using CUDA
elseif gpu == "hip"
    using AMDGPU
elseif gpu != "none"
    error("-gpu takes cuda or hip, got $gpu")
end

# CUDABackend and ROCBackend exist only after the `using` above has run
const backend = gpu == "cuda" ? CUDABackend() : 
                gpu == "hip"  ? ROCBackend()  : 
                KA.CPU()

function node_rank()
    MPI.Initialized() || MPI.Init()
    node = MPI.Comm_split_type(MPI.COMM_WORLD, MPI.COMM_TYPE_SHARED, 0)
    r = MPI.Comm_rank(node)
    MPI.free(node)
    return r
end

gpu == "none" || KA.device!(backend, node_rank() % KA.ndevices(backend) + 1)

# The device Vec and Mat types for a DM, which its multigrid levels inherit.
# Read from PETSc's database, so PETSc counts -gpu as used.
function gpu_options()
    kind = get(PETSc.global_options(petsclib), :gpu, "none")
    if kind == "cuda"
        return (; dm_vec_type = "cuda", dm_mat_type = "aijcusparse")
    elseif kind == "hip"
        return (; dm_vec_type = "hip", dm_mat_type = "aijhipsparse")
    end
    return (;)
end
