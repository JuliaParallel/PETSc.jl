# Frequently Asked Questions

## 1. Can I use my own PETSc library?
Yes. Compile PETSc as a dynamic (shared) library, and configure `MPI.jl` to use the MPI library PETSc was compiled with. On an HPC system where you don't know the configure options, compile one of the PETSc examples and run it with `-log_view`: the output lists the configure options used on that machine.

The PETSc version must be compatible with the one the wrappers were generated for.

Point PETSc.jl at it with `PETSc.set_library!`. [Using a custom PETSc build](@ref) has the steps, how to revert, and how to load a library for one session only.

## 2. Help, my code crashes?
Open an issue on the GitHub repository with a *short* minimal working example (MWE) and we'll look at it.

## 3. What about the garbage collector in Julia?
The GC can't free parallel PETSc objects safely, because destroying one is collective over its communicator. You have to destroy PETSc objects yourself, as the examples do. Three tools help:
1. `PETSc.with_destroy` destroys a group of objects in reverse order when a block ends, also when it throws, so every rank destroys them the same way:
   ```julia
   PETSc.with_destroy() do list
       dm  = PETSc.track!(list, PETSc.DMStag(petsclib, comm, ...))
       ksp = PETSc.track!(list, PETSc.KSP(dm))
       ...
   end
   ```
   An object that should outlive the block is taken out with `PETSc.untrack!(list, obj)`.
2. The script `scripts/audit.jl` in the PETSc.jl repository: `julia scripts/audit.jl path/to/your/file.jl` scans the file and tries to guess whether objects are destroyed.
3. Initialize with `log_view = true`: at `finalize`, PETSc lists the objects created and destroyed per class, so a leak shows as a count mismatch.

Objects on a one-rank communicator also have a finalizer, so the garbage collector frees them if you forget. The finalizer doesn't call PETSc: Julia runs it on whichever thread triggered the collection, and PETSc isn't thread safe, so a destroy there could overlap a PETSc call on another thread. It queues the object instead. The next PETSc.jl call that creates or destroys an object, or `PETSc.finalize`, destroys the queued objects on its own thread. A program that creates many serial objects and then makes no such call for a long time keeps them in memory until it does.

## 4. Is it compatible with GPUs?
Yes, with a PETSc built for the GPU. The `PETSc_jll` binaries are CPU-only. For NVIDIA GPUs on x86_64 and aarch64 Linux, `PETSc.set_library!(:cuda)` selects `PETSc_CUDA_jll`; for AMD GPUs, build PETSc yourself. See [GPU Support](gpu.md).

## 5. I really like this package!
Thanks! A star on GitHub helps.

## 6. How do I cite this in publications?
Cite the [Zenodo release](https://doi.org/10.5281/zenodo.18274809).