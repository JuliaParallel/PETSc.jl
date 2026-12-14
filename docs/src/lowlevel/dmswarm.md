# DMSwarm (Particle Methods)

DMSwarm manages particles, for particle-in-cell (PIC), smoothed particle hydrodynamics (SPH) and other particle methods.

## Overview

DMSwarm provides:
- Particle creation, removal and migration across MPI processes
- Named per-particle fields
- Coupling to a background mesh (cell DM)
- Sorting particles by cell

## Basic Usage Pattern

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# Create a DMSwarm in PIC mode
swarm = LibPETSc.DMCreate(petsclib, MPI.COMM_WORLD)
LibPETSc.DMSetType(petsclib, swarm, LibPETSc.DMSWARM)
# The swarm needs a dimension
LibPETSc.DMSetDimension(petsclib, swarm, 1)

# PIC mode
LibPETSc.DMSwarmSetType(petsclib, swarm, LibPETSc.DMSWARM_PIC)

# Background mesh: a 1D DMDA
da = LibPETSc.DMDACreate1d(petsclib, MPI.COMM_WORLD, LibPETSc.DM_BOUNDARY_NONE, 10, 1, 1, C_NULL)

# Attach it as the cell DM
LibPETSc.DMSwarmSetCellDM(petsclib, swarm, da)

# Register a particle field `velocity` with block size 3 (x, y, z components)
LibPETSc.DMSwarmRegisterPetscDatatypeField(
    petsclib, swarm,
    "velocity", 3, LibPETSc.PETSC_DOUBLE
)

# Close field registration
LibPETSc.DMSwarmFinalizeFieldRegister(petsclib, swarm)

# Set number of particles
nparticles = 100
LibPETSc.DMSwarmSetLocalSizes(petsclib, swarm, nparticles, 0)

# DMSwarmGetField returns the block size, the data type and a raw pointer to the
# field storage (blocksize * nparticles entries); wrap it with `unsafe_wrap`.
blocksize, dtype, ptr = LibPETSc.DMSwarmGetField(petsclib, swarm, "velocity")
@assert dtype == LibPETSc.PETSC_DOUBLE
data = unsafe_wrap(Array, Ptr{Float64}(ptr), blocksize * nparticles)
# Initialize velocity values
for i in eachindex(data)
    data[i] = 0.1 * i
end
# Restore the field when done: `data` is invalid afterwards, and the swarm
# stays locked until it is restored
LibPETSc.DMSwarmRestoreField(petsclib, swarm, "velocity", blocksize, dtype)

# Cleanup
LibPETSc.DMDestroy(petsclib, swarm)
LibPETSc.DMDestroy(petsclib, da)

PETSc.finalize(petsclib)
```

## DMSwarm Functions

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["DM_wrappers.jl"]
Order   = [:function]
Filter = t -> startswith(string(nameof(t)), "DMSwarm")
```
