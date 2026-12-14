# PetscViewer - Low-level Interface

A `PetscViewer` writes PETSc objects (vectors, matrices, meshes, solvers) to the screen or to files, and reads vectors and matrices back from files.

## Overview

Viewers are used for:
- **Text output**: human-readable output for debugging
- **Binary I/O**: compact storage and checkpointing
- **Visualization**: files for external tools (VTK, HDF5, MATLAB)
- **Monitoring**: printing solver progress at run time
- **Logging**: printing solver statistics and performance data

Viewer types:
- **PETSCVIEWERASCII**: human-readable text
- **PETSCVIEWERBINARY**: PETSc's platform-independent binary format
- **PETSCVIEWERVTK**: VTK files for ParaView and VisIt
- **PETSCVIEWERHDF5**: HDF5 files
- **PETSCVIEWERDRAW**: X11 graphics (2D plots, contours)
- **PETSCVIEWERSOCKET**: streaming over a socket to MATLAB or Python
- **PETSCVIEWERMATLAB**: MATLAB-compatible output

## Basic Usage

```julia
using PETSc, MPI

# Initialize PETSc
petsclib = PETSc.getlib()
PETSc.initialize(petsclib)

# ASCII viewer; with no file name set it prints to stdout
viewer = LibPETSc.PetscViewerCreate(petsclib, LibPETSc.PETSC_COMM_SELF)
LibPETSc.PetscViewerSetType(petsclib, viewer, LibPETSc.PETSCVIEWERASCII)
LibPETSc.PetscViewerFileSetMode(petsclib, viewer, LibPETSc.FILE_MODE_WRITE)

# View a vector
# LibPETSc.VecView(petsclib, vec, viewer)

# View a matrix
# LibPETSc.MatView(petsclib, mat, viewer)

# Cleanup
LibPETSc.PetscViewerDestroy(petsclib, viewer)

PETSc.finalize(petsclib)
```

## Convenience Functions

PETSc.jl wraps PETSc's predefined stdout and stderr viewers as functions:

```julia
# Get stdout viewer (single process)
viewer_stdout_self = LibPETSc.PETSC_VIEWER_STDOUT_SELF(petsclib)

# Get stdout viewer (all processes)
viewer_stdout_world = LibPETSc.PETSC_VIEWER_STDOUT_WORLD(petsclib)

# Get stderr viewer (single process)
viewer_stderr_self = LibPETSc.PETSC_VIEWER_STDERR_SELF(petsclib)

# Get stderr viewer (all processes)
viewer_stderr_world = LibPETSc.PETSC_VIEWER_STDERR_WORLD(petsclib)

# Use them to view objects
# LibPETSc.VecView(petsclib, vec, viewer_stdout_self)
# LibPETSc.MatView(petsclib, mat, viewer_stderr_world)
# LibPETSc.VecView(petsclib, vec, LibPETSc.PETSC_VIEWER_STDOUT_WORLD(petsclib))
```

## Output to Files

### ASCII File Output

```julia
# Create ASCII file viewer
viewer = LibPETSc.PetscViewerASCIIOpen(petsclib, LibPETSc.PETSC_COMM_SELF, "output.txt")

# Set format (optional)
LibPETSc.PetscViewerPushFormat(petsclib, viewer, LibPETSc.PETSC_VIEWER_ASCII_MATLAB)

# View object
# LibPETSc.MatView(petsclib, mat, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

### Binary File Output

```julia
# Create binary viewer for checkpointing
viewer = LibPETSc.PetscViewerBinaryOpen(petsclib, MPI.COMM_WORLD, "checkpoint.dat",
                                        LibPETSc.FILE_MODE_WRITE)

# Save vector
# LibPETSc.VecView(petsclib, vec, viewer)

# Save matrix
# LibPETSc.MatView(petsclib, mat, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

### Loading from Binary Files

```julia
# Open for reading
viewer = LibPETSc.PetscViewerBinaryOpen(petsclib, MPI.COMM_WORLD, "checkpoint.dat",
                                        LibPETSc.FILE_MODE_READ)

# Load vector
vec = LibPETSc.VecCreate(petsclib, MPI.COMM_WORLD)
LibPETSc.VecLoad(petsclib, vec, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

## Visualization Formats

### VTK Output

```julia
# Create VTK viewer for ParaView/VisIt
viewer = LibPETSc.PetscViewerVTKOpen(petsclib, MPI.COMM_WORLD, "solution.vtu",
                                     LibPETSc.FILE_MODE_WRITE)

# View DM-based solution
# LibPETSc.DMView(petsclib, dm, viewer)
# LibPETSc.VecView(petsclib, solution, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

### HDF5 Output

```julia
# Create HDF5 viewer
viewer = LibPETSc.PetscViewerHDF5Open(petsclib, MPI.COMM_WORLD, "data.h5",
                                      LibPETSc.FILE_MODE_WRITE)

# Organize data in groups
LibPETSc.PetscViewerHDF5PushGroup(petsclib, viewer, "/timestep_001")
# LibPETSc.VecView(petsclib, vec, viewer)
LibPETSc.PetscViewerHDF5PopGroup(petsclib, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

## Format Options

`PetscViewerPushFormat` sets how much detail a viewer prints:

- **PETSC_VIEWER_DEFAULT**: standard format
- **PETSC_VIEWER_ASCII_MATLAB**: MATLAB-compatible format
- **PETSC_VIEWER_ASCII_DENSE**: dense matrix format
- **PETSC_VIEWER_ASCII_INFO**: summary information only
- **PETSC_VIEWER_ASCII_INFO_DETAIL**: detailed information

## Draw Viewer (Graphics)

For 2D plots in an X11 window:

```julia
# Create draw viewer; display "" selects the default display
viewer = LibPETSc.PetscViewerDrawOpen(petsclib, LibPETSc.PETSC_COMM_SELF, "", "Plot",
                                      Cint(0), Cint(0), Cint(600), Cint(600))

# View vector as bar chart
# LibPETSc.VecView(petsclib, vec, viewer)

# View matrix structure
# LibPETSc.MatView(petsclib, mat, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

## Socket Viewer (MATLAB/Python)

Stream data to a program listening on a socket:

```julia
# Create socket viewer
viewer = LibPETSc.PetscViewerSocketOpen(petsclib, MPI.COMM_WORLD, "localhost", Cint(5000))

# Send data
# LibPETSc.VecView(petsclib, vec, viewer)

LibPETSc.PetscViewerDestroy(petsclib, viewer)
```

## Monitoring Convergence

PETSc's built-in monitors (`-ksp_monitor`, `-snes_monitor`) print through viewers. To receive the residuals in Julia, register a callback instead:

```julia
# Monitor KSP residuals with a Julia callback (see the KSP page for the callback signature)
# LibPETSc.KSPMonitorSet(petsclib, ksp, monitor_cfunction, C_NULL, C_NULL)
```

## Function Reference

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/PetscViewer_wrappers.jl"]
Order   = [:function]
```

### Standard viewers (hand-written)

```@autodocs
Modules = [PETSc.LibPETSc]
Pages   = ["autowrapped/extra_wrappers.jl"]
Order   = [:function]
Filter  = t -> startswith(string(nameof(t)), "PETSC_VIEWER")
```
