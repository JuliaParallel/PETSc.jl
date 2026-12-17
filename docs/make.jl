using Documenter, PETSc

# The maintainer guide for regenerating the LibPETSc wrappers lives next to the generator;
# mirror it into the manual so it is published with the docs (docs/src/dev/wrapping.md is ignored by git).
cp(joinpath(@__DIR__, "..", "wrapping", "WRAPPING.md"), joinpath(@__DIR__, "src", "dev", "wrapping.md"); force = true)

# The release notes are CHANGELOG.md, published as a manual page (docs/src/guide/release_notes.md
# is ignored by git). Links relative to the repository root are rewritten for the page's location,
# and issue and PR numbers link to GitHub.
function write_release_notes(changelog, out)
    text = read(changelog, String)
    text = replace(text, r"^# Changelog"m => "```@meta\nEditURL = \"../../../CHANGELOG.md\"\n```\n\n# Release notes")
    text = replace(text, "](docs/src/" => "](../")
    text = replace(text, r"(?<![\w/#\[])#(\d+)\b" => s"[#\1](https://github.com/JuliaParallel/PETSc.jl/issues/\1)")
    write(out, text)
    return nothing
end
write_release_notes(joinpath(@__DIR__, "..", "CHANGELOG.md"), joinpath(@__DIR__, "src", "guide", "release_notes.md"))

include(joinpath(@__DIR__, "api_index.jl"))
write_api_index(joinpath(@__DIR__, "src", "lowlevel", "api_index.md"))

DocMeta.setdocmeta!(PETSc, :DocTestSetup, :(using PETSc, MPI); recursive = true)

makedocs(;
    modules=[PETSc],
    sitename="PETSc.jl",
    checkdocs=:exports,  # Only check exported functions, skip LibPETSc internals
    # Every issue fails the build: a broken `@ref` or a failed `@docs` block is an error
    warnonly=false,
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        size_threshold_warn = nothing,  # Disable size warnings for large low-level API pages
        size_threshold = nothing,  # Disable size errors for large low-level API pages
    ),
    pages=[
        "Home" => "index.md",
        "Getting started" => Any[
            "Installation" => "guide/installation.md",
            "Getting started" => "guide/getting_started.md",
            "Upgrading" => "guide/upgrading.md",
            "Release notes" => "guide/release_notes.md",
        ],
        "Guides" => Any[
            "Stokes flow on a DMStag" => "guide/dmstag_stokes.md",
            "Direct solvers" => "guide/direct_solvers.md",
            "Performance" => "guide/performance.md",
            "Running on HPC Systems" => "guide/hpc.md",
            "GPU Support (CUDA, HIP)" => "guide/gpu.md",
            "FAQ" => "guide/faq.md",
        ],
        "High-level interface" => Any[
            "Vec" => "highlevel/vec.md",
            "Mat" => "highlevel/mat.md",
            "DM" => "highlevel/dm.md",
            "DMDA" => "highlevel/dmda.md",
            "DMStag" => "highlevel/dmstag.md",
            "DMPlex" => "highlevel/dmplex.md",
            "KSP" => "highlevel/ksp.md",
            "SNES" => "highlevel/snes.md",
            "TS" => "highlevel/ts.md",
            "Utilities" => "highlevel/utilities.md",
        ],
        "Low-level interface (LibPETSc)" => Any[
            "Introduction" => "lowlevel/intro.md",
            "Vec" => "lowlevel/vec.md",
            "Mat" => "lowlevel/mat.md",
            "DM" => Any[
                "DM" => "lowlevel/dm.md",
                "DMDA" => "lowlevel/dmda.md",
                "DMPlex" => "lowlevel/dmplex.md",
                "DMStag" => "lowlevel/dmstag.md",
                "DMSwarm" => "lowlevel/dmswarm.md",
                "DMForest" => "lowlevel/dmforest.md",
                "DMNetwork" => "lowlevel/dmnetwork.md",
                "DMShell and others" => "lowlevel/dmshell.md",
            ],
            "KSP" => "lowlevel/ksp.md",
            "PC (Preconditioners)" => "lowlevel/pc.md",
            "SNES" => "lowlevel/snes.md",
            "TS (Time Stepping)" => "lowlevel/ts.md",
            "Tao (Optimization)" => "lowlevel/tao.md",
            "IS (Index Sets)" => "lowlevel/is.md",
            "PetscViewer (I/O)" => "lowlevel/petscviewer.md",
            "PetscSection (DOF Layout)" => "lowlevel/petscsection.md",
            "PetscSF (Communication)" => "lowlevel/petscsf.md",
            "AO (Application Ordering)" => "lowlevel/ao.md",
            "Discretization (PetscFE, PetscDS, ...)" => "lowlevel/discretization.md",
            "PetscOptions" => "lowlevel/petscoptions.md",
            "PetscObject, Logging, Devices" => "lowlevel/petscobject.md",
            "PetscDraw (Graphics)" => "lowlevel/petscdraw.md",
            "Sys (Runtime utilities)" => "lowlevel/sys.md",
            "Utilities (Random, Layout, ...)" => "lowlevel/utilities.md",
            "PF, Partitioner, Regressor, ..." => "lowlevel/otherclasses.md",
            "C to Julia name index" => "lowlevel/api_index.md",
        ],
        "Development" => Any[
            "Contributing" => "dev/contributing.md",
            "API conventions" => "dev/conventions.md",
            "Regenerating the wrappers" => "dev/wrapping.md",
        ],
        "Funding" => "funding.md",
    ],
)

deploydocs(;
    repo="github.com/JuliaParallel/PETSc.jl.git",
    branch = "gh-pages",
    target = "build",
    devbranch = "main",
    devurl = "dev",
    forcepush=true,
    push_preview = true
)
