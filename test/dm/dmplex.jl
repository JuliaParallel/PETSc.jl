# test/dm/dmplex.jl
# Tests for DMPlex (unstructured mesh) functionality.
# Covers both high-level PETSc.* wrappers and low-level LibPETSc.* calls.
# Runs across all available petsclibs (different PetscScalar/PetscInt combos).

using Test
using PETSc
using PETSc: LibPETSc
using MPI

MPI.Initialized() || MPI.Init()

# ── PETSc library ────────────────────────────────────────────────────────────
# @simple_fn / @residual_fn / @jacobian_fn evaluate their library argument at
# macro-expansion time, so it must be a module-level name before the macros
# are invoked. The FEM callbacks use the Float64/Int64 lib.

const _dmplex_petsclib = PETSc.petsclibs[1]
PETSc.initialize(_dmplex_petsclib)

const PetscInt    = _dmplex_petsclib.PetscInt

# Serial-safe communicator (shared across all lib loops)
const _TC = MPI.COMM_SELF

# An FE from PETSc.fe_create_default or fe_create_lagrange is released with
# PETSc.destroy! (the garbage collector frees it as well on one rank); one from
# LibPETSc.PetscFECreate* has no finalizer and goes through LibPETSc.PetscFEDestroy.
# Where an FE is handed to a DM, DMSetField takes its own reference, so the
# destroy can follow immediately after set_field!.

# Intel Mac (x86_64) crashes inside DMPlex + PetscFE operations with the
# current PETSc_jll binary.  Guard the PETSc-dependent testset; the pure-Julia
# vtk_merge_tensor tests below are unaffected and still run.
# No `const` here — vec.jl and mat.jl assign the same name without const in the
# shared Main scope; redeclaring it as const would raise an error in Julia LTS.
isintelmac = Sys.isapple() && Sys.ARCH == :x86_64

# ── Minimal FEM callbacks for testing ────────────────────────────────────────
# Scalar Poisson on the unit square: u = x₁ + x₂ (linear, harmonic).

# f0 body force: −Δu = 0 (u = x₁+x₂ is harmonic)
function _dm_f0(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, f0)
    f0[1] = 0.0
end
const _dm_f0_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_f0, 1)

# f1: diffusion flux ∇u
function _dm_f1(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, f1)
    for d in 1:dim_
        f1[d] = u_x[d]
    end
end
const _dm_f1_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_f1, dim_)

# Copies the first auxiliary field into the output
function _dm_copy_aux(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                      aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, out)
    out[1] = a[aOff[1]+1]
end
const _dm_copy_aux_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_copy_aux, 1)

# g3: identity stiffness tensor (Laplacian Jacobian)
function _dm_g3(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                aOff, aOff_x, a, a_t, a_x, t, utS, x, nC, cst, g3)
    fill!(g3, 0.0)
    for d in 0:dim_-1
        g3[d * dim_ + d + 1] = 1.0
    end
end
const _dm_g3_ptr = PETSc.@jacobian_fn(_dmplex_petsclib, _dm_g3, dim_ * dim_)

# exact solution: u(t, x) = x₁ + x₂  (linear → exact in P1/Q1)
function _dm_exact(t, x, u, ctx)
    u[1] = 0.0
    for d in 1:length(x)
        u[1] += x[d]
    end
end
const _dm_exact_ptr = PETSc.@simple_fn(_dmplex_petsclib, _dm_exact)

# zero BC function
function _dm_zero(t, x, u, ctx)
    fill!(u, 0.0)
end
const _dm_zero_ptr = PETSc.@simple_fn(_dmplex_petsclib, _dm_zero)

# The library's type names the C types as well as the library does.
_dm_one(t, x, u, ctx) = (u[1] = x[1] + 1; nothing)
const _dm_one_ptr = PETSc.@simple_fn(typeof(_dmplex_petsclib), _dm_one)

# A pointwise function that throws
_dm_throws(t, x, u, ctx) = error("exact solution failed")
const _dm_throws_ptr = PETSc.@simple_fn(_dmplex_petsclib, _dm_throws)
function _dm_f0_throws(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                       aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, f0)
    error("f0 failed")
end
const _dm_f0_throws_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_f0_throws, 1)

# f0 = u·x₁ + ∂u/∂x₂, recording the type it was handed
const _dm_arg_type = Ref{Any}(nothing)
function _dm_f0_args(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x,
                     aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, f0)
    _dm_arg_type[] = typeof(u_x)
    f0[1] = u[1] * x[1] + u_x[2]
end
const _dm_f0_args_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_f0_args, 1)

# Objectives of a two-field DM: ∫u₀ dx for field 0 and ∫u₁² dx for field 1
_dm_obj_u0(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, obj) =
    (obj[1] = u[uOff[1]+1]; nothing)
_dm_obj_u1sq(dim_, Nf, NfAux, uOff, uOff_x, u, u_t, u_x, aOff, aOff_x, a, a_t, a_x, t, x, nC, cst, obj) =
    (obj[1] = u[uOff[2]+1]^2; nothing)
const _dm_obj_u0_ptr   = PETSc.@residual_fn(_dmplex_petsclib, _dm_obj_u0, 1)
const _dm_obj_u1sq_ptr = PETSc.@residual_fn(_dmplex_petsclib, _dm_obj_u1sq, 1)

# ─────────────────────────────────────────────────────────────────────────────
@testset "DMPlex" begin

if isintelmac
    @test_skip "DMPlex+PETSc tests skipped on macOS Intel (known SIGSEGV in PETSc_jll)"
else

@testset "pointwise macro library argument" begin
    @test _dmplex_petsclib.PetscScalar === Float64
    x = [2.0]
    u = [0.0]
    err = ccall(_dm_one_ptr, Cint, (PetscInt, Float64, Ptr{Float64}, PetscInt, Ptr{Float64}, Ptr{Cvoid}),
                1, 0, x, 1, u, C_NULL)
    @test err == 0
    @test u[1] == 3
    @test_throws "must name a PETSc library" macroexpand(@__MODULE__, :(PETSc.@simple_fn(1, _dm_one)))
end

# An exception must not unwind through PETSc's C frames: the wrapper returns an error code
@testset "pointwise function that throws" begin
    x = [2.0]
    u = [0.0]
    err = redirect_stderr(devnull) do
        ccall(_dm_throws_ptr, Cint, (PetscInt, Float64, Ptr{Float64}, PetscInt, Ptr{Float64}, Ptr{Cvoid}),
              1, 0, x, 1, u, C_NULL)
    end
    @test err != 0

    # f0 of a residual: dim = 1, one field, no auxiliary fields, no constants
    uOff = PetscInt[0, 1]
    ua = [1.0]
    xa = [0.5]
    out = [0.0]
    redirect_stderr(devnull) do
        ccall(_dm_f0_throws_ptr, Cvoid,
              (PetscInt, PetscInt, PetscInt, Ptr{PetscInt}, Ptr{PetscInt},
               Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{PetscInt}, Ptr{PetscInt},
               Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
               Float64, Ptr{Float64}, PetscInt, Ptr{Float64}, Ptr{Float64}),
              1, 1, 0, uOff, uOff, ua, ua, ua, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL,
              0.0, xa, 0, C_NULL, out)
    end
    @test out == [0.0]   # the call returned instead of unwinding through C

    dm = PETSc.DMPlex(_dmplex_petsclib, _TC, 2, false, [4, 4])
    fe = PETSc.fe_create_lagrange(_dmplex_petsclib, _TC, 2, 1, false, 1)
    PETSc.set_field!(dm, 0, fe)
    PETSc.destroy!(fe)
    PETSc.create_ds!(dm)
    u = PETSc.global_vec(dm)
    @test_throws "exact solution failed" PETSc.project_function!(u, dm, 0.0, [_dm_throws_ptr];
                                                                 mode = LibPETSc.INSERT_ALL_VALUES)
    foreach(PETSc.destroy!, (u, dm))
end

# DMPlexComputeIntegralFEM returns one integral per field. On the unit square
# with u₀ = x + 1 and u₁ = x + y, both exact in Q1: ∫u₀ dx = 3/2 and
# ∫u₁² dx = 1/3 + 1/2 + 1/3 = 7/6, which Q1's 2×2 Gauss rule integrates exactly
@testset "DMPlexComputeIntegralFEM, two fields" begin
    lib = _dmplex_petsclib
    dm  = PETSc.DMPlex(lib, _TC, 2, false, [4, 4])
    for field in (0, 1)
        fe = PETSc.fe_create_lagrange(lib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, field, fe)
        PETSc.destroy!(fe)
    end
    PETSc.create_ds!(dm)

    u = PETSc.global_vec(dm)
    PETSc.project_function!(u, dm, 0.0, [_dm_one_ptr, _dm_exact_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
    ds = PETSc.ds(dm)
    LibPETSc.PetscDSSetObjective(lib, ds.ptr, 0, _dm_obj_u0_ptr)
    LibPETSc.PetscDSSetObjective(lib, ds.ptr, 1, _dm_obj_u1sq_ptr)

    integral = LibPETSc.DMPlexComputeIntegralFEM(lib, dm, u, C_NULL)
    @test integral isa Vector{Float64}
    @test integral ≈ [3 / 2, 7 / 6] rtol = 1e-12
    foreach(PETSc.destroy!, (u, dm))
end

# The array arguments are AbstractVectors over PETSc's memory, and a call allocates
# nothing: PETSc makes one per quadrature point and point function
@testset "pointwise arguments" begin
    uOff = PetscInt[0, 1]
    uOff_x = PetscInt[0, 2]
    u = [2.0]
    u_x = [1.0, 3.0]
    x = [0.5, 0.25]
    out = [0.0]
    call() = ccall(_dm_f0_args_ptr, Cvoid,
                   (PetscInt, PetscInt, PetscInt, Ptr{PetscInt}, Ptr{PetscInt},
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{PetscInt}, Ptr{PetscInt},
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
                    Float64, Ptr{Float64}, PetscInt, Ptr{Float64}, Ptr{Float64}),
                   2, 1, 0, uOff, uOff_x, u, u, u_x, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL,
                   0.0, x, 0, C_NULL, out)
    call()
    @test out == [4.0]
    @test _dm_arg_type[] <: AbstractVector{Float64}
    @test (@allocated call()) == 0

    v = PETSc.PtrVector(pointer(u_x), 2)
    @test v == [1.0, 3.0]
    @test pointer(v) == pointer(u_x)
    @test_throws BoundsError v[3]
    v[2] = 5
    @test u_x[2] == 5
end


for petsclib in PETSc.petsclibs
    PETSc.initialize(petsclib)
    PetscInt_t    = petsclib.PetscInt
    PetscScalar_t = petsclib.PetscScalar

    @testset "$(PetscScalar_t)/$(PetscInt_t)" begin

    # ── Low-level: DMCreate / DMSetType / DMSetFromOptions ───────────────────
    @testset "Low-level: DMCreate + DMSetType + DMSetFromOptions" begin
        dm = LibPETSc.DMCreate(petsclib, _TC)
        @test dm isa LibPETSc.PetscDM
        @test convert(Ptr{Cvoid}, dm) != C_NULL

        LibPETSc.DMSetType(petsclib, dm, "plex")

        opts = PETSc.PetscOptions(petsclib;
                             dm_plex_dim=2, dm_plex_simplex=0,
                             dm_plex_box_faces="4,4")
        push!(opts)
        try
            LibPETSc.DMSetFromOptions(petsclib, dm)
        finally
            pop!(opts)
        end

        @test LibPETSc.DMGetType(petsclib, dm) == "plex"
        @test LibPETSc.DMGetDimension(petsclib, dm) == 2
        @test Bool(LibPETSc.DMPlexIsSimplex(petsclib, dm)) == false

        LibPETSc.DMDestroy(petsclib, dm)
        @test convert(Ptr{Cvoid}, dm) == C_NULL
    end

    # ── Low-level: DMPlexCreateBoxMesh ───────────────────────────────────────
    @testset "Low-level: DMPlexCreateBoxMesh" begin
        PetscReal_t = real(PetscScalar_t)
        faces       = PetscInt_t[4, 4]
        lower       = PetscReal_t[0, 0]
        upper       = PetscReal_t[1, 1]
        periodicity = [LibPETSc.DM_BOUNDARY_NONE, LibPETSc.DM_BOUNDARY_NONE]

        dm = LibPETSc.DMPlexCreateBoxMesh(
            petsclib, _TC,
            PetscInt_t(2),
            LibPETSc.PetscBool(false),
            faces, lower, upper, periodicity,
            LibPETSc.PetscBool(true),   # interpolate
            PetscInt_t(0),              # localize_height
            LibPETSc.PetscBool(false),  # sparse_localize
        )
        @test dm isa LibPETSc.PetscDM
        @test convert(Ptr{Cvoid}, dm) != C_NULL
        @test LibPETSc.DMGetDimension(petsclib, dm) == 2
        @test Bool(LibPETSc.DMPlexIsSimplex(petsclib, dm)) == false

        # Low-level vector creation
        gvec = LibPETSc.DMCreateGlobalVector(petsclib, dm)
        @test convert(Ptr{Cvoid}, gvec) != C_NULL
        lvec = LibPETSc.DMCreateLocalVector(petsclib, dm)
        @test convert(Ptr{Cvoid}, lvec) != C_NULL

        # Low-level scatter: global → local
        @test_nowarn LibPETSc.DMGlobalToLocal(
            petsclib, dm, gvec, LibPETSc.INSERT_VALUES, lvec)

        # Low-level clone
        dm2 = LibPETSc.DMClone(petsclib, dm)
        @test convert(Ptr{Cvoid}, dm2) != C_NULL
        @test LibPETSc.DMGetDimension(petsclib, dm2) == 2

        # Low-level block size
        @test LibPETSc.DMGetBlockSize(petsclib, dm) == 1

        LibPETSc.VecDestroy(petsclib, gvec)
        LibPETSc.VecDestroy(petsclib, lvec)
        LibPETSc.DMDestroy(petsclib, dm)
        LibPETSc.DMDestroy(petsclib, dm2)
    end

    # ── Low-level: simplex (triangle) box mesh ───────────────────────────────
    # DMPlexCreateBoxMesh with simplex=true requires double-precision geometry;
    # Float32 builds (PetscReal=Float32) fail with PetscError(63).
    if real(PetscScalar_t) != Float32
    @testset "Low-level: DMPlexCreateBoxMesh (simplex)" begin
        PetscReal_t = real(PetscScalar_t)
        faces       = PetscInt_t[4, 4]
        lower       = PetscReal_t[0, 0]
        upper       = PetscReal_t[1, 1]
        periodicity = [LibPETSc.DM_BOUNDARY_NONE, LibPETSc.DM_BOUNDARY_NONE]

        dm = LibPETSc.DMPlexCreateBoxMesh(
            petsclib, _TC,
            PetscInt_t(2),
            LibPETSc.PetscBool(true),
            faces, lower, upper, periodicity,
            LibPETSc.PetscBool(true),
            PetscInt_t(0),
            LibPETSc.PetscBool(false),
        )
        @test Bool(LibPETSc.DMPlexIsSimplex(petsclib, dm)) == true
        LibPETSc.DMDestroy(petsclib, dm)
    end
    end # real(PetscScalar_t) != Float32

    # ── Low-level: topology / section queries returning PETSc-owned arrays ───
    # These wrappers return non-owning views (unsafe_wrap) sized from the paired
    # count output or the matching *Size query; Restore functions take the views.
    if real(PetscScalar_t) != Float32
    @testset "Low-level: DMPlex array-returning queries" begin
        PetscReal_t = real(PetscScalar_t)
        dm = LibPETSc.DMPlexCreateBoxMesh(
            petsclib, _TC, PetscInt_t(2), LibPETSc.PetscBool(true),
            PetscInt_t[2, 2], PetscReal_t[0, 0], PetscReal_t[1, 1],
            [LibPETSc.DM_BOUNDARY_NONE, LibPETSc.DM_BOUNDARY_NONE],
            LibPETSc.PetscBool(true), PetscInt_t(0), LibPETSc.PetscBool(false))
        cStart, cEnd = LibPETSc.DMPlexGetHeightStratum(petsclib, dm, PetscInt_t(0))
        vStart, vEnd = LibPETSc.DMPlexGetDepthStratum(petsclib, dm, PetscInt_t(0))
        eStart, eEnd = LibPETSc.DMPlexGetDepthStratum(petsclib, dm, PetscInt_t(1))

        # cone / orientation / support
        cone = LibPETSc.DMPlexGetCone(petsclib, dm, cStart)
        @test length(cone) == 3 && all(eStart .<= cone .< eEnd)
        @test length(LibPETSc.DMPlexGetConeOrientation(petsclib, dm, cStart)) == 3
        c2, o2 = LibPETSc.DMPlexGetOrientedCone(petsclib, dm, cStart)
        @test c2 == cone && length(o2) == 3
        LibPETSc.DMPlexRestoreOrientedCone(petsclib, dm, cStart, c2, o2)
        sup = LibPETSc.DMPlexGetSupport(petsclib, dm, cone[1])
        @test length(sup) == LibPETSc.DMPlexGetSupportSize(petsclib, dm, cone[1])
        @test cStart in sup

        # transitive closure: 1 cell + 3 edges + 3 vertices, interleaved with orientations
        np, pts = LibPETSc.DMPlexGetTransitiveClosure(petsclib, dm, cStart, LibPETSc.PETSC_TRUE)
        @test np == 7 && length(pts) == 14 && pts[1] == cStart
        @test count(i -> vStart <= pts[2i-1] < vEnd, 1:np) == 3
        LibPETSc.DMPlexRestoreTransitiveClosure(petsclib, dm, cStart, LibPETSc.PETSC_TRUE, np, pts)

        # join of the two vertices of an edge is that edge; meet of two edges is a vertex
        ec = collect(LibPETSc.DMPlexGetCone(petsclib, dm, cone[1]))
        nj, jn = LibPETSc.DMPlexGetJoin(petsclib, dm, PetscInt_t(2), ec)
        @test nj == 1 && jn[1] == cone[1]
        LibPETSc.DMPlexRestoreJoin(petsclib, dm, PetscInt_t(2), ec, nj, jn)
        e2 = collect(cone[1:2])
        nm, mt = LibPETSc.DMPlexGetMeet(petsclib, dm, PetscInt_t(2), e2)
        @test nm == 1 && vStart <= mt[1] < vEnd
        LibPETSc.DMPlexRestoreMeet(petsclib, dm, PetscInt_t(2), e2, nm, mt)

        # cell coordinates (3 vertices × 2 components)
        isDG, Nc, arr, crd = LibPETSc.DMPlexGetCellCoordinates(petsclib, dm, cStart)
        @test Nc == 6 && length(crd) == 6
        LibPETSc.DMPlexRestoreCellCoordinates(petsclib, dm, cStart, isDG, Nc, arr, crd)

        # two-field section: 2 dofs per vertex (field 0), 1 dof per cell (field 1)
        pStart, pEnd = LibPETSc.DMPlexGetChart(petsclib, dm)
        s = Ref(LibPETSc.PetscSectionCreate(petsclib, _TC))
        LibPETSc.PetscSectionSetNumFields(petsclib, s[], PetscInt_t(2))
        LibPETSc.PetscSectionSetFieldComponents(petsclib, s[], PetscInt_t(0), PetscInt_t(2))
        LibPETSc.PetscSectionSetFieldComponents(petsclib, s[], PetscInt_t(1), PetscInt_t(1))
        LibPETSc.PetscSectionSetChart(petsclib, s[], pStart, pEnd)
        for v in vStart:vEnd-one(PetscInt_t)
            LibPETSc.PetscSectionSetFieldDof(petsclib, s[], v, PetscInt_t(0), PetscInt_t(2))
            LibPETSc.PetscSectionSetDof(petsclib, s[], v, PetscInt_t(2))
        end
        for c in cStart:cEnd-one(PetscInt_t)
            LibPETSc.PetscSectionSetFieldDof(petsclib, s[], c, PetscInt_t(1), PetscInt_t(1))
            LibPETSc.PetscSectionSetDof(petsclib, s[], c, PetscInt_t(1))
        end
        LibPETSc.PetscSectionSetUp(petsclib, s[])
        LibPETSc.DMSetLocalSection(petsclib, dm, s[])
        nu = 2*(vEnd-vStart); npr = cEnd-cStart

        # field index sets
        nf, names, fields = LibPETSc.DMCreateFieldIS(petsclib, dm)
        @test nf == 2 && length(fields) == 2
        @test LibPETSc.ISGetLocalSize(petsclib, fields[1]) == nu
        @test LibPETSc.ISGetLocalSize(petsclib, fields[2]) == npr
        idx = LibPETSc.ISGetIndices(petsclib, fields[2])
        @test length(idx) == npr
        LibPETSc.ISRestoreIndices(petsclib, fields[2], idx)
        foreach(PETSc.destroy!, fields)

        # local-to-global mapping indices
        ltog = LibPETSc.DMGetLocalToGlobalMapping(petsclib, dm)
        gidx = LibPETSc.ISLocalToGlobalMappingGetIndices(petsclib, ltog)
        @test length(gidx) == nu + npr && sort(gidx) == collect(0:nu+npr-1)
        LibPETSc.ISLocalToGlobalMappingRestoreIndices(petsclib, ltog, gidx)

        # closure indices and closure values
        gs = LibPETSc.DMGetGlobalSection(petsclib, dm)
        ni, ind, offs = LibPETSc.DMPlexGetClosureIndices(petsclib, dm, s[], gs, cStart, LibPETSc.PETSC_TRUE, C_NULL)
        @test ni == 7 && length(ind) == 7 && offs[2] == 6
        LibPETSc.DMPlexRestoreClosureIndices(petsclib, dm, s[], gs, cStart, LibPETSc.PETSC_TRUE, ni, ind, C_NULL, C_NULL)
        lv = LibPETSc.DMCreateLocalVector(petsclib, dm)
        LibPETSc.VecSet(petsclib, lv, PetscScalar_t(3))
        cs, vals = LibPETSc.DMPlexVecGetClosure(petsclib, dm, s[], lv, cStart)
        @test cs == 7 && all(vals .== 3)
        LibPETSc.DMPlexVecRestoreClosure(petsclib, dm, s[], lv, cStart, cs, vals)

        # section SF graph and (empty) constraint indices
        sf = LibPETSc.DMGetSectionSF(petsclib, dm)
        nr, nl, il, ir = LibPETSc.PetscSFGetGraph(petsclib, sf)
        @test nr == nu + npr && nl == nu + npr
        @test isempty(LibPETSc.PetscSectionGetConstraintIndices(petsclib, s[], vStart))

        LibPETSc.VecDestroy(petsclib, lv)
        LibPETSc.DMDestroy(petsclib, dm)
    end
    end # real(PetscScalar_t) != Float32

    # ── Low-level: PetscFE creation ──────────────────────────────────────────
    @testset "Low-level: PetscFECreateDefault" begin
        opts = PETSc.PetscOptions(petsclib; petscspace_degree=1)
        push!(opts)
        fe = try
            LibPETSc.PetscFECreateDefault(
                petsclib, _TC,
                PetscInt_t(2), PetscInt_t(1),
                LibPETSc.PetscBool(false),    # not simplex
                "",
                PetscInt_t(-1),
            )
        finally
            pop!(opts)
        end
        @test convert(Ptr{Cvoid}, fe) != C_NULL
        LibPETSc.PetscFEDestroy(petsclib, fe)
    end

    @testset "Low-level: PetscFECreateLagrange" begin
        fe1 = LibPETSc.PetscFECreateLagrange(
            petsclib, _TC,
            PetscInt_t(2), PetscInt_t(1),
            LibPETSc.PetscBool(false),
            PetscInt_t(1),
            PetscInt_t(-1),
        )
        @test convert(Ptr{Cvoid}, fe1) != C_NULL
        LibPETSc.PetscFEDestroy(petsclib, fe1)
        fe2 = LibPETSc.PetscFECreateLagrange(
            petsclib, _TC,
            PetscInt_t(2), PetscInt_t(1),
            LibPETSc.PetscBool(false),
            PetscInt_t(2),
            PetscInt_t(-1),
        )
        @test convert(Ptr{Cvoid}, fe2) != C_NULL
        LibPETSc.PetscFEDestroy(petsclib, fe2)
    end

    # ── High-level: options-based constructor ────────────────────────────────
    @testset "DMPlex options constructor" begin
        dm = PETSc.DMPlex(petsclib, _TC;
                          dm_plex_dim=2, dm_plex_simplex=0,
                          dm_plex_box_faces="4,4")
        @test dm isa PETSc.DMPlex
        @test convert(Ptr{Cvoid}, dm) != C_NULL
        @test LibPETSc.DMGetType(petsclib, dm) == "plex"
        @test LibPETSc.DMGetDimension(petsclib, dm) == 2

        PETSc.destroy!(dm)
    end

    # ── High-level: explicit box constructor ─────────────────────────────────
    @testset "DMPlex explicit box constructor" begin
        dm_hex = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        @test dm_hex isa PETSc.DMPlex
        @test convert(Ptr{Cvoid}, dm_hex) != C_NULL
        @test LibPETSc.DMGetDimension(petsclib, dm_hex) == 2

        if real(PetscScalar_t) != Float32
            dm_tri = PETSc.DMPlex(petsclib, _TC, 2, true, [4, 4])
            @test dm_tri isa PETSc.DMPlex
            @test LibPETSc.DMGetDimension(petsclib, dm_tri) == 2
            PETSc.destroy!(dm_tri)
        end

        dm_3d = PETSc.DMPlex(petsclib, _TC, 3, false, [2, 2, 2])
        @test dm_3d isa PETSc.DMPlex
        @test LibPETSc.DMGetDimension(petsclib, dm_3d) == 3

        PETSc.destroy!(dm_hex)
        PETSc.destroy!(dm_3d)
    end

    # ── issimplex ────────────────────────────────────────────────────────
    @testset "issimplex" begin
        dm_hex = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        @test PETSc.issimplex(dm_hex) == false
        if real(PetscScalar_t) != Float32
            dm_tri = PETSc.DMPlex(petsclib, _TC, 2, true,  [4, 4])
            @test PETSc.issimplex(dm_tri) == true
            PETSc.destroy!(dm_tri)
        end

        PETSc.destroy!(dm_hex)
    end

    # ── distribute on one rank: an owned clone with the fields ───────────
    @testset "distribute on one rank" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)
        u = PETSc.global_vec(dm)
        n = length(u)
        PETSc.destroy!(u)

        d = PETSc.distribute(dm; overlap = 0)
        @test d isa PETSc.DMPlex
        @test PETSc.owns(d)
        @test d.ptr != C_NULL && d.ptr != dm.ptr

        # the old mesh can go, as in `d = distribute(dm); destroy!(dm); dm = d`
        PETSc.destroy!(dm)
        @test LibPETSc.DMGetNumFields(petsclib, d) == 1
        u = PETSc.global_vec(d)
        @test length(u) == n > 0
        foreach(PETSc.destroy!, (u, d))
    end

    # ── handles for PetscFE, DMLabel and MatNullSpace ─────────────────────
    @testset "typed handles" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        fe2 = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        @test fe isa LibPETSc.PetscFE{typeof(petsclib)}
        @test PETSc.owns(fe)
        @test fe.age == petsclib.age

        # copy_quadrature! mutates its first argument
        @test PETSc.copy_quadrature!(fe2, fe) === fe2

        # the library comes from the handle
        @test PETSc.set_name!(fe, "u") === fe
        @test PETSc.set_name!(dm, "mesh") === dm

        # a constant null space on an FE and on an index set
        @test PETSc.compose_constant_nullspace!(fe) === fe
        nsp = PETSc.mat_nullspace_create(petsclib, _TC; has_const = true)
        @test nsp isa LibPETSc.MatNullSpace{typeof(petsclib)}
        PETSc.destroy!(nsp)
        @test nsp.ptr == C_NULL
        @test_throws "was destroyed" LibPETSc.MatNullSpaceView(petsclib, nsp, LibPETSc.PETSC_VIEWER_STDOUT_SELF(petsclib))

        # a label is borrowed from its DM; a missing one is `nothing`
        lbl = PETSc.label(dm, "marker")
        @test lbl isa LibPETSc.DMLabel{typeof(petsclib)}
        @test !PETSc.owns(lbl)
        PETSc.destroy!(lbl)
        @test lbl.ptr != C_NULL
        @test isnothing(PETSc.label(dm, "no_such_label"))

        # set_field! takes the FE, and a label or none
        @test PETSc.set_field!(dm, 0, fe) === dm
        @test_throws MethodError PETSc.set_field!(dm, 0, fe.ptr)

        # a destroyed FE cannot be passed to PETSc again
        PETSc.destroy!(fe)
        @test fe.ptr == C_NULL
        @test_throws "was destroyed" PETSc.set_field!(dm, 1, fe)
        @test PETSc.destroy!(fe) === nothing
        PETSc.destroy!(fe2)

        # a null space on an index set, the form the fieldsplit examples use
        is = LibPETSc.ISCreateStride(petsclib, _TC, PetscInt(4), PetscInt(0), PetscInt(1))
        @test PETSc.compose_constant_nullspace!(is) === is
        PETSc.destroy!(is)

        # an FE and a null space dropped without destroy! are freed by the collector
        function dropped()
            PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
            PETSc.mat_nullspace_create(petsclib, _TC; has_const = true)
            return nothing
        end
        dropped()
        GC.gc(); GC.gc()
        @test_nowarn PETSc.drain_destroy_queue!()

        # a label can be given to set_field!
        fe3 = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        @test PETSc.set_field!(dm, 1, fe3; label = PETSc.label(dm, "marker")) === dm
        PETSc.destroy!(fe3)

        # the discrete system of a DM is borrowed
        PETSc.create_ds!(dm)
        ds = PETSc.ds(dm)
        @test !PETSc.owns(ds)
        @test ds.age == petsclib.age

        PETSc.destroy!(dm)
    end

    # ── set_name! ───────────────────────────────────────────────────────
    @testset "set_name!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        @test_nowarn PETSc.set_name!(dm, "testmesh")
        @test_nowarn PETSc.set_name!(fe, "temperature")
        PETSc.destroy!(fe)

        PETSc.destroy!(dm)
    end

    # ── label ─────────────────────────────────────────────────────────────
    @testset "label" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        # DMPlexCreateBoxMesh always creates a "marker" label for the boundary
        lbl = PETSc.label(dm, "marker")
        @test lbl isa PETSc.LibPETSc.DMLabel
        @test !PETSc.owns(lbl)
        # Non-existent label → nothing
        lbl_none = PETSc.label(dm, "no_such_label_xyz")
        @test isnothing(lbl_none)

        PETSc.destroy!(dm)
    end

    # ── fe_create_default ────────────────────────────────────────────────────
    @testset "fe_create_default" begin
        fe = PETSc.fe_create_default(petsclib, _TC, 2, 1, false; degree = 1)
        @test convert(Ptr{Cvoid}, fe) != C_NULL
        PETSc.destroy!(fe)
        if real(PetscScalar_t) != Float32
            fe2 = PETSc.fe_create_default(petsclib, _TC, 2, 2, true; degree = 2)
            @test convert(Ptr{Cvoid}, fe2) != C_NULL
            PETSc.destroy!(fe2)
        end
    end

    # ── fe_create_lagrange ───────────────────────────────────────────────────
    @testset "fe_create_lagrange" begin
        fe_q1 = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        @test convert(Ptr{Cvoid}, fe_q1) != C_NULL
        PETSc.destroy!(fe_q1)
        fe_q2 = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 2)
        @test convert(Ptr{Cvoid}, fe_q2) != C_NULL
        PETSc.destroy!(fe_q2)
        if real(PetscScalar_t) != Float32
            fe_p1 = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, true, 1)
            @test convert(Ptr{Cvoid}, fe_p1) != C_NULL
            PETSc.destroy!(fe_p1)
        end
        fe_3d = PETSc.fe_create_lagrange(petsclib, _TC, 3, 3, false, 1)
        @test convert(Ptr{Cvoid}, fe_3d) != C_NULL
        PETSc.destroy!(fe_3d)
    end

    # ── set_field! / create_ds! / ds ────────────────────────────────────────
    @testset "set_field! / create_ds! / ds" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_name!(fe, "u")

        @test_nowarn PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        @test_nowarn PETSc.create_ds!(dm)

        ds = PETSc.ds(dm)
        @test ds isa PETSc.PetscDS

        # ds belongs to dm, so destroying dm is enough.
        PETSc.destroy!(dm)
    end

    # ── PetscDS: set_constants! ──────────────────────────────────────────────
    @testset "PetscDS: set_constants!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)
        ds = PETSc.ds(dm)
        @test_nowarn PETSc.set_constants!(ds, [1.0, 2.0, 3.0])

        PETSc.destroy!(dm)
    end

    # ── PetscDS: set_residual! / set_jacobian! / set_exact_solution! ─────────
    @testset "PetscDS: set_residual! / set_jacobian! / set_exact_solution!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)
        ds = PETSc.ds(dm)

        @test_nowarn PETSc.set_residual!(ds, 0, _dm_f0_ptr, _dm_f1_ptr)
        @test_nowarn PETSc.set_jacobian!(ds, 0, 0, C_NULL, C_NULL, C_NULL, _dm_g3_ptr)
        @test_nowarn PETSc.set_exact_solution!(ds, 0, _dm_exact_ptr)

        PETSc.destroy!(dm)
    end

    # ── PetscDS: set_jacobian_preconditioner! ────────────────────────────────
    @testset "PetscDS: set_jacobian_preconditioner!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)
        ds = PETSc.ds(dm)
        @test_nowarn PETSc.set_jacobian_preconditioner!(
            ds, 0, 0, C_NULL, C_NULL, C_NULL, _dm_g3_ptr)

        PETSc.destroy!(dm)
    end

    # ── global_vec / local_vec ───────────────────────────
    @testset "global_vec / local_vec" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        gvec = PETSc.global_vec(dm)
        @test convert(Ptr{Cvoid}, gvec) != C_NULL

        lvec = PETSc.local_vec(dm)
        @test convert(Ptr{Cvoid}, lvec) != C_NULL

        PETSc.destroy!(gvec)
        PETSc.destroy!(lvec)
        PETSc.destroy!(dm)
    end

    # ── global_to_local! ──────────────────────────────────────────────────
    @testset "global_to_local!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        gvec = PETSc.global_vec(dm)
        lvec = PETSc.local_vec(dm)
        @test_nowarn PETSc.global_to_local!(lvec, dm, gvec)

        PETSc.destroy!(gvec)
        PETSc.destroy!(lvec)
        PETSc.destroy!(dm)
    end

    # ── clone ──────────────────────────────────────────────────────────────
    @testset "clone" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        dm2 = PETSc.clone(dm)
        @test dm2 isa PETSc.DMPlex
        @test convert(Ptr{Cvoid}, dm2) != C_NULL
        # Clone has distinct pointer but same topology
        @test convert(Ptr{Cvoid}, dm2) != convert(Ptr{Cvoid}, dm)
        @test LibPETSc.DMGetDimension(petsclib, dm2) == 2
        @test PETSc.issimplex(dm2) == false

        PETSc.destroy!(dm2)
        PETSc.destroy!(dm)
    end

    # ── coarse_dm (non-hierarchical mesh → NULL coarse) ──────────────────
    @testset "coarse_dm (no hierarchy)" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        cdm = PETSc.coarse_dm(dm)
        @test cdm isa LibPETSc.AbstractPetscDM
        @test convert(Ptr{Cvoid}, cdm) == C_NULL

        # cdm is borrowed from dm (and NULL here), so only dm is destroyed.
        PETSc.destroy!(dm)
    end

    # ── copy_disc! ────────────────────────────────────────────────────────
    @testset "copy_disc!" begin
        dm_src = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_name!(fe, "u")
        PETSc.set_field!(dm_src, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm_src)
        ds_src = PETSc.ds(dm_src)
        PETSc.set_exact_solution!(ds_src, 0, _dm_exact_ptr)

        dm_dst = PETSc.clone(dm_src)
        @test LibPETSc.DMGetNumFields(petsclib, dm_dst) == 0
        # The destination comes first, as for `copyto!`, and is returned
        @test PETSc.copy_disc!(dm_dst, dm_src) === dm_dst

        # After copy_disc, the destination has the field and a DS
        @test LibPETSc.DMGetNumFields(petsclib, dm_dst) == 1
        ds_dst = PETSc.ds(dm_dst)
        @test ds_dst isa PETSc.PetscDS
        @test LibPETSc.DMGetNumFields(petsclib, dm_src) == 1

        PETSc.destroy!(dm_dst)
        PETSc.destroy!(dm_src)
    end

    # ── Multi-field DS setup ──────────────────────────────────────────────────
    @testset "Multi-field DS (2 fields)" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        # field 0: scalar u; field 1: scalar p
        fe_u = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 2)
        fe_p = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_name!(fe_u, "velocity")
        PETSc.set_name!(fe_p, "pressure")
        @test_nowarn PETSc.set_field!(dm, 0, fe_u)
        PETSc.destroy!(fe_u)
        @test_nowarn PETSc.set_field!(dm, 1, fe_p)
        PETSc.destroy!(fe_p)
        @test_nowarn PETSc.create_ds!(dm)

        ds = PETSc.ds(dm)
        @test ds isa PETSc.PetscDS

        gvec = PETSc.global_vec(dm)
        @test convert(Ptr{Cvoid}, gvec) != C_NULL

        PETSc.destroy!(gvec)
        PETSc.destroy!(dm)
    end

    # Projecting the constants out of x = 1 zeroes the pressure and leaves the velocity
    @testset "set_constant_nullspace!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [3, 3])
        for (field, degree) in ((0, 2), (1, 1))
            fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, degree)
            PETSc.set_field!(dm, field, fe)
            PETSc.destroy!(fe)
        end
        PETSc.create_ds!(dm)
        @test PETSc.set_constant_nullspace!(dm, 1) === dm

        A = PETSc.PetscMat(dm)
        nsp = LibPETSc.MatNullSpace{typeof(petsclib)}(C_NULL; own = false)
        LibPETSc.MatGetNullSpace(petsclib, A, nsp)
        @test nsp.ptr != C_NULL
        x = PETSc.global_vec(dm)
        fill!(x, 1)
        LibPETSc.MatNullSpaceRemove(petsclib, nsp, x)
        _, _, (is_u, is_p) = LibPETSc.DMCreateFieldIS(petsclib, dm)
        for (is, expected) in ((is_u, 1), (is_p, 0))
            sub = LibPETSc.VecGetSubVector(petsclib, x, is)
            @test all(v -> isapprox(v, expected; atol = 1e-12), sub[:])
            LibPETSc.VecRestoreSubVector(petsclib, x, is, sub)
        end
        foreach(PETSc.destroy!, (is_u, is_p, x, A, dm))
    end

    # ── add_boundary! ────────────────────────────────────────────────────────
    @testset "add_boundary!" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_name!(fe, "u")
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        label = PETSc.label(dm, "marker")
        @test !isnothing(label)

        ret = PETSc.add_boundary!(
            dm,
            LibPETSc.DM_BC_ESSENTIAL, "dirichlet", label,
            PetscInt_t[1], 0, PetscInt_t[], _dm_zero_ptr,
        )
        @test ret === dm
        ds = LibPETSc.DMGetDS(petsclib, dm)
        @test LibPETSc.PetscDSGetNumBoundary(petsclib, ds) == 1

        PETSc.destroy!(dm)
    end

    # ── project_function! + l2diff ─────────────────────────────
    # Only for real Float64 scalar type: callbacks are typed for Float64.
    if PetscScalar_t == Float64
    @testset "project_function! + l2diff" begin
        # 2D hex mesh, 8×8: project u = x₁+x₂ (linear, exact in Q1).
        # The L² error of the projected function vs itself must be ≈ 0.
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [8, 8])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_name!(fe, "u")
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        u = PETSc.global_vec(dm)
        PETSc.project_function!(u, dm, 0.0, [_dm_exact_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)

        l2err = PETSc.l2diff(dm, 0.0, [_dm_exact_ptr], nothing, u)
        @test l2err ≈ 0.0 atol = 1e-12

        PETSc.destroy!(u)
        PETSc.destroy!(dm)
    end

    # ── project_function! (simplex mesh) ──────────────────────────────────
    @testset "project_function! simplex" begin
        dm = PETSc.DMPlex(petsclib, _TC, 2, true, [8, 8])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, true, 1)
        PETSc.set_name!(fe, "u")
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        u = PETSc.global_vec(dm)
        PETSc.project_function!(u, dm, 0.0, [_dm_exact_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)

        l2err = PETSc.l2diff(dm, 0.0, [_dm_exact_ptr], nothing, u)
        @test l2err ≈ 0.0 atol = 1e-12

        PETSc.destroy!(u)
        PETSc.destroy!(dm)
    end

    # ── 3D hex mesh basic sanity ──────────────────────────────────────────────
    @testset "3D hex mesh + FE + project" begin
        dm = PETSc.DMPlex(petsclib, _TC, 3, false, [4, 4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 3, 1, false, 1)
        PETSc.set_name!(fe, "u3d")
        PETSc.set_field!(dm, 0, fe)
        PETSc.destroy!(fe)
        PETSc.create_ds!(dm)

        # _dm_exact sums all coordinate components, works in any dimension.
        u = PETSc.global_vec(dm)
        PETSc.project_function!(u, dm, 0.0, [_dm_exact_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
        l2err = PETSc.l2diff(dm, 0.0, [_dm_exact_ptr], nothing, u)
        @test l2err ≈ 0.0 atol = 1e-12

        PETSc.destroy!(u)
        PETSc.destroy!(dm)
    end

    # ── set_auxiliary_vec! ───────────────────────────────────────────────────
    @testset "set_auxiliary_vec!" begin
        # The pointwise functions of dm see the attached field as `a`: projecting a
        # copy of it gives back the u = x₁ + x₂ put in, exact in Q1
        dm = PETSc.DMPlex(petsclib, _TC, 2, false, [4, 4])
        fe = PETSc.fe_create_lagrange(petsclib, _TC, 2, 1, false, 1)
        PETSc.set_field!(dm, 0, fe)
        PETSc.create_ds!(dm)
        dm_aux = PETSc.clone(dm)
        PETSc.set_field!(dm_aux, 0, fe)
        PETSc.create_ds!(dm_aux)
        PETSc.destroy!(fe)

        aux = PETSc.global_vec(dm_aux)
        PETSc.project_function!(aux, dm_aux, 0.0, [_dm_exact_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
        aux_local = PETSc.global_to_local!(PETSc.local_vec(dm_aux), dm_aux, aux)
        @test PETSc.set_auxiliary_vec!(dm, aux_local) === dm

        u, v = PETSc.global_vec(dm), PETSc.global_vec(dm)
        PETSc.project_field!(v, dm, 0.0, u, [_dm_copy_aux_ptr]; mode = LibPETSc.INSERT_ALL_VALUES)
        @test PETSc.l2diff(dm, 0.0, [_dm_exact_ptr], nothing, v) ≈ 0.0 atol = 1e-12

        foreach(PETSc.destroy!, (u, v, aux_local, aux, dm_aux, dm))
    end
    end # PetscScalar_t == Float64

    end # @testset "$(PetscScalar_t)/$(PetscInt_t)"
end # for petsclib

end # if !isintelmac

end # @testset "DMPlex"

# ── vtk_merge_tensor ────────────────────────────────────────────────────────
# These tests are pure Julia string/binary manipulation — no PETSc lib needed.
# They test the copy in the examples, which ex62b_sinking.jl includes.
include(joinpath(pkgdir(PETSc), "examples", "shared", "vtk_tensor.jl"))
@testset "vtk_merge_tensor" begin

    # Build a minimal appended-binary VTK file with two sets of 9 scalar arrays
    # (simulating what PETSc writes before the tensor merge step).
    function _make_vtu(path, names)
        n     = 4          # 4 points
        nsets = length(names)
        # Each scalar array: 8-byte UInt64 header + n Float64 values
        stride = 8 + n * 8
        da_xml = ""
        for (ni, name) in enumerate(names)
            for k in 0:8
                off = ((ni - 1) * 9 + k) * stride
                da_xml *= """
        <DataArray type="Float64" Name="$(name).$(k)" NumberOfComponents="1" format="appended" offset="$(off)" />"""
            end
        end
        xml = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt64">
  <UnstructuredGrid><Piece NumberOfPoints="$(n)" NumberOfCells="1">
    <PointData>$(da_xml)
    </PointData>
  </Piece></UnstructuredGrid>
  <AppendedData encoding="raw">
_"""
        open(path, "w") do io
            write(io, xml)
            for _ in 1:(nsets * 9)
                write(io, UInt64(n * 8))
                for v in 1.0:Float64(n); write(io, v); end
            end
            write(io, "\n  </AppendedData>\n</VTKFile>\n")
        end
    end

    @testset "single tensor" begin
        f = tempname() * ".vtu"
        _make_vtu(f, ["strainrate"])
        vtk_merge_tensor(f, "strainrate")
        xml = read(f, String)
        @test contains(xml, "Tensors=\"strainrate\"")
        @test contains(xml, "Name=\"strainrate\" NumberOfComponents=\"9\"")
        @test !contains(xml, "strainrate.0")   # individual scalars replaced
    end

    @testset "two tensors — Tensors attribute has both names" begin
        f = tempname() * ".vtu"
        _make_vtu(f, ["strainrate", "stress_dev"])
        vtk_merge_tensor(f, "strainrate", "stress_dev")
        xml = read(f, String)
        @test contains(xml, "Tensors=\"strainrate stress_dev\"")
        @test contains(xml, "Name=\"strainrate\" NumberOfComponents=\"9\"")
        @test contains(xml, "Name=\"stress_dev\" NumberOfComponents=\"9\"")
        @test !contains(xml, "strainrate.0")
        @test !contains(xml, "stress_dev.0")
    end

    @testset "a name without 9 arrays" begin
        path = tempname() * ".vtu"
        _make_vtu(path, ["strainrate"])
        @test_throws "has 0 arrays named stress.k, expected 9" vtk_merge_tensor(path, "stress")
        @test_throws "no file" vtk_merge_tensor(path * ".missing", "strainrate")
        rm(path)
    end

    # The merge replaces one span of XML and one of binary data: arrays that are
    # not consecutive would lose whatever sits between them
    @testset "arrays not one after the other" begin
        path = tempname() * ".vtu"
        stride = 8 + 4 * 8
        tag(k, off) = "Name=\"strainrate.$k\" NumberOfComponents=\"1\" " *
                      "format=\"appended\" offset=\"$off\""

        # Another array listed between components 4 and 5
        _make_vtu(path, ["strainrate"])
        other = "Name=\"other\" format=\"appended\" offset=\"0\" />\n<DataArray "
        write(path, replace(read(path, String), tag(5, 5stride) => other * tag(5, 5stride)))
        @test_throws "not listed one after the other" vtk_merge_tensor(path, "strainrate")

        # The data of components 3 and 4 stored in swapped order
        _make_vtu(path, ["strainrate"])
        xml = read(path, String)
        swapped = replace(xml, tag(3, 3stride) => tag(3, 4stride),
                               tag(4, 4stride) => tag(4, 3stride))
        write(path, swapped)
        @test_throws "are not stored one after the other" vtk_merge_tensor(path, "strainrate")
        rm(path)
    end

    @testset "second name not 'T' (regression for SubString[1] bug)" begin
        # Before the fix, the Tensors attribute read "T stress_dev" instead of
        # "strainrate stress_dev" because replace() passes SubString, not RegexMatch,
        # so m2[1] gave the first character 'T' of "Tensors=..." rather than the
        # capture group.
        f = tempname() * ".vtu"
        _make_vtu(f, ["strainrate", "stress_dev"])
        vtk_merge_tensor(f, "strainrate", "stress_dev")
        xml = read(f, String)
        @test !contains(xml, "\"T stress_dev\"")
        @test !contains(xml, "\"T strainrate\"")
    end
end
