using Test
using PETSc, MPI
using PETSc: LibPETSc

MPI.Initialized() || MPI.Init()

# Pointer arguments PETSc reads or writes as arrays, though its API snapshot declares them
# `T *x`. The wrappers allocate an output of the right length and take an input as a Vector
# (wrapping/generator/rules/args.toml); the expected values below are worked out by hand.
# Forms on R³ use PETSc's lexicographic basis: 2-form components are (12, 13, 23).
@testset "array arguments declared as pointers" begin
    for petsclib in PETSc.petsclibs
        PETSc.initialize(petsclib)
        R = petsclib.PetscReal

        # (a ∧ b)_ij = a_i b_j − a_j b_i
        a, b = R[1, 2, 3], R[4, 5, 6]
        @test LibPETSc.PetscDTAltVWedge(petsclib, 3, 1, 1, a, b) ≈ [-3, -6, -3]

        # (e₁ ∧ e₂)(e₁, u) = u₂
        @test LibPETSc.PetscDTAltVInterior(petsclib, 3, 2, R[1, 0, 0], R[1, 0, 0]) ≈ [0, 1, 0]

        # Pulling back by the identity is the identity, on 1-forms and on 2-forms
        I3 = vec(R[1 0 0; 0 1 0; 0 0 1])
        for k in (1, 2)
            @test LibPETSc.PetscDTAltVPullbackMatrix(petsclib, 3, 3, I3, k) ≈ I3
        end

        # NORM_1_AND_2 writes two values; the one-norm wrappers refuse it
        v = LibPETSc.VecCreateSeq(petsclib, LibPETSc.PETSC_COMM_SELF, petsclib.PetscInt(3))
        LibPETSc.VecSet(petsclib, v, petsclib.PetscScalar(-2))
        @test LibPETSc.VecNorm(petsclib, v, LibPETSc.NORM_1) ≈ 6
        @test_throws "call it with NORM_1 and with NORM_2" LibPETSc.VecNorm(petsclib, v, LibPETSc.NORM_1_AND_2)
        @test_throws "NORM_1 and NORM_2 separately" LibPETSc.VecNormEnd(petsclib, v, LibPETSc.NORM_1_AND_2)
        PETSc.destroy!(v)

        PETSc.finalize(petsclib)
    end
end
