"""
	outis::Vector{IS} = PCASMCreateSubdomains(petsclib::PetscLibType, A::AbstractPetscMat, n::PetscInt) 
Creates the index sets for the overlapping Schwarz
preconditioner, `PCASM`,  for any problem on a general grid.

Collective

Input Parameters:
- `A` - The global matrix operator
- `n` - the number of local blocks

Output Parameter:
- `outis` - the array of index sets defining the subdomains

Level: advanced

See also: `PCASM`, `PCASMSetLocalSubdomains()`, `PCASMDestroySubdomains()`

# External Links
$(_doc_external("PC/PCASMCreateSubdomains"))
"""
function PCASMCreateSubdomains(petsclib::PetscLibType, A::AbstractPetscMat, n::Integer)
    throw(MethodError(PCASMCreateSubdomains, (petsclib, A, n)))
end

@for_petsc function PCASMCreateSubdomains(petsclib::$UnionPetscLib, A::AbstractPetscMat, n::$PetscInt )
	A.ptr == C_NULL && throw_null_handle(A, "PCASMCreateSubdomains", "A")
	outis_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCASMCreateSubdomains, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscInt, Ptr{Ptr{CIS}}),
               A, n, outis_,
              )

	outis = outis_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, outis_[], n; own = false)]
	outis_[] == C_NULL || PetscFree(petsclib, outis_[])

	return outis
end 

"""
	Nsub::PetscInt,is::Vector{IS},is_local::Vector{IS} = PCASMCreateSubdomains2D(petsclib::PetscLibType, m::PetscInt, n::PetscInt, M_M::PetscInt, M_N::PetscInt, dof::PetscInt, overlap::PetscInt) 
Creates the index sets for the overlapping Schwarz
preconditioner, `PCASM`, for a two-dimensional problem on a regular grid.

Not Collective

Input Parameters:
- `m`       - the number of mesh points in the x direction
- `n`       - the number of mesh points in the y direction
- `M`       - the number of subdomains in the x direction
- `N`       - the number of subdomains in the y direction
- `dof`     - degrees of freedom per node
- `overlap` - overlap in mesh lines

Output Parameters:
- `Nsub`     - the number of subdomains created
- `is`       - array of index sets defining overlapping (if overlap > 0) subdomains
- `is_local` - array of index sets defining non-overlapping subdomains

Level: advanced

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetLocalSubdomains()`, `PCASMGetSubKSP()`,
`PCASMSetOverlap()`

# External Links
$(_doc_external("PC/PCASMCreateSubdomains2D"))
"""
function PCASMCreateSubdomains2D(petsclib::PetscLibType, m::Integer, n::Integer, M_M::Integer, M_N::Integer, dof::Integer, overlap::Integer)
    throw(MethodError(PCASMCreateSubdomains2D, (petsclib, m, n, M_M, M_N, dof, overlap)))
end

@for_petsc function PCASMCreateSubdomains2D(petsclib::$UnionPetscLib, m::$PetscInt, n::$PetscInt, M_M::$PetscInt, M_N::$PetscInt, dof::$PetscInt, overlap::$PetscInt )
	Nsub_ = Ref{$PetscInt}()
	is_ = Ref{Ptr{CIS}}()
	is_local_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCASMCreateSubdomains2D, $petsc_library),
               PetscErrorCode,
               ($PetscInt, $PetscInt, $PetscInt, $PetscInt, $PetscInt, $PetscInt, Ptr{$PetscInt}, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
               m, n, M_M, M_N, dof, overlap, Nsub_, is_, is_local_,
              )

	Nsub = Nsub_[]
	is = is_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, is_[], Nsub; own = false)]
	is_[] == C_NULL || PetscFree(petsclib, is_[])
	is_local = is_local_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, is_local_[], Nsub; own = false)]
	is_local_[] == C_NULL || PetscFree(petsclib, is_local_[])

	return Nsub,is,is_local
end 

# override for PCASMDestroySubdomains; C signature: PCASMDestroySubdomains(PetscInt n, IS* is[], IS* is_local[])
"""
	PCASMDestroySubdomains(petsclib::PetscLibType, n::PetscInt, is::Union{Ptr, AbstractVector{<:AbstractIS}}, is_local = nothing)
Destroys the index sets created with
`PCASMCreateSubdomains()`. Should be called after setting subdomains with `PCASMSetLocalSubdomains()`.

Collective

Input Parameters:
- `n`        - the number of index sets
- `is`       - the vector of index sets, or the raw pointer to a PETSc array of them
- `is_local` - the vector of local index sets, or the raw pointer to a PETSc array of them, can be `nothing`

With vectors, each index set is destroyed and left with a null pointer: the creators have already freed PETSc's array.
With pointers, PETSc destroys the index sets and frees both arrays.

Level: advanced

See also: `PCASM`, `PCASMCreateSubdomains()`, `PCASMSetLocalSubdomains()`

# External Links
$(_doc_external("PC/PCASMDestroySubdomains"))
"""
function PCASMDestroySubdomains(petsclib::PetscLibType, n::Integer, is::Union{Ptr, AbstractVector{<:AbstractIS}}, is_local = nothing) end

@for_petsc function PCASMDestroySubdomains(petsclib::$UnionPetscLib, n::$PetscInt, is::Union{Ptr, AbstractVector{<:AbstractIS}}, is_local = nothing)
	if is isa AbstractVector
		is_local isa Union{Nothing, AbstractVector{<:AbstractIS}} ||
			throw(ArgumentError("is is a vector, so is_local must be a vector or nothing"))
		destroy_index_sets(petsclib, n, is)
		is_local === nothing || isempty(is_local) || destroy_index_sets(petsclib, n, is_local)
		return nothing
	end
	is_local isa Union{Nothing, Ptr} || throw(ArgumentError("is is a pointer, so is_local must be a pointer or nothing"))
	is_ = Ref{Ptr{CIS}}(is)
	is_local_ = Ref{Ptr{CIS}}(is_local === nothing ? C_NULL : is_local)

	@chk ccall(
		(:PCASMDestroySubdomains, $petsc_library),
		PetscErrorCode,
		($PetscInt, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
		n, is_, is_local_,
	)

	return nothing
end
"""
	flg::PetscBool = PCASMGetDMSubdomains(petsclib::PetscLibType, pc::AbstractPC) 
Returns flag indicating whether to use `DMCreateDomainDecomposition()` to define the subdomains, whenever possible.

Not Collective

Input Parameter:
- `pc` - the preconditioner

Output Parameter:
- `flg` - boolean indicating whether to use subdomains defined by the `DM`

Level: intermediate

See also: `PCASM`, `PCASMSetDMSubdomains()`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`,
`PCASMCreateSubdomains2D()`, `PCASMSetLocalSubdomains()`, `PCASMGetLocalSubdomains()`

# External Links
$(_doc_external("PC/PCASMGetDMSubdomains"))
"""
function PCASMGetDMSubdomains(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetDMSubdomains, (petsclib, pc)))
end

@for_petsc function PCASMGetDMSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetDMSubdomains", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCASMGetDMSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	n::PetscInt,is::Vector{IS},is_local::Vector{IS} = PCASMGetLocalSubdomains(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local subdomains (for this processor
only) for the additive Schwarz preconditioner, `PCASM`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`        - if requested, the number of subdomains for this processor (default value = 1)
- `is`       - if requested, the index sets that define the subdomains for this processor
- `is_local` - if requested, the index sets that define the local part of the subdomains for this processor (can be `NULL`)

Level: advanced

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCASMSetLocalSubdomains()`, `PCASMGetLocalSubmatrices()`

# External Links
$(_doc_external("PC/PCASMGetLocalSubdomains"))
"""
function PCASMGetLocalSubdomains(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetLocalSubdomains, (petsclib, pc)))
end

@for_petsc function PCASMGetLocalSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetLocalSubdomains", "pc")
	n_ = Ref{$PetscInt}()
	is_ = Ref{Ptr{CIS}}()
	is_local_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCASMGetLocalSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
               pc, n_, is_, is_local_,
              )

	n = n_[]
	is = is_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib; own = false) for p in unsafe_wrap(Array, is_[], n; own = false)]
	is_local = is_local_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib; own = false) for p in unsafe_wrap(Array, is_local_[], n; own = false)]

	return n,is,is_local
end 

"""
	n::PetscInt,mat::Vector{PetscMat} = PCASMGetLocalSubmatrices(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local submatrices (for this processor
only) for the additive Schwarz preconditioner, `PCASM`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`   - if requested, the number of matrices for this processor (default value = 1)
- `mat` - if requested, the matrices

Level: advanced

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCASMSetLocalSubdomains()`, `PCASMGetLocalSubdomains()`, `PCSetModifySubMatrices()`

# External Links
$(_doc_external("PC/PCASMGetLocalSubmatrices"))
"""
function PCASMGetLocalSubmatrices(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetLocalSubmatrices, (petsclib, pc)))
end

@for_petsc function PCASMGetLocalSubmatrices(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetLocalSubmatrices", "pc")
	n_ = Ref{$PetscInt}()
	mat_ = Ref{Ptr{CMat}}()

    @chk ccall(
               (:PCASMGetLocalSubmatrices, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CMat}}),
               pc, n_, mat_,
              )

	n = n_[]
	mat = mat_[] == C_NULL ? PetscMat{$PetscLib, $PetscScalar}[] : [PetscMat(p, petsclib; own = false) for p in unsafe_wrap(Array, mat_[], n; own = false)]

	return n,mat
end 

"""
	type::PCCompositeType = PCASMGetLocalType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type of composition used for local problems in the additive Schwarz method, `PCASM`.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - type of composition, one of
``
PC_COMPOSITE_ADDITIVE       - local additive combination
PC_COMPOSITE_MULTIPLICATIVE - local multiplicative combination
``

Options Database Key:
- `-pc_asm_local_type [additive,multiplicative]` - Sets local solver composition type

Level: intermediate

See also: `PCASM`, `PCASMSetType()`, `PCASMGetType()`, `PCASMSetLocalType()`, `PCASMType`, `PCCompositeType`

# External Links
$(_doc_external("PC/PCASMGetLocalType"))
"""
function PCASMGetLocalType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetLocalType, (petsclib, pc)))
end

@for_petsc function PCASMGetLocalType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetLocalType", "pc")
	type_ = Ref{PCCompositeType}()

    @chk ccall(
               (:PCASMGetLocalType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCCompositeType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	n_local::PetscInt,first_local::PetscInt,ksp::Vector{KSP} = PCASMGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local `KSP` contexts for all blocks on
this processor.

Collective iff first_local is requested

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n_local`     - the number of blocks on this processor or `NULL`
- `first_local` - the global number of the first block on this processor or `NULL`, all processors must request or all must pass `NULL`
- `ksp`         - the array of `KSP` contexts

Level: advanced

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`,
`PCASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCASMGetSubKSP"))
"""
function PCASMGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCASMGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetSubKSP", "pc")
	n_local_ = Ref{$PetscInt}()
	first_local_ = Ref{$PetscInt}()
	ksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCASMGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, n_local_, first_local_, ksp_,
              )

	n_local = n_local_[]
	first_local = first_local_[]
	ksp = ksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, ksp_[], n_local; own = false)]

	return n_local,first_local,ksp
end 

"""
	sub_mat_type::String = PCASMGetSubMatType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the matrix type used for `PCASM` subsolves, as a string.

Not Collective

Input Parameter:
- `pc` - the `PC`

Output Parameter:
- `sub_mat_type` - name of matrix type

Level: advanced

See also: `PCASM`, `PCASMSetSubMatType()`, `PCSetType()`, `VecSetType()`, `MatType`, `Mat`

# External Links
$(_doc_external("PC/PCASMGetSubMatType"))
"""
function PCASMGetSubMatType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetSubMatType, (petsclib, pc)))
end

@for_petsc function PCASMGetSubMatType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetSubMatType", "pc")
	sub_mat_type_ = Ref{MatType}()

    @chk ccall(
               (:PCASMGetSubMatType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatType}),
               pc, sub_mat_type_,
              )

	sub_mat_type = sub_mat_type_[] == C_NULL ? "" : unsafe_string(sub_mat_type_[])

	return sub_mat_type
end 

"""
	type::PCASMType = PCASMGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type of restriction and interpolation used
for local problems in the additive Schwarz method, `PCASM`.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - variant of `PCASM`, one of
``
PC_ASM_BASIC       - full interpolation and restriction
PC_ASM_RESTRICT    - full restriction, local processor interpolation
PC_ASM_INTERPOLATE - full interpolation, local processor restriction
PC_ASM_NONE        - local processor restriction and interpolation
``

Options Database Key:
- `-pc_asm_type [basic,restrict,interpolate,none]` - Sets `PCASM` type

Level: intermediate

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMGetSubKSP()`, `PCGASM`,
`PCASMCreateSubdomains2D()`, `PCASMType`, `PCASMSetType()`, `PCASMSetLocalType()`, `PCASMGetLocalType()`

# External Links
$(_doc_external("PC/PCASMGetType"))
"""
function PCASMGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCASMGetType, (petsclib, pc)))
end

@for_petsc function PCASMGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMGetType", "pc")
	type_ = Ref{PCASMType}()

    @chk ccall(
               (:PCASMGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCASMType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	PCASMSetDMSubdomains(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Indicates whether to use `DMCreateDomainDecomposition()` to define the subdomains, whenever possible.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner
- `flg` - boolean indicating whether to use subdomains defined by the `DM`

Options Database Key:
- `-pc_asm_dm_subdomains (true|false)` - use subdomains defined by the `DM` with `DMCreateDomainDecomposition()`

Level: intermediate

See also: `PCASM`, `PCASMGetDMSubdomains()`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`,
`PCASMCreateSubdomains2D()`, `PCASMSetLocalSubdomains()`, `PCASMGetLocalSubdomains()`

# External Links
$(_doc_external("PC/PCASMSetDMSubdomains"))
"""
function PCASMSetDMSubdomains(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCASMSetDMSubdomains, (petsclib, pc, flg)))
end

@for_petsc function PCASMSetDMSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetDMSubdomains", "pc")

    @chk ccall(
               (:PCASMSetDMSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCASMSetLocalSubdomains(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS}) 
Sets the local subdomains (for this processor only) for the additive Schwarz preconditioner `PCASM`.

Collective

Input Parameters:
- `pc`       - the preconditioner context
- `n`        - the number of subdomains for this processor (default value = 1)
- `is`       - the index set that defines the subdomains for this processor (or `NULL` for PETSc to determine subdomains)
the values of the `is` array are copied so you can free the array (not the `IS` in the array) after this call
- `is_local` - the index sets that define the local part of the subdomains for this processor, not used unless `PCASMType` is `PC_ASM_RESTRICT`
(or `NULL` to not provide these). The values of the `is_local` array are copied so you can free the array
(not the `IS` in the array) after this call

Options Database Key:
- `-pc_asm_local_blocks blks` - Sets number of local blocks

Level: advanced

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetOverlap()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCASMGetLocalSubdomains()`, `PCASMType`, `PCASMSetType()`, `PCGASM`

# External Links
$(_doc_external("PC/PCASMSetLocalSubdomains"))
"""
function PCASMSetLocalSubdomains(petsclib::PetscLibType, pc::AbstractPC, n::Integer, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS})
    throw(MethodError(PCASMSetLocalSubdomains, (petsclib, pc, n, is, is_local)))
end

@for_petsc function PCASMSetLocalSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetLocalSubdomains", "pc")

    @chk ccall(
               (:PCASMSetLocalSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}, Ptr{CIS}),
               pc, n, is, is_local,
              )


	return nothing
end 

"""
	PCASMSetLocalType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType) 
Sets the type of composition used for local problems in the additive Schwarz method, `PCASM`.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - type of composition, one of
``
PC_COMPOSITE_ADDITIVE       - local additive combination
PC_COMPOSITE_MULTIPLICATIVE - local multiplicative combination
``

Options Database Key:
- `-pc_asm_local_type [additive,multiplicative]` - Sets local solver composition type

Level: intermediate

See also: `PCASM`, `PCASMSetType()`, `PCASMGetType()`, `PCASMGetLocalType()`, `PCASMType`, `PCCompositeType`

# External Links
$(_doc_external("PC/PCASMSetLocalType"))
"""
function PCASMSetLocalType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType)
    throw(MethodError(PCASMSetLocalType, (petsclib, pc, type)))
end

@for_petsc function PCASMSetLocalType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCCompositeType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetLocalType", "pc")

    @chk ccall(
               (:PCASMSetLocalType, $petsc_library),
               PetscErrorCode,
               (CPC, PCCompositeType),
               pc, type,
              )


	return nothing
end 

"""
	PCASMSetOverlap(petsclib::PetscLibType, pc::AbstractPC, ovl::PetscInt) 
Sets the overlap between a pair of subdomains for the
additive Schwarz preconditioner, `PCASM`.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `ovl` - the amount of overlap between subdomains (ovl >= 0, default value = 1)

Options Database Key:
- `-pc_asm_overlap ovl` - Sets overlap

Level: intermediate

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMSetLocalSubdomains()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCASMGetLocalSubdomains()`, `MatIncreaseOverlap()`, `PCGASM`

# External Links
$(_doc_external("PC/PCASMSetOverlap"))
"""
function PCASMSetOverlap(petsclib::PetscLibType, pc::AbstractPC, ovl::Integer)
    throw(MethodError(PCASMSetOverlap, (petsclib, pc, ovl)))
end

@for_petsc function PCASMSetOverlap(petsclib::$UnionPetscLib, pc::AbstractPC, ovl::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetOverlap", "pc")

    @chk ccall(
               (:PCASMSetOverlap, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, ovl,
              )


	return nothing
end 

"""
	PCASMSetSortIndices(petsclib::PetscLibType, pc::AbstractPC, doSort::PetscBool) 
Determines whether subdomain indices are sorted.

Logically Collective

Input Parameters:
- `pc`     - the preconditioner context
- `doSort` - sort the subdomain indices

Level: intermediate

See also: `PCASM`, `PCASMSetLocalSubdomains()`, `PCASMSetTotalSubdomains()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCASMSetSortIndices"))
"""
function PCASMSetSortIndices(petsclib::PetscLibType, pc::AbstractPC, doSort::PetscBool)
    throw(MethodError(PCASMSetSortIndices, (petsclib, pc, doSort)))
end

@for_petsc function PCASMSetSortIndices(petsclib::$UnionPetscLib, pc::AbstractPC, doSort::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetSortIndices", "pc")

    @chk ccall(
               (:PCASMSetSortIndices, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, doSort,
              )


	return nothing
end 

"""
	PCASMSetSubMatType(petsclib::PetscLibType, pc::AbstractPC, sub_mat_type::String) 
Set the type of matrix used for `PCASM` subsolves

Collective

Input Parameters:
- `pc`           - the `PC` object
- `sub_mat_type` - the `MatType`

Options Database Key:
- `-pc_asm_sub_mat_type sub_mat_type` - Sets the matrix type used for subsolves, for example, seqaijviennacl.
If you specify a base name like aijviennacl, the corresponding sequential type is assumed.

See also: `PCASM`, `PCASMGetSubMatType()`, `PCSetType()`, `VecSetType()`, `MatType`, `Mat`

# External Links
$(_doc_external("PC/PCASMSetSubMatType"))
"""
function PCASMSetSubMatType(petsclib::PetscLibType, pc::AbstractPC, sub_mat_type::String)
    throw(MethodError(PCASMSetSubMatType, (petsclib, pc, sub_mat_type)))
end

@for_petsc function PCASMSetSubMatType(petsclib::$UnionPetscLib, pc::AbstractPC, sub_mat_type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetSubMatType", "pc")

    @chk ccall(
               (:PCASMSetSubMatType, $petsc_library),
               PetscErrorCode,
               (CPC, MatType),
               pc, sub_mat_type,
              )


	return nothing
end 

"""
	PCASMSetTotalSubdomains(petsclib::PetscLibType, pc::AbstractPC, N::PetscInt, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS}) 
Sets the subdomains for all processors for the
additive Schwarz preconditioner, `PCASM`.

Collective, all MPI ranks must pass in the same array of `IS`

Input Parameters:
- `pc`       - the preconditioner context
- `N`        - the number of subdomains for all processors
- `is`       - the index sets that define the subdomains for all processors (or `NULL` to ask PETSc to determine the subdomains)
the values of the `is` array are copied so you can free the array (not the `IS` in the array) after this call
- `is_local` - the index sets that define the local part of the subdomains for this processor (or `NULL` to not provide this information)
The values of the `is_local` array are copied so you can free the array (not the `IS` in the array) after this call

Options Database Key:
- `-pc_asm_blocks blks` - Sets total blocks

Level: advanced

See also: `PCASM`, `PCASMSetLocalSubdomains()`, `PCASMSetOverlap()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCGASM`

# External Links
$(_doc_external("PC/PCASMSetTotalSubdomains"))
"""
function PCASMSetTotalSubdomains(petsclib::PetscLibType, pc::AbstractPC, N::Integer, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS})
    throw(MethodError(PCASMSetTotalSubdomains, (petsclib, pc, N, is, is_local)))
end

@for_petsc function PCASMSetTotalSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, N::$PetscInt, is::Vector{<:AbstractIS}, is_local::Vector{<:AbstractIS} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetTotalSubdomains", "pc")

    @chk ccall(
               (:PCASMSetTotalSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}, Ptr{CIS}),
               pc, N, is, is_local,
              )


	return nothing
end 

"""
	PCASMSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCASMType) 
Sets the type of restriction and interpolation used
for local problems in the additive Schwarz method, `PCASM`.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - variant of `PCASM`, one of
``
PC_ASM_BASIC       - full interpolation and restriction
PC_ASM_RESTRICT    - full restriction, local processor interpolation (default)
PC_ASM_INTERPOLATE - full interpolation, local processor restriction
PC_ASM_NONE        - local processor restriction and interpolation
``

Options Database Key:
- `-pc_asm_type [basic,restrict,interpolate,none]` - Sets `PCASMType`

Level: intermediate

See also: `PCASM`, `PCASMSetTotalSubdomains()`, `PCASMGetSubKSP()`,
`PCASMCreateSubdomains2D()`, `PCASMType`, `PCASMSetLocalType()`, `PCASMGetLocalType()`, `PCGASM`

# External Links
$(_doc_external("PC/PCASMSetType"))
"""
function PCASMSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCASMType)
    throw(MethodError(PCASMSetType, (petsclib, pc, type)))
end

@for_petsc function PCASMSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCASMType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCASMSetType", "pc")

    @chk ccall(
               (:PCASMSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCASMType),
               pc, type,
              )


	return nothing
end 

"""
	PCAppendOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC, prefix::String) 
Appends to the prefix used for searching for all
`PC` options in the database.

Logically Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `prefix` - the prefix string to prepend to all `PC` option requests

Level: advanced

See also: `PC`, `PCSetFromOptions()`, `PCSetOptionsPrefix()`, `PCGetOptionsPrefix()`

# External Links
$(_doc_external("PC/PCAppendOptionsPrefix"))
"""
function PCAppendOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC, prefix::String)
    throw(MethodError(PCAppendOptionsPrefix, (petsclib, pc, prefix)))
end

@for_petsc function PCAppendOptionsPrefix(petsclib::$UnionPetscLib, pc::AbstractPC, prefix::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCAppendOptionsPrefix", "pc")

    @chk ccall(
               (:PCAppendOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, prefix,
              )


	return nothing
end 

"""
	PCApply(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec) 
Applies the preconditioner to a vector.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `x`  - input vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApplyTranspose()`, `PCApplyBAorAB()`

# External Links
$(_doc_external("PC/PCApply"))
"""
function PCApply(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec)
    throw(MethodError(PCApply, (petsclib, pc, x, y)))
end

@for_petsc function PCApply(petsclib::$UnionPetscLib, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApply", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApply", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApply", "y")

    @chk ccall(
               (:PCApply, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, x, y,
              )


	return nothing
end 

"""
	PCApplyBAorAB(petsclib::PetscLibType, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec) 
Applies the preconditioner and operator to a vector. y = B*A*x  or  y = A*B*x.

Collective

Input Parameters:
- `pc`   - the `PC` preconditioner context
- `side` - indicates the preconditioner side, one of `PC_LEFT`, `PC_RIGHT`, or `PC_SYMMETRIC`
- `x`    - input vector
- `work` - work vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApply()`, `PCApplyTranspose()`, `PCApplyBAorABTranspose()`

# External Links
$(_doc_external("PC/PCApplyBAorAB"))
"""
function PCApplyBAorAB(petsclib::PetscLibType, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec)
    throw(MethodError(PCApplyBAorAB, (petsclib, pc, side, x, y, work)))
end

@for_petsc function PCApplyBAorAB(petsclib::$UnionPetscLib, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyBAorAB", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApplyBAorAB", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplyBAorAB", "y")
	work.ptr == C_NULL && throw_null_handle(work, "PCApplyBAorAB", "work")

    @chk ccall(
               (:PCApplyBAorAB, $petsc_library),
               PetscErrorCode,
               (CPC, PCSide, CVec, CVec, CVec),
               pc, side, x, y, work,
              )


	return nothing
end 

"""
	PCApplyBAorABTranspose(petsclib::PetscLibType, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec) 
Applies the transpose of the preconditioner
and operator to a vector. That is, applies B^T * A^T with left preconditioning,
NOT (B*A)^T = A^T*B^T.

Collective

Input Parameters:
- `pc`   - the `PC` preconditioner context
- `side` - indicates the preconditioner side, one of `PC_LEFT`, `PC_RIGHT`, or `PC_SYMMETRIC`
- `x`    - input vector
- `work` - work vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApply()`, `PCApplyTranspose()`, `PCApplyBAorAB()`

# External Links
$(_doc_external("PC/PCApplyBAorABTranspose"))
"""
function PCApplyBAorABTranspose(petsclib::PetscLibType, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec)
    throw(MethodError(PCApplyBAorABTranspose, (petsclib, pc, side, x, y, work)))
end

@for_petsc function PCApplyBAorABTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, side::PCSide, x::AbstractPetscVec, y::AbstractPetscVec, work::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyBAorABTranspose", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApplyBAorABTranspose", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplyBAorABTranspose", "y")
	work.ptr == C_NULL && throw_null_handle(work, "PCApplyBAorABTranspose", "work")

    @chk ccall(
               (:PCApplyBAorABTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, PCSide, CVec, CVec, CVec),
               pc, side, x, y, work,
              )


	return nothing
end 

"""
	outits::PetscInt,reason::PCRiCchardsonConvergedReason = PCApplyRichardson(petsclib::PetscLibType, pc::AbstractPC, b::AbstractPetscVec, y::AbstractPetscVec, w::AbstractPetscVec, rtol::PetscReal, abstol::PetscReal, dtol::PetscReal, its::PetscInt, guesszero::PetscBool) 
Applies several steps of Richardson iteration with
the particular preconditioner. This routine is usually used by the
Krylov solvers and not the application code directly.

Collective

Input Parameters:
- `pc`        - the `PC` preconditioner context
- `b`         - the right-hand side
- `w`         - one work vector
- `rtol`      - relative decrease in residual norm convergence criteria
- `abstol`    - absolute residual norm convergence criteria
- `dtol`      - divergence residual norm increase criteria
- `its`       - the number of iterations to apply.
- `guesszero` - if the input x contains nonzero initial guess

Output Parameters:
- `outits` - number of iterations actually used (for SOR this always equals its)
- `reason` - the reason the apply terminated
- `y`      - the solution (also contains initial guess if guesszero is `PETSC_FALSE`

Level: developer

See also: `PC`, `PCApplyRichardsonExists()`

# External Links
$(_doc_external("PC/PCApplyRichardson"))
"""
function PCApplyRichardson(petsclib::PetscLibType, pc::AbstractPC, b::AbstractPetscVec, y::AbstractPetscVec, w::AbstractPetscVec, rtol::Real, abstol::Real, dtol::Real, its::Integer, guesszero::PetscBool)
    throw(MethodError(PCApplyRichardson, (petsclib, pc, b, y, w, rtol, abstol, dtol, its, guesszero)))
end

@for_petsc function PCApplyRichardson(petsclib::$UnionPetscLib, pc::AbstractPC, b::AbstractPetscVec, y::AbstractPetscVec, w::AbstractPetscVec, rtol::$PetscReal, abstol::$PetscReal, dtol::$PetscReal, its::$PetscInt, guesszero::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyRichardson", "pc")
	b.ptr == C_NULL && throw_null_handle(b, "PCApplyRichardson", "b")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplyRichardson", "y")
	w.ptr == C_NULL && throw_null_handle(w, "PCApplyRichardson", "w")
	outits_ = Ref{$PetscInt}()
	reason_ = Ref{PCRiCchardsonConvergedReason}()

    @chk ccall(
               (:PCApplyRichardson, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec, CVec, $PetscReal, $PetscReal, $PetscReal, $PetscInt, PetscBool, Ptr{$PetscInt}, Ptr{PCRiCchardsonConvergedReason}),
               pc, b, y, w, rtol, abstol, dtol, its, guesszero, outits_, reason_,
              )

	outits = outits_[]
	reason = reason_[]

	return outits,reason
end 

"""
	exists::PetscBool = PCApplyRichardsonExists(petsclib::PetscLibType, pc::AbstractPC) 
Determines whether a particular preconditioner has a
built-in fast application of Richardson's method.

Not Collective

Input Parameter:
- `pc` - the preconditioner

Output Parameter:
- `exists` - `PETSC_TRUE` or `PETSC_FALSE`

Level: developer

See also: `PC`, `KSPRICHARDSON`, `PCApplyRichardson()`

# External Links
$(_doc_external("PC/PCApplyRichardsonExists"))
"""
function PCApplyRichardsonExists(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCApplyRichardsonExists, (petsclib, pc)))
end

@for_petsc function PCApplyRichardsonExists(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyRichardsonExists", "pc")
	exists_ = Ref{PetscBool}()

    @chk ccall(
               (:PCApplyRichardsonExists, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, exists_,
              )

	exists = exists_[]

	return exists
end 

"""
	PCApplySymmetricLeft(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec) 
Applies the left part of a symmetric preconditioner to a vector.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `x`  - input vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApply()`, `PCApplySymmetricRight()`

# External Links
$(_doc_external("PC/PCApplySymmetricLeft"))
"""
function PCApplySymmetricLeft(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec)
    throw(MethodError(PCApplySymmetricLeft, (petsclib, pc, x, y)))
end

@for_petsc function PCApplySymmetricLeft(petsclib::$UnionPetscLib, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplySymmetricLeft", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApplySymmetricLeft", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplySymmetricLeft", "y")

    @chk ccall(
               (:PCApplySymmetricLeft, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, x, y,
              )


	return nothing
end 

"""
	PCApplySymmetricRight(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec) 
Applies the right part of a symmetric preconditioner to a vector.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `x`  - input vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApply()`, `PCApplySymmetricLeft()`

# External Links
$(_doc_external("PC/PCApplySymmetricRight"))
"""
function PCApplySymmetricRight(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec)
    throw(MethodError(PCApplySymmetricRight, (petsclib, pc, x, y)))
end

@for_petsc function PCApplySymmetricRight(petsclib::$UnionPetscLib, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplySymmetricRight", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApplySymmetricRight", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplySymmetricRight", "y")

    @chk ccall(
               (:PCApplySymmetricRight, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, x, y,
              )


	return nothing
end 

"""
	PCApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec) 
Applies the transpose of preconditioner to a vector.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `x`  - input vector

Output Parameter:
- `y` - output vector

Level: developer

See also: `PC`, `PCApply()`, `PCApplyBAorAB()`, `PCApplyBAorABTranspose()`, `PCApplyTransposeExists()`

# External Links
$(_doc_external("PC/PCApplyTranspose"))
"""
function PCApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec)
    throw(MethodError(PCApplyTranspose, (petsclib, pc, x, y)))
end

@for_petsc function PCApplyTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, x::AbstractPetscVec, y::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyTranspose", "pc")
	x.ptr == C_NULL && throw_null_handle(x, "PCApplyTranspose", "x")
	y.ptr == C_NULL && throw_null_handle(y, "PCApplyTranspose", "y")

    @chk ccall(
               (:PCApplyTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, x, y,
              )


	return nothing
end 

"""
	flg::PetscBool = PCApplyTransposeExists(petsclib::PetscLibType, pc::AbstractPC) 
Test whether the preconditioner has a transpose apply operation

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `flg` - `PETSC_TRUE` if a transpose operation is defined

Level: developer

See also: `PC`, `PCApplyTranspose()`

# External Links
$(_doc_external("PC/PCApplyTransposeExists"))
"""
function PCApplyTransposeExists(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCApplyTransposeExists, (petsclib, pc)))
end

@for_petsc function PCApplyTransposeExists(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCApplyTransposeExists", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCApplyTransposeExists, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	fetidp_mat::PetscMat,fetidp_pc::PC = PCBDDCCreateFETIDPOperators(petsclib::PetscLibType, pc::AbstractPC, fully_redundant::PetscBool, prefix::String) 
Create FETI-DP operators

Collective

Input Parameters:
- `pc`              - the `PCBDDC` preconditioning context (setup should have been called before)
- `fully_redundant` - true for a fully redundant set of Lagrange multipliers
- `prefix`          - optional options database prefix for the objects to be created (can be `NULL`)

Output Parameters:
- `fetidp_mat` - shell FETI-DP matrix object
- `fetidp_pc`  - shell Dirichlet preconditioner for FETI-DP matrix

Level: developer

See also: `KSPFETIDP`, `PCBDDC`, `PCBDDCMatFETIDPGetRHS()`, `PCBDDCMatFETIDPGetSolution()`

# External Links
$(_doc_external("PC/PCBDDCCreateFETIDPOperators"))
"""
function PCBDDCCreateFETIDPOperators(petsclib::PetscLibType, pc::AbstractPC, fully_redundant::PetscBool, prefix::String)
    throw(MethodError(PCBDDCCreateFETIDPOperators, (petsclib, pc, fully_redundant, prefix)))
end

@for_petsc function PCBDDCCreateFETIDPOperators(petsclib::$UnionPetscLib, pc::AbstractPC, fully_redundant::PetscBool, prefix::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCCreateFETIDPOperators", "pc")
	fetidp_mat_ = Ref{CMat}()
	fetidp_pc_ = Ref{CPC}()

    @chk ccall(
               (:PCBDDCCreateFETIDPOperators, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool, Ptr{Cchar}, Ptr{CMat}, Ptr{CPC}),
               pc, fully_redundant, prefix, fetidp_mat_, fetidp_pc_,
              )

	fetidp_mat = PetscMat(fetidp_mat_[], petsclib)
	fetidp_pc = PC(fetidp_pc_[], petsclib)

	return fetidp_mat,fetidp_pc
end 

"""
	PCBDDCFinalizePackage(petsclib::PetscLibType) 
This function frees everything from the `PCBDDC` package. It is
called from `PetscFinalize()` automatically.

Level: developer

See also: `PetscFinalize()`, `PCBDDCInitializePackage()`

# External Links
$(_doc_external("PC/PCBDDCFinalizePackage"))
"""
function PCBDDCFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(PCBDDCFinalizePackage, (petsclib, )))
end

@for_petsc function PCBDDCFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCBDDCFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	DirichletBoundaries::IS = PCBDDCGetDirichletBoundaries(petsclib::PetscLibType, pc::AbstractPC) 
Get parallel `IS` for Dirichlet boundaries

Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `DirichletBoundaries` - index set defining the Dirichlet boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetDirichletBoundaries()`

# External Links
$(_doc_external("PC/PCBDDCGetDirichletBoundaries"))
"""
function PCBDDCGetDirichletBoundaries(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetDirichletBoundaries, (petsclib, pc)))
end

@for_petsc function PCBDDCGetDirichletBoundaries(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetDirichletBoundaries", "pc")
	DirichletBoundaries_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetDirichletBoundaries, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, DirichletBoundaries_,
              )

	DirichletBoundaries = IS(DirichletBoundaries_[], petsclib; own = false)

	return DirichletBoundaries
end 

"""
	DirichletBoundaries::IS = PCBDDCGetDirichletBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC) 
Get parallel `IS` for Dirichlet boundaries (in local ordering)

Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `DirichletBoundaries` - index set defining the subdomain part of Dirichlet boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCGetDirichletBoundaries()`, `PCBDDCSetDirichletBoundaries()`

# External Links
$(_doc_external("PC/PCBDDCGetDirichletBoundariesLocal"))
"""
function PCBDDCGetDirichletBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetDirichletBoundariesLocal, (petsclib, pc)))
end

@for_petsc function PCBDDCGetDirichletBoundariesLocal(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetDirichletBoundariesLocal", "pc")
	DirichletBoundaries_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetDirichletBoundariesLocal, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, DirichletBoundaries_,
              )

	DirichletBoundaries = IS(DirichletBoundaries_[], petsclib; own = false)

	return DirichletBoundaries
end 

"""
	NeumannBoundaries::IS = PCBDDCGetNeumannBoundaries(petsclib::PetscLibType, pc::AbstractPC) 
Get parallel `IS` for Neumann boundaries

Not Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `NeumannBoundaries` - index set defining the Neumann boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetNeumannBoundaries()`, `PCBDDCGetDirichletBoundaries()`, `PCBDDCSetDirichletBoundaries()`

# External Links
$(_doc_external("PC/PCBDDCGetNeumannBoundaries"))
"""
function PCBDDCGetNeumannBoundaries(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetNeumannBoundaries, (petsclib, pc)))
end

@for_petsc function PCBDDCGetNeumannBoundaries(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetNeumannBoundaries", "pc")
	NeumannBoundaries_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetNeumannBoundaries, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, NeumannBoundaries_,
              )

	NeumannBoundaries = IS(NeumannBoundaries_[], petsclib; own = false)

	return NeumannBoundaries
end 

"""
	NeumannBoundaries::IS = PCBDDCGetNeumannBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC) 
Get parallel `IS` for Neumann boundaries (in local ordering)

Not Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `NeumannBoundaries` - index set defining the subdomain part of Neumann boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetNeumannBoundaries()`, `PCBDDCSetNeumannBoundariesLocal()`, `PCBDDCGetNeumannBoundaries()`

# External Links
$(_doc_external("PC/PCBDDCGetNeumannBoundariesLocal"))
"""
function PCBDDCGetNeumannBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetNeumannBoundariesLocal, (petsclib, pc)))
end

@for_petsc function PCBDDCGetNeumannBoundariesLocal(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetNeumannBoundariesLocal", "pc")
	NeumannBoundaries_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetNeumannBoundariesLocal, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, NeumannBoundaries_,
              )

	NeumannBoundaries = IS(NeumannBoundaries_[], petsclib; own = false)

	return NeumannBoundaries
end 

"""
	is::IS = PCBDDCGetPrimalVerticesIS(petsclib::PetscLibType, pc::AbstractPC) 
Get user defined primal vertices set with `PCBDDCSetPrimalVerticesIS()`

Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `is` - index set of primal vertices in global numbering (`NULL` if not set)

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetPrimalVerticesIS()`, `PCBDDCSetPrimalVerticesLocalIS()`, `PCBDDCGetPrimalVerticesLocalIS()`

# External Links
$(_doc_external("PC/PCBDDCGetPrimalVerticesIS"))
"""
function PCBDDCGetPrimalVerticesIS(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetPrimalVerticesIS, (petsclib, pc)))
end

@for_petsc function PCBDDCGetPrimalVerticesIS(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetPrimalVerticesIS", "pc")
	is_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetPrimalVerticesIS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, is_,
              )

	is = IS(is_[], petsclib; own = false)

	return is
end 

"""
	is::IS = PCBDDCGetPrimalVerticesLocalIS(petsclib::PetscLibType, pc::AbstractPC) 
Get user defined primal vertices set with `PCBDDCSetPrimalVerticesLocalIS()`

Collective

Input Parameter:
- `pc` - the preconditioning context

Output Parameter:
- `is` - index set of primal vertices in local numbering (`NULL` if not set)

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetPrimalVerticesIS()`, `PCBDDCGetPrimalVerticesIS()`, `PCBDDCSetPrimalVerticesLocalIS()`

# External Links
$(_doc_external("PC/PCBDDCGetPrimalVerticesLocalIS"))
"""
function PCBDDCGetPrimalVerticesLocalIS(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBDDCGetPrimalVerticesLocalIS, (petsclib, pc)))
end

@for_petsc function PCBDDCGetPrimalVerticesLocalIS(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCGetPrimalVerticesLocalIS", "pc")
	is_ = Ref{CIS}()

    @chk ccall(
               (:PCBDDCGetPrimalVerticesLocalIS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CIS}),
               pc, is_,
              )

	is = IS(is_[], petsclib; own = false)

	return is
end 

"""
	PCBDDCInitializePackage(petsclib::PetscLibType) 
This function initializes everything in the `PCBDDC` package. It is called
from `PCInitializePackage()`.

Level: developer

See also: `PetscInitialize()`, `PCBDDCFinalizePackage()`

# External Links
$(_doc_external("PC/PCBDDCInitializePackage"))
"""
function PCBDDCInitializePackage(petsclib::PetscLibType)
    throw(MethodError(PCBDDCInitializePackage, (petsclib, )))
end

@for_petsc function PCBDDCInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCBDDCInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCBDDCMatFETIDPGetRHS(petsclib::PetscLibType, fetidp_mat::AbstractPetscMat, standard_rhs::AbstractPetscVec, fetidp_flux_rhs::AbstractPetscVec) 
Compute the right-hand side for a FETI-DP linear system using the physical right-hand side

Collective

Input Parameters:
- `fetidp_mat`   - the FETI-DP matrix object obtained by a call to `PCBDDCCreateFETIDPOperators()`
- `standard_rhs` - the right-hand side of the original linear system

Output Parameter:
- `fetidp_flux_rhs` - the right-hand side for the FETI-DP linear system

Level: developer

See also: `PCBDDC`, `PCBDDCCreateFETIDPOperators()`, `PCBDDCMatFETIDPGetSolution()`

# External Links
$(_doc_external("PC/PCBDDCMatFETIDPGetRHS"))
"""
function PCBDDCMatFETIDPGetRHS(petsclib::PetscLibType, fetidp_mat::AbstractPetscMat, standard_rhs::AbstractPetscVec, fetidp_flux_rhs::AbstractPetscVec)
    throw(MethodError(PCBDDCMatFETIDPGetRHS, (petsclib, fetidp_mat, standard_rhs, fetidp_flux_rhs)))
end

@for_petsc function PCBDDCMatFETIDPGetRHS(petsclib::$UnionPetscLib, fetidp_mat::AbstractPetscMat, standard_rhs::AbstractPetscVec, fetidp_flux_rhs::AbstractPetscVec )
	fetidp_mat.ptr == C_NULL && throw_null_handle(fetidp_mat, "PCBDDCMatFETIDPGetRHS", "fetidp_mat")
	standard_rhs.ptr == C_NULL && throw_null_handle(standard_rhs, "PCBDDCMatFETIDPGetRHS", "standard_rhs")
	fetidp_flux_rhs.ptr == C_NULL && throw_null_handle(fetidp_flux_rhs, "PCBDDCMatFETIDPGetRHS", "fetidp_flux_rhs")

    @chk ccall(
               (:PCBDDCMatFETIDPGetRHS, $petsc_library),
               PetscErrorCode,
               (CMat, CVec, CVec),
               fetidp_mat, standard_rhs, fetidp_flux_rhs,
              )


	return nothing
end 

"""
	PCBDDCMatFETIDPGetSolution(petsclib::PetscLibType, fetidp_mat::AbstractPetscMat, fetidp_flux_sol::AbstractPetscVec, standard_sol::AbstractPetscVec) 
Compute the physical solution using the solution of the FETI-DP linear system

Collective

Input Parameters:
- `fetidp_mat`      - the FETI-DP matrix obtained by a call to `PCBDDCCreateFETIDPOperators()`
- `fetidp_flux_sol` - the solution of the FETI-DP linear system`

Output Parameter:
- `standard_sol` - the solution defined on the physical domain

Level: developer

See also: `PCBDDC`, `PCBDDCCreateFETIDPOperators()`, `PCBDDCMatFETIDPGetRHS()`

# External Links
$(_doc_external("PC/PCBDDCMatFETIDPGetSolution"))
"""
function PCBDDCMatFETIDPGetSolution(petsclib::PetscLibType, fetidp_mat::AbstractPetscMat, fetidp_flux_sol::AbstractPetscVec, standard_sol::AbstractPetscVec)
    throw(MethodError(PCBDDCMatFETIDPGetSolution, (petsclib, fetidp_mat, fetidp_flux_sol, standard_sol)))
end

@for_petsc function PCBDDCMatFETIDPGetSolution(petsclib::$UnionPetscLib, fetidp_mat::AbstractPetscMat, fetidp_flux_sol::AbstractPetscVec, standard_sol::AbstractPetscVec )
	fetidp_mat.ptr == C_NULL && throw_null_handle(fetidp_mat, "PCBDDCMatFETIDPGetSolution", "fetidp_mat")
	fetidp_flux_sol.ptr == C_NULL && throw_null_handle(fetidp_flux_sol, "PCBDDCMatFETIDPGetSolution", "fetidp_flux_sol")
	standard_sol.ptr == C_NULL && throw_null_handle(standard_sol, "PCBDDCMatFETIDPGetSolution", "standard_sol")

    @chk ccall(
               (:PCBDDCMatFETIDPGetSolution, $petsc_library),
               PetscErrorCode,
               (CMat, CVec, CVec),
               fetidp_mat, fetidp_flux_sol, standard_sol,
              )


	return nothing
end 

"""
	PCBDDCSetChangeOfBasisMat(petsclib::PetscLibType, pc::AbstractPC, change::AbstractPetscMat, interior::PetscBool) 
Set user defined change of basis for dofs

Collective

Input Parameters:
- `pc`       - the preconditioning context
- `change`   - the change of basis matrix
- `interior` - whether or not the change of basis modifies interior dofs

Level: intermediate

See also: `PCBDDC`

# External Links
$(_doc_external("PC/PCBDDCSetChangeOfBasisMat"))
"""
function PCBDDCSetChangeOfBasisMat(petsclib::PetscLibType, pc::AbstractPC, change::AbstractPetscMat, interior::PetscBool)
    throw(MethodError(PCBDDCSetChangeOfBasisMat, (petsclib, pc, change, interior)))
end

@for_petsc function PCBDDCSetChangeOfBasisMat(petsclib::$UnionPetscLib, pc::AbstractPC, change::AbstractPetscMat, interior::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetChangeOfBasisMat", "pc")
	change.ptr == C_NULL && throw_null_handle(change, "PCBDDCSetChangeOfBasisMat", "change")

    @chk ccall(
               (:PCBDDCSetChangeOfBasisMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, PetscBool),
               pc, change, interior,
              )


	return nothing
end 

"""
	PCBDDCSetCoarseningRatio(petsclib::PetscLibType, pc::AbstractPC, k::PetscInt) 
Set coarsening ratio used in the multi-level version of `PCBDDC`

Logically Collective

Input Parameters:
- `pc` - the preconditioning context
- `k`  - coarsening ratio (H/h at the coarser level)

Options Database Key:
- `-pc_bddc_coarsening_ratio k` - Set the coarsening ratio used in multi-level coarsening

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetLevels()`

# External Links
$(_doc_external("PC/PCBDDCSetCoarseningRatio"))
"""
function PCBDDCSetCoarseningRatio(petsclib::PetscLibType, pc::AbstractPC, k::Integer)
    throw(MethodError(PCBDDCSetCoarseningRatio, (petsclib, pc, k)))
end

@for_petsc function PCBDDCSetCoarseningRatio(petsclib::$UnionPetscLib, pc::AbstractPC, k::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetCoarseningRatio", "pc")

    @chk ccall(
               (:PCBDDCSetCoarseningRatio, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, k,
              )


	return nothing
end 

"""
	PCBDDCSetDirichletBoundaries(petsclib::PetscLibType, pc::AbstractPC, DirichletBoundaries::AbstractIS) 
Set the `IS` defining Dirichlet boundaries for the global problem.

Collective

Input Parameters:
- `pc`                  - the preconditioning context
- `DirichletBoundaries` - parallel `IS` defining the Dirichlet boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetDirichletBoundariesLocal()`, `MatZeroRows()`, `MatZeroRowsColumns()`

# External Links
$(_doc_external("PC/PCBDDCSetDirichletBoundaries"))
"""
function PCBDDCSetDirichletBoundaries(petsclib::PetscLibType, pc::AbstractPC, DirichletBoundaries::AbstractIS)
    throw(MethodError(PCBDDCSetDirichletBoundaries, (petsclib, pc, DirichletBoundaries)))
end

@for_petsc function PCBDDCSetDirichletBoundaries(petsclib::$UnionPetscLib, pc::AbstractPC, DirichletBoundaries::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDirichletBoundaries", "pc")
	DirichletBoundaries.ptr == C_NULL && throw_null_handle(DirichletBoundaries, "PCBDDCSetDirichletBoundaries", "DirichletBoundaries")

    @chk ccall(
               (:PCBDDCSetDirichletBoundaries, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, DirichletBoundaries,
              )


	return nothing
end 

"""
	PCBDDCSetDirichletBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC, DirichletBoundaries::AbstractIS) 
Set the `IS` defining Dirichlet boundaries for the global problem in local ordering.

Collective

Input Parameters:
- `pc`                  - the preconditioning context
- `DirichletBoundaries` - parallel `IS` defining the Dirichlet boundaries (in local ordering)

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetDirichletBoundaries()`, `MatZeroRows()`, `MatZeroRowsColumns()`

# External Links
$(_doc_external("PC/PCBDDCSetDirichletBoundariesLocal"))
"""
function PCBDDCSetDirichletBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC, DirichletBoundaries::AbstractIS)
    throw(MethodError(PCBDDCSetDirichletBoundariesLocal, (petsclib, pc, DirichletBoundaries)))
end

@for_petsc function PCBDDCSetDirichletBoundariesLocal(petsclib::$UnionPetscLib, pc::AbstractPC, DirichletBoundaries::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDirichletBoundariesLocal", "pc")
	DirichletBoundaries.ptr == C_NULL && throw_null_handle(DirichletBoundaries, "PCBDDCSetDirichletBoundariesLocal", "DirichletBoundaries")

    @chk ccall(
               (:PCBDDCSetDirichletBoundariesLocal, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, DirichletBoundaries,
              )


	return nothing
end 

"""
	PCBDDCSetDiscreteGradient(petsclib::PetscLibType, pc::AbstractPC, G::AbstractPetscMat, order::PetscInt, field::PetscInt, glob::PetscBool, conforming::PetscBool) 
Sets the discrete gradient to be used by the `PCBDDC` preconditioner

Collective

Input Parameters:
- `pc`         - the preconditioning context
- `G`          - the discrete gradient matrix (in `MATAIJ` format)
- `order`      - the order of the Nedelec space (1 for the lowest order)
- `field`      - the field id of the Nedelec dofs (not used if the fields have not been specified)
- `global`     - the type of global ordering for the rows of `G`
- `conforming` - whether the mesh is conforming or not

Level: advanced

See also: `PCBDDC`, `PCBDDCSetDofsSplitting()`, `PCBDDCSetDofsSplittingLocal()`, `MATAIJ`, `PCBDDCSetDivergenceMat()`

# External Links
$(_doc_external("PC/PCBDDCSetDiscreteGradient"))
"""
function PCBDDCSetDiscreteGradient(petsclib::PetscLibType, pc::AbstractPC, G::AbstractPetscMat, order::Integer, field::Integer, glob::PetscBool, conforming::PetscBool)
    throw(MethodError(PCBDDCSetDiscreteGradient, (petsclib, pc, G, order, field, glob, conforming)))
end

@for_petsc function PCBDDCSetDiscreteGradient(petsclib::$UnionPetscLib, pc::AbstractPC, G::AbstractPetscMat, order::$PetscInt, field::$PetscInt, glob::PetscBool, conforming::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDiscreteGradient", "pc")
	G.ptr == C_NULL && throw_null_handle(G, "PCBDDCSetDiscreteGradient", "G")

    @chk ccall(
               (:PCBDDCSetDiscreteGradient, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, $PetscInt, $PetscInt, PetscBool, PetscBool),
               pc, G, order, field, glob, conforming,
              )


	return nothing
end 

"""
	PCBDDCSetDivergenceMat(petsclib::PetscLibType, pc::AbstractPC, divudotp::AbstractPetscMat, trans::PetscBool, vl2l::AbstractIS) 
Sets the linear operator representing \\int_\\Omega \\div {\\bf u} \\cdot p dx for the `PCBDDC` preconditioner

Collective

Input Parameters:
- `pc`       - the preconditioning context
- `divudotp` - the matrix (must be of type `MATIS`)
- `trans`    - if `PETSC_FALSE` (resp. `PETSC_TRUE`), then pressures are in the test (trial) space and velocities are in the trial (test) space.
- `vl2l`     - optional index set describing the local (wrt the local matrix in `divudotp`) to local (wrt the local matrix
in the matrix used to construct the preconditioner) map for the velocities

Level: advanced

See also: `PCBDDC`, `PCBDDCSetDiscreteGradient()`

# External Links
$(_doc_external("PC/PCBDDCSetDivergenceMat"))
"""
function PCBDDCSetDivergenceMat(petsclib::PetscLibType, pc::AbstractPC, divudotp::AbstractPetscMat, trans::PetscBool, vl2l::AbstractIS)
    throw(MethodError(PCBDDCSetDivergenceMat, (petsclib, pc, divudotp, trans, vl2l)))
end

@for_petsc function PCBDDCSetDivergenceMat(petsclib::$UnionPetscLib, pc::AbstractPC, divudotp::AbstractPetscMat, trans::PetscBool, vl2l::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDivergenceMat", "pc")
	divudotp.ptr == C_NULL && throw_null_handle(divudotp, "PCBDDCSetDivergenceMat", "divudotp")

    @chk ccall(
               (:PCBDDCSetDivergenceMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, PetscBool, CIS),
               pc, divudotp, trans, vl2l,
              )


	return nothing
end 

"""
	PCBDDCSetDofsSplitting(petsclib::PetscLibType, pc::AbstractPC, n_is::PetscInt, ISForDofs::Vector{<:AbstractIS}) 
Set the `IS` defining fields of the global matrix

Collective

Input Parameters:
- `pc`        - the preconditioning context
- `n_is`      - number of index sets defining the fields
- `ISForDofs` - array of `IS` describing the fields in global ordering

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetDofsSplittingLocal()`

# External Links
$(_doc_external("PC/PCBDDCSetDofsSplitting"))
"""
function PCBDDCSetDofsSplitting(petsclib::PetscLibType, pc::AbstractPC, n_is::Integer, ISForDofs::Vector{<:AbstractIS})
    throw(MethodError(PCBDDCSetDofsSplitting, (petsclib, pc, n_is, ISForDofs)))
end

@for_petsc function PCBDDCSetDofsSplitting(petsclib::$UnionPetscLib, pc::AbstractPC, n_is::$PetscInt, ISForDofs::Vector{<:AbstractIS} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDofsSplitting", "pc")

    @chk ccall(
               (:PCBDDCSetDofsSplitting, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}),
               pc, n_is, ISForDofs,
              )


	return nothing
end 

"""
	PCBDDCSetDofsSplittingLocal(petsclib::PetscLibType, pc::AbstractPC, n_is::PetscInt, ISForDofs::Vector{<:AbstractIS}) 
Set the `IS` defining fields of the local subdomain matrix

Collective

Input Parameters:
- `pc`        - the preconditioning context
- `n_is`      - number of index sets defining the fields, must be the same on all MPI processes
- `ISForDofs` - array of `IS` describing the fields in local ordering

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetDofsSplitting()`

# External Links
$(_doc_external("PC/PCBDDCSetDofsSplittingLocal"))
"""
function PCBDDCSetDofsSplittingLocal(petsclib::PetscLibType, pc::AbstractPC, n_is::Integer, ISForDofs::Vector{<:AbstractIS})
    throw(MethodError(PCBDDCSetDofsSplittingLocal, (petsclib, pc, n_is, ISForDofs)))
end

@for_petsc function PCBDDCSetDofsSplittingLocal(petsclib::$UnionPetscLib, pc::AbstractPC, n_is::$PetscInt, ISForDofs::Vector{<:AbstractIS} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetDofsSplittingLocal", "pc")

    @chk ccall(
               (:PCBDDCSetDofsSplittingLocal, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}),
               pc, n_is, ISForDofs,
              )


	return nothing
end 

"""
	PCBDDCSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::PetscInt) 
Sets the maximum number of additional levels allowed for multilevel `PCBDDC`

Logically Collective

Input Parameters:
- `pc`     - the preconditioning context
- `levels` - the maximum number of levels

Options Database Key:
- `-pc_bddc_levels levels` - Set maximum number of levels for multilevel

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetCoarseningRatio()`

# External Links
$(_doc_external("PC/PCBDDCSetLevels"))
"""
function PCBDDCSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::Integer)
    throw(MethodError(PCBDDCSetLevels, (petsclib, pc, levels)))
end

@for_petsc function PCBDDCSetLevels(petsclib::$UnionPetscLib, pc::AbstractPC, levels::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetLevels", "pc")

    @chk ccall(
               (:PCBDDCSetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, levels,
              )


	return nothing
end 

"""
	PCBDDCSetLocalAdjacencyGraph(petsclib::PetscLibType, pc::AbstractPC, nvtxs::PetscInt, xadj::Vector{PetscInt}, adjncy::Vector{PetscInt}, copymode::PetscCopyMode) 
Set adjacency structure (CSR graph) of the local degrees of freedom.

Not collective

Input Parameters:
- `pc`       - the preconditioning context.
- `nvtxs`    - number of local vertices of the graph (i.e., the number of local dofs).
- `xadj`     - CSR format row pointers for the connectivity of the dofs
- `adjncy`   - CSR format column pointers for the connectivity of the dofs
- `copymode` - supported modes are `PETSC_COPY_VALUES`, `PETSC_USE_POINTER` or `PETSC_OWN_POINTER`.

Level: intermediate

See also: `PCBDDC`, `PetscCopyMode`

# External Links
$(_doc_external("PC/PCBDDCSetLocalAdjacencyGraph"))
"""
function PCBDDCSetLocalAdjacencyGraph(petsclib::PetscLibType, pc::AbstractPC, nvtxs::Integer, xadj::AbstractVector{<:Number}, adjncy::AbstractVector{<:Number}, copymode::PetscCopyMode)
    throw(MethodError(PCBDDCSetLocalAdjacencyGraph, (petsclib, pc, nvtxs, xadj, adjncy, copymode)))
end

@for_petsc function PCBDDCSetLocalAdjacencyGraph(petsclib::$UnionPetscLib, pc::AbstractPC, nvtxs::$PetscInt, xadj::Vector{$PetscInt}, adjncy::Vector{$PetscInt}, copymode::PetscCopyMode )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetLocalAdjacencyGraph", "pc")

    @chk ccall(
               (:PCBDDCSetLocalAdjacencyGraph, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{$PetscInt}, Ptr{$PetscInt}, PetscCopyMode),
               pc, nvtxs, xadj, adjncy, copymode,
              )


	return nothing
end 

"""
	PCBDDCSetNeumannBoundaries(petsclib::PetscLibType, pc::AbstractPC, NeumannBoundaries::AbstractIS) 
Set the `IS` defining Neumann boundaries for the global problem.

Collective

Input Parameters:
- `pc`                - the preconditioning context
- `NeumannBoundaries` - parallel `IS` defining the Neumann boundaries

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetNeumannBoundariesLocal()`

# External Links
$(_doc_external("PC/PCBDDCSetNeumannBoundaries"))
"""
function PCBDDCSetNeumannBoundaries(petsclib::PetscLibType, pc::AbstractPC, NeumannBoundaries::AbstractIS)
    throw(MethodError(PCBDDCSetNeumannBoundaries, (petsclib, pc, NeumannBoundaries)))
end

@for_petsc function PCBDDCSetNeumannBoundaries(petsclib::$UnionPetscLib, pc::AbstractPC, NeumannBoundaries::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetNeumannBoundaries", "pc")
	NeumannBoundaries.ptr == C_NULL && throw_null_handle(NeumannBoundaries, "PCBDDCSetNeumannBoundaries", "NeumannBoundaries")

    @chk ccall(
               (:PCBDDCSetNeumannBoundaries, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, NeumannBoundaries,
              )


	return nothing
end 

"""
	PCBDDCSetNeumannBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC, NeumannBoundaries::AbstractIS) 
Set the `IS` defining Neumann boundaries for the global problem in local ordering.

Collective

Input Parameters:
- `pc`                - the preconditioning context
- `NeumannBoundaries` - parallel `IS` defining the subdomain part of Neumann boundaries (in local ordering)

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetNeumannBoundaries()`, `PCBDDCGetDirichletBoundaries()`

# External Links
$(_doc_external("PC/PCBDDCSetNeumannBoundariesLocal"))
"""
function PCBDDCSetNeumannBoundariesLocal(petsclib::PetscLibType, pc::AbstractPC, NeumannBoundaries::AbstractIS)
    throw(MethodError(PCBDDCSetNeumannBoundariesLocal, (petsclib, pc, NeumannBoundaries)))
end

@for_petsc function PCBDDCSetNeumannBoundariesLocal(petsclib::$UnionPetscLib, pc::AbstractPC, NeumannBoundaries::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetNeumannBoundariesLocal", "pc")
	NeumannBoundaries.ptr == C_NULL && throw_null_handle(NeumannBoundaries, "PCBDDCSetNeumannBoundariesLocal", "NeumannBoundaries")

    @chk ccall(
               (:PCBDDCSetNeumannBoundariesLocal, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, NeumannBoundaries,
              )


	return nothing
end 

"""
	PCBDDCSetPrimalVerticesIS(petsclib::PetscLibType, pc::AbstractPC, PrimalVertices::AbstractIS) 
Set additional user defined primal vertices in `PCBDDC`

Collective

Input Parameters:
- `pc`             - the preconditioning context
- `PrimalVertices` - index set of primal vertices in global numbering (can be empty)

Level: intermediate

See also: `PCBDDC`, `PCBDDCGetPrimalVerticesIS()`, `PCBDDCSetPrimalVerticesLocalIS()`, `PCBDDCGetPrimalVerticesLocalIS()`

# External Links
$(_doc_external("PC/PCBDDCSetPrimalVerticesIS"))
"""
function PCBDDCSetPrimalVerticesIS(petsclib::PetscLibType, pc::AbstractPC, PrimalVertices::AbstractIS)
    throw(MethodError(PCBDDCSetPrimalVerticesIS, (petsclib, pc, PrimalVertices)))
end

@for_petsc function PCBDDCSetPrimalVerticesIS(petsclib::$UnionPetscLib, pc::AbstractPC, PrimalVertices::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetPrimalVerticesIS", "pc")
	PrimalVertices.ptr == C_NULL && throw_null_handle(PrimalVertices, "PCBDDCSetPrimalVerticesIS", "PrimalVertices")

    @chk ccall(
               (:PCBDDCSetPrimalVerticesIS, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, PrimalVertices,
              )


	return nothing
end 

"""
	PCBDDCSetPrimalVerticesLocalIS(petsclib::PetscLibType, pc::AbstractPC, PrimalVertices::AbstractIS) 
Set additional user defined primal vertices in `PCBDDC`

Collective

Input Parameters:
- `pc`             - the preconditioning context
- `PrimalVertices` - index set of primal vertices in local numbering (can be empty)

Level: intermediate

See also: `PCBDDC`, `PCBDDCSetPrimalVerticesIS()`, `PCBDDCGetPrimalVerticesIS()`, `PCBDDCGetPrimalVerticesLocalIS()`

# External Links
$(_doc_external("PC/PCBDDCSetPrimalVerticesLocalIS"))
"""
function PCBDDCSetPrimalVerticesLocalIS(petsclib::PetscLibType, pc::AbstractPC, PrimalVertices::AbstractIS)
    throw(MethodError(PCBDDCSetPrimalVerticesLocalIS, (petsclib, pc, PrimalVertices)))
end

@for_petsc function PCBDDCSetPrimalVerticesLocalIS(petsclib::$UnionPetscLib, pc::AbstractPC, PrimalVertices::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBDDCSetPrimalVerticesLocalIS", "pc")
	PrimalVertices.ptr == C_NULL && throw_null_handle(PrimalVertices, "PCBDDCSetPrimalVerticesLocalIS", "PrimalVertices")

    @chk ccall(
               (:PCBDDCSetPrimalVerticesLocalIS, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, PrimalVertices,
              )


	return nothing
end 

"""
	PCBJKOKKOSGetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP) 

# External Links
$(_doc_external("KSP/PCBJKOKKOSGetKSP"))
"""
function PCBJKOKKOSGetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP)
    throw(MethodError(PCBJKOKKOSGetKSP, (petsclib, pc, ksp)))
end

@for_petsc function PCBJKOKKOSGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC, ksp::AbstractKSP )
	ksp_ = Ref(ksp.ptr)

    @chk ccall(
               (:PCBJKOKKOSGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, ksp_,
              )

	ksp.ptr = ksp_[]

	return nothing
end 

"""
	PCBJKOKKOSSetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP) 

# External Links
$(_doc_external("KSP/PCBJKOKKOSSetKSP"))
"""
function PCBJKOKKOSSetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP)
    throw(MethodError(PCBJKOKKOSSetKSP, (petsclib, pc, ksp)))
end

@for_petsc function PCBJKOKKOSSetKSP(petsclib::$UnionPetscLib, pc::AbstractPC, ksp::AbstractKSP )

    @chk ccall(
               (:PCBJKOKKOSSetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, CKSP),
               pc, ksp,
              )


	return nothing
end 

"""
	blocks::PetscInt = PCBJacobiGetLocalBlocks(petsclib::PetscLibType, pc::AbstractPC, lens::Union{Ptr, AbstractArray{PetscInt}}) 
Gets the local number of blocks for the block
Jacobi, `PCBJACOBI`, preconditioner.

Not Collective

Input Parameters:
- `pc`     - the preconditioner context
- `blocks` - the number of blocks
- `lens`   - [optional] integer array containing size of each block

Level: intermediate

See also: `PCBJACOBI`, `PCSetUseAmat()`, `PCBJacobiGetTotalBlocks()`

# External Links
$(_doc_external("PC/PCBJacobiGetLocalBlocks"))
"""
function PCBJacobiGetLocalBlocks(petsclib::PetscLibType, pc::AbstractPC, lens::Union{Ptr, AbstractArray{<:Number}})
    throw(MethodError(PCBJacobiGetLocalBlocks, (petsclib, pc, lens)))
end

@for_petsc function PCBJacobiGetLocalBlocks(petsclib::$UnionPetscLib, pc::AbstractPC, lens::Union{Ptr, AbstractArray{$PetscInt}} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBJacobiGetLocalBlocks", "pc")
	blocks_ = Ref{$PetscInt}()
	lens_ = Ref{Ptr{$PetscInt}}(lens isa Ptr ? lens : pointer(lens))

    @chk ccall(
               (:PCBJacobiGetLocalBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{$PetscInt}}),
               pc, blocks_, lens_,
              )

	blocks = blocks_[]

	return blocks
end 

"""
	n_local::PetscInt,first_local::PetscInt,ksp::Vector{KSP} = PCBJacobiGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local `KSP` contexts for all blocks on
this processor.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n_local`     - the number of blocks on this processor, or NULL
- `first_local` - the global number of the first block on this processor, or NULL
- `ksp`         - the array of KSP contexts

Level: advanced

See also: `PCBJACOBI`, `PCASM`, `PCASMGetSubKSP()`

# External Links
$(_doc_external("PC/PCBJacobiGetSubKSP"))
"""
function PCBJacobiGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBJacobiGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCBJacobiGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBJacobiGetSubKSP", "pc")
	n_local_ = Ref{$PetscInt}()
	first_local_ = Ref{$PetscInt}()
	ksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCBJacobiGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, n_local_, first_local_, ksp_,
              )

	n_local = n_local_[]
	first_local = first_local_[]
	ksp = ksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, ksp_[], n_local; own = false)]

	return n_local,first_local,ksp
end 

"""
	blocks::PetscInt,lens::Vector{PetscInt} = PCBJacobiGetTotalBlocks(petsclib::PetscLibType, pc::AbstractPC) 
Gets the global number of blocks for the block
Jacobi, `PCBJACOBI`, preconditioner.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `blocks` - the number of blocks
- `lens`   - integer array containing the size of each block

Level: intermediate

See also: `PCBJACOBI`, `PCSetUseAmat()`, `PCBJacobiGetLocalBlocks()`

# External Links
$(_doc_external("PC/PCBJacobiGetTotalBlocks"))
"""
function PCBJacobiGetTotalBlocks(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCBJacobiGetTotalBlocks, (petsclib, pc)))
end

@for_petsc function PCBJacobiGetTotalBlocks(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBJacobiGetTotalBlocks", "pc")
	blocks_ = Ref{$PetscInt}()
	lens_ = Ref{Ptr{$PetscInt}}()

    @chk ccall(
               (:PCBJacobiGetTotalBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{$PetscInt}}),
               pc, blocks_, lens_,
              )

	blocks = blocks_[]
	lens = lens_[] == C_NULL ? $PetscInt[] : unsafe_wrap(Array, lens_[], blocks; own = false)

	return blocks,lens
end 

"""
	PCBJacobiSetLocalBlocks(petsclib::PetscLibType, pc::AbstractPC, blocks::PetscInt, lens::Vector{PetscInt}) 
Sets the local number of blocks for the block
Jacobi, `PCBJACOBI`,  preconditioner.

Not Collective

Input Parameters:
- `pc`     - the preconditioner context
- `blocks` - the number of blocks
- `lens`   - [optional] integer array containing size of each block

Options Database Key:
- `-pc_bjacobi_local_blocks blocks` - Sets the number of local blocks

Level: intermediate

See also: `PCBJACOBI`, `PCSetUseAmat()`, `PCBJacobiSetTotalBlocks()`

# External Links
$(_doc_external("PC/PCBJacobiSetLocalBlocks"))
"""
function PCBJacobiSetLocalBlocks(petsclib::PetscLibType, pc::AbstractPC, blocks::Integer, lens::AbstractVector{<:Number})
    throw(MethodError(PCBJacobiSetLocalBlocks, (petsclib, pc, blocks, lens)))
end

@for_petsc function PCBJacobiSetLocalBlocks(petsclib::$UnionPetscLib, pc::AbstractPC, blocks::$PetscInt, lens::Vector{$PetscInt} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBJacobiSetLocalBlocks", "pc")

    @chk ccall(
               (:PCBJacobiSetLocalBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{$PetscInt}),
               pc, blocks, lens,
              )


	return nothing
end 

"""
	PCBJacobiSetTotalBlocks(petsclib::PetscLibType, pc::AbstractPC, blocks::PetscInt, lens::Vector{PetscInt}) 
Sets the global number of blocks for the block
Jacobi preconditioner.

Collective

Input Parameters:
- `pc`     - the preconditioner context
- `blocks` - the number of blocks
- `lens`   - [optional] integer array containing the size of each block

Options Database Key:
- `-pc_bjacobi_blocks blocks` - Sets the number of global blocks

Level: intermediate

See also: `PCBJACOBI`, `PCSetUseAmat()`, `PCBJacobiSetLocalBlocks()`

# External Links
$(_doc_external("PC/PCBJacobiSetTotalBlocks"))
"""
function PCBJacobiSetTotalBlocks(petsclib::PetscLibType, pc::AbstractPC, blocks::Integer, lens::AbstractVector{<:Number})
    throw(MethodError(PCBJacobiSetTotalBlocks, (petsclib, pc, blocks, lens)))
end

@for_petsc function PCBJacobiSetTotalBlocks(petsclib::$UnionPetscLib, pc::AbstractPC, blocks::$PetscInt, lens::Vector{$PetscInt} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCBJacobiSetTotalBlocks", "pc")

    @chk ccall(
               (:PCBJacobiSetTotalBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{$PetscInt}),
               pc, blocks, lens,
              )


	return nothing
end 

"""
	PCCompositeAddPC(petsclib::PetscLibType, pc::AbstractPC, subpc::AbstractPC) 
Adds another `PC` to the composite `PC`.

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `subpc` - the new preconditioner

Level: intermediate

See also: `PCCOMPOSITE`, `PCCompositeAddPCType()`, `PCCompositeGetNumberPC()`

# External Links
$(_doc_external("PC/PCCompositeAddPC"))
"""
function PCCompositeAddPC(petsclib::PetscLibType, pc::AbstractPC, subpc::AbstractPC)
    throw(MethodError(PCCompositeAddPC, (petsclib, pc, subpc)))
end

@for_petsc function PCCompositeAddPC(petsclib::$UnionPetscLib, pc::AbstractPC, subpc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeAddPC", "pc")
	subpc.ptr == C_NULL && throw_null_handle(subpc, "PCCompositeAddPC", "subpc")

    @chk ccall(
               (:PCCompositeAddPC, $petsc_library),
               PetscErrorCode,
               (CPC, CPC),
               pc, subpc,
              )


	return nothing
end 

"""
	PCCompositeAddPCType(petsclib::PetscLibType, pc::AbstractPC, type::String) 
Adds another `PC` of the given type to the composite `PC`.

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - the type of the new preconditioner

Level: intermediate

See also: `PCCOMPOSITE`, `PCCompositeAddPC()`, `PCCompositeGetNumberPC()`

# External Links
$(_doc_external("PC/PCCompositeAddPCType"))
"""
function PCCompositeAddPCType(petsclib::PetscLibType, pc::AbstractPC, type::String)
    throw(MethodError(PCCompositeAddPCType, (petsclib, pc, type)))
end

@for_petsc function PCCompositeAddPCType(petsclib::$UnionPetscLib, pc::AbstractPC, type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeAddPCType", "pc")

    @chk ccall(
               (:PCCompositeAddPCType, $petsc_library),
               PetscErrorCode,
               (CPC, PCType),
               pc, type,
              )


	return nothing
end 

"""
	num::PetscInt = PCCompositeGetNumberPC(petsclib::PetscLibType, pc::AbstractPC) 
Gets the number of `PC` objects in the composite `PC`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `num` - the number of sub pcs

Level: developer

See also: `PCCOMPOSITE`, `PCCompositeGetPC()`, `PCCompositeAddPC()`, `PCCompositeAddPCType()`

# External Links
$(_doc_external("PC/PCCompositeGetNumberPC"))
"""
function PCCompositeGetNumberPC(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCCompositeGetNumberPC, (petsclib, pc)))
end

@for_petsc function PCCompositeGetNumberPC(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeGetNumberPC", "pc")
	num_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCCompositeGetNumberPC, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}),
               pc, num_,
              )

	num = num_[]

	return num
end 

"""
	subpc::PC = PCCompositeGetPC(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Gets one of the `PC` objects in the composite `PC`.

Not Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - the number of the pc requested

Output Parameter:
- `subpc` - the PC requested

Level: intermediate

See also: `PCCOMPOSITE`, `PCCompositeAddPCType()`, `PCCompositeGetNumberPC()`, `PCSetOperators()`

# External Links
$(_doc_external("PC/PCCompositeGetPC"))
"""
function PCCompositeGetPC(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCCompositeGetPC, (petsclib, pc, n)))
end

@for_petsc function PCCompositeGetPC(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeGetPC", "pc")
	subpc_ = Ref{CPC}()

    @chk ccall(
               (:PCCompositeGetPC, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CPC}),
               pc, n, subpc_,
              )

	subpc = PC(subpc_[], petsclib; own = false)

	return subpc
end 

"""
	type::PCCompositeType = PCCompositeGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type of composite preconditioner.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - `PC_COMPOSITE_ADDITIVE` (default), `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`

Level: advanced

See also: `PCCOMPOSITE`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PCCompositeType`,
`PCCompositeSetType()`

# External Links
$(_doc_external("PC/PCCompositeGetType"))
"""
function PCCompositeGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCCompositeGetType, (petsclib, pc)))
end

@for_petsc function PCCompositeGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeGetType", "pc")
	type_ = Ref{PCCompositeType}()

    @chk ccall(
               (:PCCompositeGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCCompositeType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	PCCompositeSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType) 
Sets the type of composite preconditioner.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - `PC_COMPOSITE_ADDITIVE` (default), `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`

Options Database Key:
- `-pc_composite_type (multiplicative|additive|symmetric_multiplicative|special)` - Sets composite preconditioner type

Level: advanced

See also: `PCCOMPOSITE`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PCCompositeType`,
`PCCompositeGetType()`

# External Links
$(_doc_external("PC/PCCompositeSetType"))
"""
function PCCompositeSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType)
    throw(MethodError(PCCompositeSetType, (petsclib, pc, type)))
end

@for_petsc function PCCompositeSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCCompositeType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeSetType", "pc")

    @chk ccall(
               (:PCCompositeSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCCompositeType),
               pc, type,
              )


	return nothing
end 

"""
	PCCompositeSpecialSetAlpha(petsclib::PetscLibType, pc::AbstractPC, alpha::PetscScalar) 
Sets alpha for the special composite preconditioner, `PC_COMPOSITE_SPECIAL`,
for \\alpha I + R + S

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `alpha` - scale on identity

Level: developer

See also: `PCCOMPOSITE`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PCCompositeType`,
`PCCompositeSetType()`, `PCCompositeGetType()`

# External Links
$(_doc_external("PC/PCCompositeSpecialSetAlpha"))
"""
function PCCompositeSpecialSetAlpha(petsclib::PetscLibType, pc::AbstractPC, alpha::Number)
    throw(MethodError(PCCompositeSpecialSetAlpha, (petsclib, pc, alpha)))
end

@for_petsc function PCCompositeSpecialSetAlpha(petsclib::$UnionPetscLib, pc::AbstractPC, alpha::$PetscScalar )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeSpecialSetAlpha", "pc")

    @chk ccall(
               (:PCCompositeSpecialSetAlpha, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscScalar),
               pc, alpha,
              )


	return nothing
end 

"""
	PCCompositeSpecialSetAlphaMat(petsclib::PetscLibType, pc::AbstractPC, alpha_mat::AbstractPetscMat) 
Sets the matrix `alpha_mat` used in place of a scalar \\alpha I term for the special composite preconditioner, `PC_COMPOSITE_SPECIAL`, for M + R + S

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `alpha_mat` - the matrix `M`

Level: developer

See also: `PCCOMPOSITE`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PCCompositeType`,
`PCCompositeSetType()`, `PCCompositeSpecialSetAlpha()`

# External Links
$(_doc_external("PC/PCCompositeSpecialSetAlphaMat"))
"""
function PCCompositeSpecialSetAlphaMat(petsclib::PetscLibType, pc::AbstractPC, alpha_mat::AbstractPetscMat)
    throw(MethodError(PCCompositeSpecialSetAlphaMat, (petsclib, pc, alpha_mat)))
end

@for_petsc function PCCompositeSpecialSetAlphaMat(petsclib::$UnionPetscLib, pc::AbstractPC, alpha_mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCCompositeSpecialSetAlphaMat", "pc")

    @chk ccall(
               (:PCCompositeSpecialSetAlphaMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, alpha_mat,
              )


	return nothing
end 

"""
	mat::PetscMat = PCComputeOperator(petsclib::PetscLibType, pc::AbstractPC, mattype::String) 
Computes the explicit preconditioned operator as a matrix `Mat`.

Collective

Input Parameters:
- `pc`      - the `PC` preconditioner object
- `mattype` - the `MatType` to be used for the operator

Output Parameter:
- `mat` - the explicit preconditioned operator

Level: advanced

See also: `PC`, `KSPComputeOperator()`, `MatType`

# External Links
$(_doc_external("PC/PCComputeOperator"))
"""
function PCComputeOperator(petsclib::PetscLibType, pc::AbstractPC, mattype::String)
    throw(MethodError(PCComputeOperator, (petsclib, pc, mattype)))
end

@for_petsc function PCComputeOperator(petsclib::$UnionPetscLib, pc::AbstractPC, mattype::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCComputeOperator", "pc")
	mat_ = Ref{CMat}()

    @chk ccall(
               (:PCComputeOperator, $petsc_library),
               PetscErrorCode,
               (CPC, MatType, Ptr{CMat}),
               pc, mattype, mat_,
              )

	mat = PetscMat(mat_[], petsclib)

	return mat
end 

"""
	newpc::PC = PCCreate(petsclib::PetscLibType, comm::MPI_Comm) 
Creates a preconditioner context, `PC`

Collective

Input Parameter:
- `comm` - MPI communicator

Output Parameter:
- `newpc` - location to put the `PC` preconditioner context

Level: developer

See also: `PC`, `PCType`, `PCSetType`, `PCSetUp()`, `PCApply()`, `PCDestroy()`, `KSP`, `KSPGetPC()`

# External Links
$(_doc_external("PC/PCCreate"))
"""
function PCCreate(petsclib::PetscLibType, comm::MPI_Comm)
    throw(MethodError(PCCreate, (petsclib, comm)))
end

@for_petsc function PCCreate(petsclib::$UnionPetscLib, comm::MPI_Comm )
	newpc_ = Ref{CPC}()

    @chk ccall(
               (:PCCreate, $petsc_library),
               PetscErrorCode,
               (MPI_Comm, Ptr{CPC}),
               comm, newpc_,
              )

	newpc = PC(newpc_[], petsclib)

	return newpc
end 

"""
	ksp::KSP = PCDeflationGetCoarseKSP(petsclib::PetscLibType, pc::AbstractPC) 
Returns the coarse problem `KSP`.

Not Collective

Input Parameter:
- `pc` - preconditioner context

Output Parameter:
- `ksp` - coarse problem `KSP` context

Level: advanced

See also: `PCDEFLATION`, `PCDeflationSetCoarseMat()`

# External Links
$(_doc_external("PC/PCDeflationGetCoarseKSP"))
"""
function PCDeflationGetCoarseKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCDeflationGetCoarseKSP, (petsclib, pc)))
end

@for_petsc function PCDeflationGetCoarseKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationGetCoarseKSP", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCDeflationGetCoarseKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	apc::PC = PCDeflationGetPC(petsclib::PetscLibType, pc::AbstractPC) 
Returns the additional preconditioner M^{-1}.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `apc` - additional preconditioner

Level: advanced

See also: `PCDEFLATION`, `PCDeflationGetCoarseKSP()`

# External Links
$(_doc_external("PC/PCDeflationGetPC"))
"""
function PCDeflationGetPC(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCDeflationGetPC, (petsclib, pc)))
end

@for_petsc function PCDeflationGetPC(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationGetPC", "pc")
	apc_ = Ref{CPC}()

    @chk ccall(
               (:PCDeflationGetPC, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CPC}),
               pc, apc_,
              )

	apc = PC(apc_[], petsclib; own = false)

	return apc
end 

"""
	PCDeflationSetCoarseMat(petsclib::PetscLibType, pc::AbstractPC, mat::AbstractPetscMat) 
Set the coarse problem `Mat`.

Collective

Input Parameters:
- `pc`  - preconditioner context
- `mat` - coarse problem mat

Level: developer

See also: `PCDEFLATION`, `PCDeflationGetCoarseKSP()`

# External Links
$(_doc_external("PC/PCDeflationSetCoarseMat"))
"""
function PCDeflationSetCoarseMat(petsclib::PetscLibType, pc::AbstractPC, mat::AbstractPetscMat)
    throw(MethodError(PCDeflationSetCoarseMat, (petsclib, pc, mat)))
end

@for_petsc function PCDeflationSetCoarseMat(petsclib::$UnionPetscLib, pc::AbstractPC, mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetCoarseMat", "pc")
	mat.ptr == C_NULL && throw_null_handle(mat, "PCDeflationSetCoarseMat", "mat")

    @chk ccall(
               (:PCDeflationSetCoarseMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, mat,
              )


	return nothing
end 

"""
	PCDeflationSetCorrectionFactor(petsclib::PetscLibType, pc::AbstractPC, fact::PetscScalar) 
Set coarse problem correction factor.
The preconditioner becomes P*M^{-1} + fact*Q.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `fact` - correction factor

Options Database Keys:
- `-pc_deflation_correction        (true|false)` - if true apply coarse problem correction
- `-pc_deflation_correction_factor fact`         - sets coarse problem correction factor

See also: `PCDEFLATION`, `PCDeflationSetLevels()`, `PCDeflationSetReductionFactor()`

# External Links
$(_doc_external("PC/PCDeflationSetCorrectionFactor"))
"""
function PCDeflationSetCorrectionFactor(petsclib::PetscLibType, pc::AbstractPC, fact::Number)
    throw(MethodError(PCDeflationSetCorrectionFactor, (petsclib, pc, fact)))
end

@for_petsc function PCDeflationSetCorrectionFactor(petsclib::$UnionPetscLib, pc::AbstractPC, fact::$PetscScalar )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetCorrectionFactor", "pc")

    @chk ccall(
               (:PCDeflationSetCorrectionFactor, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscScalar),
               pc, fact,
              )


	return nothing
end 

"""
	PCDeflationSetInitOnly(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Do only initialization step.
Sets initial guess to the solution on the deflation space but does not apply
the deflation preconditioner. The additional preconditioner is still applied.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - default `PETSC_FALSE`

Options Database Key:
- `-pc_deflation_init_only (true|false)` - if true computes only the special guess

Level: intermediate

See also: `PCDEFLATION`

# External Links
$(_doc_external("PC/PCDeflationSetInitOnly"))
"""
function PCDeflationSetInitOnly(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCDeflationSetInitOnly, (petsclib, pc, flg)))
end

@for_petsc function PCDeflationSetInitOnly(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetInitOnly", "pc")

    @chk ccall(
               (:PCDeflationSetInitOnly, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCDeflationSetLevels(petsclib::PetscLibType, pc::AbstractPC, max::PetscInt) 
Set the maximum level of deflation nesting.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `max` - maximum deflation level

Options Database Key:
- `-pc_deflation_max_lvl max` - maximum number of levels for multilevel deflation

Level: intermediate

See also: `PCDeflationSetSpaceToCompute()`, `PCDeflationSetSpace()`, `PCDEFLATION`

# External Links
$(_doc_external("PC/PCDeflationSetLevels"))
"""
function PCDeflationSetLevels(petsclib::PetscLibType, pc::AbstractPC, max::Integer)
    throw(MethodError(PCDeflationSetLevels, (petsclib, pc, max)))
end

@for_petsc function PCDeflationSetLevels(petsclib::$UnionPetscLib, pc::AbstractPC, max::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetLevels", "pc")

    @chk ccall(
               (:PCDeflationSetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, max,
              )


	return nothing
end 

"""
	PCDeflationSetProjectionNullSpaceMat(petsclib::PetscLibType, pc::AbstractPC, mat::AbstractPetscMat) 
Set the projection null space matrix (W'*A).

Collective

Input Parameters:
- `pc`  - preconditioner context
- `mat` - projection null space matrix

Level: developer

See also: `PCDEFLATION`, `PCDeflationSetSpace()`

# External Links
$(_doc_external("PC/PCDeflationSetProjectionNullSpaceMat"))
"""
function PCDeflationSetProjectionNullSpaceMat(petsclib::PetscLibType, pc::AbstractPC, mat::AbstractPetscMat)
    throw(MethodError(PCDeflationSetProjectionNullSpaceMat, (petsclib, pc, mat)))
end

@for_petsc function PCDeflationSetProjectionNullSpaceMat(petsclib::$UnionPetscLib, pc::AbstractPC, mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetProjectionNullSpaceMat", "pc")
	mat.ptr == C_NULL && throw_null_handle(mat, "PCDeflationSetProjectionNullSpaceMat", "mat")

    @chk ccall(
               (:PCDeflationSetProjectionNullSpaceMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, mat,
              )


	return nothing
end 

"""
	PCDeflationSetReductionFactor(petsclib::PetscLibType, pc::AbstractPC, red::PetscInt) 
Set reduction factor for the `PCDEFLATION`

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `red` - reduction factor (or `PETSC_DETERMINE`)

Options Database Key:
- `-pc_deflation_reduction_factor red` - reduction factor on bottom level coarse problem for `PCDEFLATION`

See also: `PCTELESCOPE`, `PCDEFLATION`, `PCDeflationSetLevels()`

# External Links
$(_doc_external("PC/PCDeflationSetReductionFactor"))
"""
function PCDeflationSetReductionFactor(petsclib::PetscLibType, pc::AbstractPC, red::Integer)
    throw(MethodError(PCDeflationSetReductionFactor, (petsclib, pc, red)))
end

@for_petsc function PCDeflationSetReductionFactor(petsclib::$UnionPetscLib, pc::AbstractPC, red::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetReductionFactor", "pc")

    @chk ccall(
               (:PCDeflationSetReductionFactor, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, red,
              )


	return nothing
end 

"""
	PCDeflationSetSpace(petsclib::PetscLibType, pc::AbstractPC, W::AbstractPetscMat, transpose::PetscBool) 
Set the deflation space matrix (or its (Hermitian) transpose).

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `W`         - deflation matrix
- `transpose` - indicates that W is an explicit transpose of the deflation matrix

Level: intermediate

See also: `PCDeflationSetLevels()`, `PCDEFLATION`, `PCDeflationSetProjectionNullSpaceMat()`

# External Links
$(_doc_external("PC/PCDeflationSetSpace"))
"""
function PCDeflationSetSpace(petsclib::PetscLibType, pc::AbstractPC, W::AbstractPetscMat, transpose::PetscBool)
    throw(MethodError(PCDeflationSetSpace, (petsclib, pc, W, transpose)))
end

@for_petsc function PCDeflationSetSpace(petsclib::$UnionPetscLib, pc::AbstractPC, W::AbstractPetscMat, transpose::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetSpace", "pc")
	W.ptr == C_NULL && throw_null_handle(W, "PCDeflationSetSpace", "W")

    @chk ccall(
               (:PCDeflationSetSpace, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, PetscBool),
               pc, W, transpose,
              )


	return nothing
end 

"""
	PCDeflationSetSpaceToCompute(petsclib::PetscLibType, pc::AbstractPC, type::PCDeflationSpaceType, size::PetscInt) 
Set deflation space type and size to compute.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - deflation space type to compute (or `PETSC_IGNORE`)
- `size` - size of the space to compute (or `PETSC_DEFAULT`)

Options Database Keys:
- `-pc_deflation_compute_space      type` - compute `PCDeflationSpaceType` deflation space
- `-pc_deflation_compute_space_size size` - size of the deflation space

See also: `PCDeflationSetLevels()`, `PCDEFLATION`

# External Links
$(_doc_external("PC/PCDeflationSetSpaceToCompute"))
"""
function PCDeflationSetSpaceToCompute(petsclib::PetscLibType, pc::AbstractPC, type::PCDeflationSpaceType, size::Integer)
    throw(MethodError(PCDeflationSetSpaceToCompute, (petsclib, pc, type, size)))
end

@for_petsc function PCDeflationSetSpaceToCompute(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCDeflationSpaceType, size::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDeflationSetSpaceToCompute", "pc")

    @chk ccall(
               (:PCDeflationSetSpaceToCompute, $petsc_library),
               PetscErrorCode,
               (CPC, PCDeflationSpaceType, $PetscInt),
               pc, type, size,
              )


	return nothing
end 

"""
	PCDestroy(petsclib::PetscLibType, pc::AbstractPC) 
Destroys `PC` context that was created with `PCCreate()`.

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Level: developer

See also: `PC`, `PCCreate()`, `PCSetUp()`

# External Links
$(_doc_external("PC/PCDestroy"))
"""
function PCDestroy(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCDestroy, (petsclib, pc)))
end

@for_petsc function PCDestroy(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc_ = Ref(pc.ptr)

    @chk ccall(
               (:PCDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{CPC},),
               pc_,
              )

	pc.ptr = C_NULL

	return nothing
end 

"""
	PCDiagonalScaleLeft(petsclib::PetscLibType, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec) 
Scales a vector by the left scaling as needed by certain time-stepping codes.

Logically Collective

Input Parameters:
- `pc`  - the `PC` preconditioner context
- `in`  - input vector
- `out` - scaled vector (maybe the same as in)

Level: intermediate

See also: `PCCreate()`, `PCSetUp()`, `PCSetDiagonalScale()`, `PCDiagonalScaleRight()`, `MatDiagonalScale()`

# External Links
$(_doc_external("PC/PCDiagonalScaleLeft"))
"""
function PCDiagonalScaleLeft(petsclib::PetscLibType, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec)
    throw(MethodError(PCDiagonalScaleLeft, (petsclib, pc, in, out)))
end

@for_petsc function PCDiagonalScaleLeft(petsclib::$UnionPetscLib, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDiagonalScaleLeft", "pc")
	in.ptr == C_NULL && throw_null_handle(in, "PCDiagonalScaleLeft", "in")
	out.ptr == C_NULL && throw_null_handle(out, "PCDiagonalScaleLeft", "out")

    @chk ccall(
               (:PCDiagonalScaleLeft, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, in, out,
              )


	return nothing
end 

"""
	PCDiagonalScaleRight(petsclib::PetscLibType, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec) 
Scales a vector by the right scaling as needed by certain time-stepping codes.

Logically Collective

Input Parameters:
- `pc`  - the `PC` preconditioner context
- `in`  - input vector
- `out` - scaled vector (maybe the same as in)

Level: intermediate

See also: `PCCreate()`, `PCSetUp()`, `PCDiagonalScaleLeft()`, `PCSetDiagonalScale()`, `MatDiagonalScale()`

# External Links
$(_doc_external("PC/PCDiagonalScaleRight"))
"""
function PCDiagonalScaleRight(petsclib::PetscLibType, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec)
    throw(MethodError(PCDiagonalScaleRight, (petsclib, pc, in, out)))
end

@for_petsc function PCDiagonalScaleRight(petsclib::$UnionPetscLib, pc::AbstractPC, in::AbstractPetscVec, out::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCDiagonalScaleRight", "pc")
	in.ptr == C_NULL && throw_null_handle(in, "PCDiagonalScaleRight", "in")
	out.ptr == C_NULL && throw_null_handle(out, "PCDiagonalScaleRight", "out")

    @chk ccall(
               (:PCDiagonalScaleRight, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, in, out,
              )


	return nothing
end 

"""
	flg::PetscBool = PCEisenstatGetNoDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC) 
Tells if the Eisenstat preconditioner
not to do additional diagonal preconditioning. For matrices with a constant
along the diagonal, this may save a small amount of work.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - `PETSC_TRUE` means there is no diagonal scaling applied

Options Database Key:
- `-pc_eisenstat_no_diagonal_scaling` - Activates `PCEisenstatSetNoDiagonalScaling()`

Level: intermediate

See also: `PCEISENSTAT`, `PCEisenstatGetOmega()`

# External Links
$(_doc_external("PC/PCEisenstatGetNoDiagonalScaling"))
"""
function PCEisenstatGetNoDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCEisenstatGetNoDiagonalScaling, (petsclib, pc)))
end

@for_petsc function PCEisenstatGetNoDiagonalScaling(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCEisenstatGetNoDiagonalScaling", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCEisenstatGetNoDiagonalScaling, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	omega::PetscReal = PCEisenstatGetOmega(petsclib::PetscLibType, pc::AbstractPC) 
Gets the SSOR relaxation coefficient, omega,
to use with Eisenstat's trick (where omega = 1.0 by default).

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `omega` - relaxation coefficient (0 < omega < 2)

Options Database Key:
- `-pc_eisenstat_omega omega` - Sets omega

See also: `PCEISENSTAT`, `PCSORGetOmega()`, `PCEisenstatSetOmega()`

# External Links
$(_doc_external("PC/PCEisenstatGetOmega"))
"""
function PCEisenstatGetOmega(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCEisenstatGetOmega, (petsclib, pc)))
end

@for_petsc function PCEisenstatGetOmega(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCEisenstatGetOmega", "pc")
	omega_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCEisenstatGetOmega, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}),
               pc, omega_,
              )

	omega = omega_[]

	return omega
end 

"""
	PCEisenstatSetNoDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Causes the Eisenstat preconditioner, `PCEISENSTAT`
not to do additional diagonal preconditioning. For matrices with a constant
along the diagonal, this may save a small amount of work.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` turns off diagonal scaling inside the algorithm

Options Database Key:
- `-pc_eisenstat_no_diagonal_scaling` - Activates `PCEisenstatSetNoDiagonalScaling()`

Level: intermediate

See also: `PCEisenstatSetOmega()`, `PCEISENSTAT`

# External Links
$(_doc_external("PC/PCEisenstatSetNoDiagonalScaling"))
"""
function PCEisenstatSetNoDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCEisenstatSetNoDiagonalScaling, (petsclib, pc, flg)))
end

@for_petsc function PCEisenstatSetNoDiagonalScaling(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCEisenstatSetNoDiagonalScaling", "pc")

    @chk ccall(
               (:PCEisenstatSetNoDiagonalScaling, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCEisenstatSetOmega(petsclib::PetscLibType, pc::AbstractPC, omega::PetscReal) 
Sets the SSOR relaxation coefficient, omega,
to use with Eisenstat's trick (where omega = 1.0 by default)

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `omega` - relaxation coefficient (0 < omega < 2)

Options Database Key:
- `-pc_eisenstat_omega omega` - Sets omega

Level: intermediate

See also: `PCSORSetOmega()`, `PCEISENSTAT`

# External Links
$(_doc_external("PC/PCEisenstatSetOmega"))
"""
function PCEisenstatSetOmega(petsclib::PetscLibType, pc::AbstractPC, omega::Real)
    throw(MethodError(PCEisenstatSetOmega, (petsclib, pc, omega)))
end

@for_petsc function PCEisenstatSetOmega(petsclib::$UnionPetscLib, pc::AbstractPC, omega::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCEisenstatSetOmega", "pc")

    @chk ccall(
               (:PCEisenstatSetOmega, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, omega,
              )


	return nothing
end 

"""
	PCExoticSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCExoticType) 
Sets the type of coarse grid interpolation to use

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - either `PC_EXOTIC_FACE` or `PC_EXOTIC_WIREBASKET` (defaults to face)

Options Database Keys:
- `-pc_exotic_type (face|wirebasket)` - use a coarse grid point for each face, or edge and vertex

See also: `PCEXOTIC`, `PCExoticType()`

# External Links
$(_doc_external("PC/PCExoticSetType"))
"""
function PCExoticSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCExoticType)
    throw(MethodError(PCExoticSetType, (petsclib, pc, type)))
end

@for_petsc function PCExoticSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCExoticType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCExoticSetType", "pc")

    @chk ccall(
               (:PCExoticSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCExoticType),
               pc, type,
              )


	return nothing
end 

"""
	flg::PetscBool = PCFactorGetAllowDiagonalFill(petsclib::PetscLibType, pc::AbstractPC) 
Determines if all diagonal matrix entries are
treated as level 0 fill even if there is no non-zero location.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - `PETSC_TRUE` to turn on, `PETSC_FALSE` to turn off

See also: `PCILU`, `PCICC`, `PCFactorSetAllowDiagonalFill()`

# External Links
$(_doc_external("PC/PCFactorGetAllowDiagonalFill"))
"""
function PCFactorGetAllowDiagonalFill(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetAllowDiagonalFill, (petsclib, pc)))
end

@for_petsc function PCFactorGetAllowDiagonalFill(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetAllowDiagonalFill", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFactorGetAllowDiagonalFill, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	levels::PetscInt = PCFactorGetLevels(petsclib::PetscLibType, pc::AbstractPC) 
Gets the number of levels of fill to use.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `levels` - number of levels of fill

Level: intermediate

See also: `PCILU`, `PCICC`, `PCFactorSetLevels()`

# External Links
$(_doc_external("PC/PCFactorGetLevels"))
"""
function PCFactorGetLevels(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetLevels, (petsclib, pc)))
end

@for_petsc function PCFactorGetLevels(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetLevels", "pc")
	levels_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCFactorGetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}),
               pc, levels_,
              )

	levels = levels_[]

	return levels
end 

"""
	stype::String = PCFactorGetMatSolverType(petsclib::PetscLibType, pc::AbstractPC) 
gets the solver package that is used to perform the factorization

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `stype` - for example, `MATSOLVERSUPERLU`, `MATSOLVERSUPERLU_DIST`, `MATSOLVERMUMPS`

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `MatGetFactor()`, `MatSolverType`, `MATSOLVERSUPERLU`,
`MATSOLVERSUPERLU_DIST`, `MATSOLVERMUMPS`

# External Links
$(_doc_external("PC/PCFactorGetMatSolverType"))
"""
function PCFactorGetMatSolverType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetMatSolverType, (petsclib, pc)))
end

@for_petsc function PCFactorGetMatSolverType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetMatSolverType", "pc")
	stype_ = Ref{MatSolverType}()

    @chk ccall(
               (:PCFactorGetMatSolverType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatSolverType}),
               pc, stype_,
              )

	stype = stype_[] == C_NULL ? "" : unsafe_string(stype_[])

	return stype
end 

"""
	mat::PetscMat = PCFactorGetMatrix(petsclib::PetscLibType, pc::AbstractPC) 
Gets the factored matrix from the
preconditioner context.  This routine is valid only for the `PCLU`,
`PCILU`, `PCCHOLESKY`, and `PCICC` methods.

Not Collective though `mat` is parallel if `pc` is parallel

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameters:
- `mat` - the factored matrix

Level: advanced

See also: `PC`, `PCLU`, `PCILU`, `PCCHOLESKY`, `PCICC`

# External Links
$(_doc_external("PC/PCFactorGetMatrix"))
"""
function PCFactorGetMatrix(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetMatrix, (petsclib, pc)))
end

@for_petsc function PCFactorGetMatrix(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetMatrix", "pc")
	mat_ = Ref{CMat}()

    @chk ccall(
               (:PCFactorGetMatrix, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}),
               pc, mat_,
              )

	mat = PetscMat(mat_[], petsclib; own = false)

	return mat
end 

"""
	shift::PetscReal = PCFactorGetShiftAmount(petsclib::PetscLibType, pc::AbstractPC) 
Gets the tolerance used to define a zero privot

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `shift` - how much to shift the diagonal entry

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCFactorSetShiftAmount()`, `PCFactorSetShiftType()`, `PCFactorGetShiftType()`

# External Links
$(_doc_external("PC/PCFactorGetShiftAmount"))
"""
function PCFactorGetShiftAmount(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetShiftAmount, (petsclib, pc)))
end

@for_petsc function PCFactorGetShiftAmount(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetShiftAmount", "pc")
	shift_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCFactorGetShiftAmount, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}),
               pc, shift_,
              )

	shift = shift_[]

	return shift
end 

"""
	type::MatFactorShiftType = PCFactorGetShiftType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type of shift, if any, done when a zero pivot is detected

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - one of `MAT_SHIFT_NONE`, `MAT_SHIFT_NONZERO`, `MAT_SHIFT_POSITIVE_DEFINITE`, or `MAT_SHIFT_INBLOCKS`

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCFactorSetShiftType()`, `MatFactorShiftType`, `PCFactorSetShiftAmount()`, `PCFactorGetShiftAmount()`

# External Links
$(_doc_external("PC/PCFactorGetShiftType"))
"""
function PCFactorGetShiftType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetShiftType, (petsclib, pc)))
end

@for_petsc function PCFactorGetShiftType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetShiftType", "pc")
	type_ = Ref{MatFactorShiftType}()

    @chk ccall(
               (:PCFactorGetShiftType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatFactorShiftType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	flg::PetscBool = PCFactorGetUseInPlace(petsclib::PetscLibType, pc::AbstractPC) 
Determines if an in-place factorization is being used.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - `PETSC_TRUE` to enable, `PETSC_FALSE` to disable

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCFactorSetUseInPlace()`

# External Links
$(_doc_external("PC/PCFactorGetUseInPlace"))
"""
function PCFactorGetUseInPlace(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetUseInPlace, (petsclib, pc)))
end

@for_petsc function PCFactorGetUseInPlace(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetUseInPlace", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFactorGetUseInPlace, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	pivot::PetscReal = PCFactorGetZeroPivot(petsclib::PetscLibType, pc::AbstractPC) 
Gets the tolerance used to define a zero privot

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `pivot` - the tolerance

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCFactorSetZeroPivot()`

# External Links
$(_doc_external("PC/PCFactorGetZeroPivot"))
"""
function PCFactorGetZeroPivot(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorGetZeroPivot, (petsclib, pc)))
end

@for_petsc function PCFactorGetZeroPivot(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorGetZeroPivot", "pc")
	pivot_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCFactorGetZeroPivot, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}),
               pc, pivot_,
              )

	pivot = pivot_[]

	return pivot
end 

"""
	PCFactorReorderForNonzeroDiagonal(petsclib::PetscLibType, pc::AbstractPC, rtol::PetscReal) 
reorders rows/columns of matrix to remove zeros from diagonal

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `rtol` - diagonal entries smaller than this in absolute value are considered zero

Options Database Key:
- `-pc_factor_nonzeros_along_diagonal tol` - perform the reordering with the given tolerance

Level: intermediate

See also: `PCILU`, `PCICC`, `PCFactorSetFill()`, `PCFactorSetShiftAmount()`, `PCFactorSetZeroPivot()`, `MatReorderForNonzeroDiagonal()`

# External Links
$(_doc_external("PC/PCFactorReorderForNonzeroDiagonal"))
"""
function PCFactorReorderForNonzeroDiagonal(petsclib::PetscLibType, pc::AbstractPC, rtol::Real)
    throw(MethodError(PCFactorReorderForNonzeroDiagonal, (petsclib, pc, rtol)))
end

@for_petsc function PCFactorReorderForNonzeroDiagonal(petsclib::$UnionPetscLib, pc::AbstractPC, rtol::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorReorderForNonzeroDiagonal", "pc")

    @chk ccall(
               (:PCFactorReorderForNonzeroDiagonal, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, rtol,
              )


	return nothing
end 

"""
	PCFactorSetAllowDiagonalFill(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Causes all diagonal matrix entries to be
treated as level 0 fill even if there is no non-zero location.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` to turn on, `PETSC_FALSE` to turn off

Options Database Key:
- `-pc_factor_diagonal_fill (true|false)` - allow the diagonal fill

See also: `PCILU`, `PCICC`, `PCFactorGetAllowDiagonalFill()`

# External Links
$(_doc_external("PC/PCFactorSetAllowDiagonalFill"))
"""
function PCFactorSetAllowDiagonalFill(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFactorSetAllowDiagonalFill, (petsclib, pc, flg)))
end

@for_petsc function PCFactorSetAllowDiagonalFill(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetAllowDiagonalFill", "pc")

    @chk ccall(
               (:PCFactorSetAllowDiagonalFill, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFactorSetColumnPivot(petsclib::PetscLibType, pc::AbstractPC, dtcol::PetscReal) 
Determines when column pivoting is done during matrix factorization.
For PETSc dense matrices column pivoting is always done, for PETSc sparse matrices
it is never done. For the MATLAB and `MATSOLVERSUPERLU` factorization this is used.

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `dtcol` - 0.0 implies no pivoting, 1.0 complete pivoting (slower, requires more memory but more stable)

Options Database Key:
- `-pc_factor_pivoting dtcol` - perform the pivoting with the given tolerance

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCILUSetMatOrdering()`, `PCFactorSetPivotInBlocks()`

# External Links
$(_doc_external("PC/PCFactorSetColumnPivot"))
"""
function PCFactorSetColumnPivot(petsclib::PetscLibType, pc::AbstractPC, dtcol::Real)
    throw(MethodError(PCFactorSetColumnPivot, (petsclib, pc, dtcol)))
end

@for_petsc function PCFactorSetColumnPivot(petsclib::$UnionPetscLib, pc::AbstractPC, dtcol::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetColumnPivot", "pc")

    @chk ccall(
               (:PCFactorSetColumnPivot, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, dtcol,
              )


	return nothing
end 

"""
	PCFactorSetDropTolerance(petsclib::PetscLibType, pc::AbstractPC, dt::PetscReal, dtcol::PetscReal, maxrowcount::PetscInt) 
The preconditioner will use an `PCILU`
based on a drop tolerance.

Logically Collective

Input Parameters:
- `pc`          - the preconditioner context
- `dt`          - the drop tolerance, try from 1.e-10 to .1
- `dtcol`       - tolerance for column pivot, good values [0.1 to 0.01]
- `maxrowcount` - the max number of nonzeros allowed in a row, best value
depends on the number of nonzeros in row of original matrix

Options Database Key:
- `-pc_factor_drop_tolerance dt,dtcol,maxrowcount` - Sets drop tolerance

Level: intermediate

See also: `PCILU`

# External Links
$(_doc_external("PC/PCFactorSetDropTolerance"))
"""
function PCFactorSetDropTolerance(petsclib::PetscLibType, pc::AbstractPC, dt::Real, dtcol::Real, maxrowcount::Integer)
    throw(MethodError(PCFactorSetDropTolerance, (petsclib, pc, dt, dtcol, maxrowcount)))
end

@for_petsc function PCFactorSetDropTolerance(petsclib::$UnionPetscLib, pc::AbstractPC, dt::$PetscReal, dtcol::$PetscReal, maxrowcount::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetDropTolerance", "pc")

    @chk ccall(
               (:PCFactorSetDropTolerance, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal, $PetscReal, $PetscInt),
               pc, dt, dtcol, maxrowcount,
              )


	return nothing
end 

"""
	PCFactorSetFill(petsclib::PetscLibType, pc::AbstractPC, fill::PetscReal) 
Indicate the amount of fill you expect in the factored matrix,
fill = number nonzeros in factor/number nonzeros in original matrix.

Not Collective, each process can expect a different amount of fill

Input Parameters:
- `pc`   - the preconditioner context
- `fill` - amount of expected fill

Options Database Key:
- `-pc_factor_fill fill` - Sets fill amount

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCFactorSetReuseFill()`

# External Links
$(_doc_external("PC/PCFactorSetFill"))
"""
function PCFactorSetFill(petsclib::PetscLibType, pc::AbstractPC, fill::Real)
    throw(MethodError(PCFactorSetFill, (petsclib, pc, fill)))
end

@for_petsc function PCFactorSetFill(petsclib::$UnionPetscLib, pc::AbstractPC, fill::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetFill", "pc")

    @chk ccall(
               (:PCFactorSetFill, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, fill,
              )


	return nothing
end 

"""
	PCFactorSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::PetscInt) 
Sets the number of levels of fill to use.

Logically Collective

Input Parameters:
- `pc`     - the preconditioner context
- `levels` - number of levels of fill

Options Database Key:
- `-pc_factor_levels levels` - Sets fill level

Level: intermediate

See also: `PCILU`, `PCICC`, `PCFactorGetLevels()`

# External Links
$(_doc_external("PC/PCFactorSetLevels"))
"""
function PCFactorSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::Integer)
    throw(MethodError(PCFactorSetLevels, (petsclib, pc, levels)))
end

@for_petsc function PCFactorSetLevels(petsclib::$UnionPetscLib, pc::AbstractPC, levels::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetLevels", "pc")

    @chk ccall(
               (:PCFactorSetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, levels,
              )


	return nothing
end 

"""
	PCFactorSetMatOrderingType(petsclib::PetscLibType, pc::AbstractPC, ordering::String) 
Sets the ordering routine (to reduce fill) to
be used in the `PCLU`, `PCCHOLESKY`, `PCILU`,  or `PCICC` preconditioners

Logically Collective

Input Parameters:
- `pc`       - the preconditioner context
- `ordering` - the matrix ordering name, for example, `MATORDERINGND` or `MATORDERINGRCM`

Options Database Key:
- `-pc_factor_mat_ordering_type ordering` - Sets the ordering routine

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `MatOrderingType`, `MATORDERINGEXTERNAL`, `MATORDERINGND`, `MATORDERINGRCM`

# External Links
$(_doc_external("PC/PCFactorSetMatOrderingType"))
"""
function PCFactorSetMatOrderingType(petsclib::PetscLibType, pc::AbstractPC, ordering::String)
    throw(MethodError(PCFactorSetMatOrderingType, (petsclib, pc, ordering)))
end

@for_petsc function PCFactorSetMatOrderingType(petsclib::$UnionPetscLib, pc::AbstractPC, ordering::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetMatOrderingType", "pc")

    @chk ccall(
               (:PCFactorSetMatOrderingType, $petsc_library),
               PetscErrorCode,
               (CPC, MatOrderingType),
               pc, ordering,
              )


	return nothing
end 

"""
	PCFactorSetMatSolverType(petsclib::PetscLibType, pc::AbstractPC, stype::String) 
sets the solver package that is used to perform the factorization

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `stype` - for example, `MATSOLVERSUPERLU`, `MATSOLVERSUPERLU_DIST`, `MATSOLVERMUMPS`

Options Database Key:
- `-pc_factor_mat_solver_type stype` - petsc, superlu, superlu_dist, mumps, cusparse

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `MatGetFactor()`, `MatSolverType`, `PCFactorGetMatSolverType()`, `MatSolverTypeRegister()`,
`MatInitializePackage()`, `MATSOLVERSUPERLU`, `MATSOLVERSUPERLU_DIST`, `MATSOLVERMUMPS`, `MatSolverTypeGet()`

# External Links
$(_doc_external("PC/PCFactorSetMatSolverType"))
"""
function PCFactorSetMatSolverType(petsclib::PetscLibType, pc::AbstractPC, stype::String)
    throw(MethodError(PCFactorSetMatSolverType, (petsclib, pc, stype)))
end

@for_petsc function PCFactorSetMatSolverType(petsclib::$UnionPetscLib, pc::AbstractPC, stype::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetMatSolverType", "pc")

    @chk ccall(
               (:PCFactorSetMatSolverType, $petsc_library),
               PetscErrorCode,
               (CPC, MatSolverType),
               pc, stype,
              )


	return nothing
end 

"""
	PCFactorSetPivotInBlocks(petsclib::PetscLibType, pc::AbstractPC, pivot::PetscBool) 
Determines if pivoting is done while factoring each block
with `MATBAIJ` or `MATSBAIJ` matrices

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `pivot` - `PETSC_TRUE` or `PETSC_FALSE`

Options Database Key:
- `-pc_factor_pivot_in_blocks (true|false)` - Pivot inside matrix dense blocks for `MATBAIJ` and `MATSBAIJ`

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCILUSetMatOrdering()`, `PCFactorSetColumnPivot()`

# External Links
$(_doc_external("PC/PCFactorSetPivotInBlocks"))
"""
function PCFactorSetPivotInBlocks(petsclib::PetscLibType, pc::AbstractPC, pivot::PetscBool)
    throw(MethodError(PCFactorSetPivotInBlocks, (petsclib, pc, pivot)))
end

@for_petsc function PCFactorSetPivotInBlocks(petsclib::$UnionPetscLib, pc::AbstractPC, pivot::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetPivotInBlocks", "pc")

    @chk ccall(
               (:PCFactorSetPivotInBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, pivot,
              )


	return nothing
end 

"""
	PCFactorSetReuseFill(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool) 
When matrices with different nonzero structure are factored,
this causes later ones to use the fill ratio computed in the initial factorization.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `flag` - `PETSC_TRUE` to reuse else `PETSC_FALSE`

Options Database Key:
- `-pc_factor_reuse_fill` - Activates `PCFactorSetReuseFill()`

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCFactorSetReuseOrdering()`, `PCFactorSetFill()`

# External Links
$(_doc_external("PC/PCFactorSetReuseFill"))
"""
function PCFactorSetReuseFill(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool)
    throw(MethodError(PCFactorSetReuseFill, (petsclib, pc, flag)))
end

@for_petsc function PCFactorSetReuseFill(petsclib::$UnionPetscLib, pc::AbstractPC, flag::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetReuseFill", "pc")

    @chk ccall(
               (:PCFactorSetReuseFill, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flag,
              )


	return nothing
end 

"""
	PCFactorSetReuseOrdering(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool) 
When similar matrices are factored, this
causes the ordering computed in the first factor to be used for all
following factors.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `flag` - `PETSC_TRUE` to reuse else `PETSC_FALSE`

Options Database Key:
- `-pc_factor_reuse_ordering` - Activate `PCFactorSetReuseOrdering()`

Level: intermediate

See also: `PCLU`, `PCCHOLESKY`, `PCFactorSetReuseFill()`

# External Links
$(_doc_external("PC/PCFactorSetReuseOrdering"))
"""
function PCFactorSetReuseOrdering(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool)
    throw(MethodError(PCFactorSetReuseOrdering, (petsclib, pc, flag)))
end

@for_petsc function PCFactorSetReuseOrdering(petsclib::$UnionPetscLib, pc::AbstractPC, flag::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetReuseOrdering", "pc")

    @chk ccall(
               (:PCFactorSetReuseOrdering, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flag,
              )


	return nothing
end 

"""
	PCFactorSetShiftAmount(petsclib::PetscLibType, pc::AbstractPC, shiftamount::PetscReal) 
adds a quantity to the diagonal of the matrix during
numerical factorization, thus the matrix has nonzero pivots

Logically Collective

Input Parameters:
- `pc`          - the preconditioner context
- `shiftamount` - amount of shift or `PETSC_DECIDE` for the default

Options Database Key:
- `-pc_factor_shift_amount shiftamount` - Sets shift amount or -1 for the default

Level: intermediate

See also: `PCCHOLESKY`, `PCLU`, `PCFactorSetZeroPivot()`, `PCFactorSetShiftType()`

# External Links
$(_doc_external("PC/PCFactorSetShiftAmount"))
"""
function PCFactorSetShiftAmount(petsclib::PetscLibType, pc::AbstractPC, shiftamount::Real)
    throw(MethodError(PCFactorSetShiftAmount, (petsclib, pc, shiftamount)))
end

@for_petsc function PCFactorSetShiftAmount(petsclib::$UnionPetscLib, pc::AbstractPC, shiftamount::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetShiftAmount", "pc")

    @chk ccall(
               (:PCFactorSetShiftAmount, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, shiftamount,
              )


	return nothing
end 

"""
	PCFactorSetShiftType(petsclib::PetscLibType, pc::AbstractPC, shifttype::MatFactorShiftType) 
adds a particular type of quantity to the diagonal of the matrix during
numerical factorization, thus the matrix has nonzero pivots

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `shifttype` - type of shift; one of `MAT_SHIFT_NONE`, `MAT_SHIFT_NONZERO`, `MAT_SHIFT_POSITIVE_DEFINITE`, `MAT_SHIFT_INBLOCKS`

Options Database Key:
- `-pc_factor_shift_type shifttype` - Sets shift type; see `MatFactorShiftType`

Level: intermediate

See also: `PCCHOLESKY`, `PCLU`, `PCFactorSetZeroPivot()`, `PCFactorSetShiftAmount()`

# External Links
$(_doc_external("PC/PCFactorSetShiftType"))
"""
function PCFactorSetShiftType(petsclib::PetscLibType, pc::AbstractPC, shifttype::MatFactorShiftType)
    throw(MethodError(PCFactorSetShiftType, (petsclib, pc, shifttype)))
end

@for_petsc function PCFactorSetShiftType(petsclib::$UnionPetscLib, pc::AbstractPC, shifttype::MatFactorShiftType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetShiftType", "pc")

    @chk ccall(
               (:PCFactorSetShiftType, $petsc_library),
               PetscErrorCode,
               (CPC, MatFactorShiftType),
               pc, shifttype,
              )


	return nothing
end 

"""
	PCFactorSetUpMatSolverType(petsclib::PetscLibType, pc::AbstractPC) 
Can be called after `KSPSetOperators()` or `PCSetOperators()`, causes `MatGetFactor()` to be called so then one may
set the options for that particular factorization object.

Input Parameter:
- `pc` - the preconditioner context

Level: intermediate

See also: `PCCHOLESKY`, `PCLU`, `PCFactorSetMatSolverType()`, `PCFactorGetMatrix()`

# External Links
$(_doc_external("PC/PCFactorSetUpMatSolverType"))
"""
function PCFactorSetUpMatSolverType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFactorSetUpMatSolverType, (petsclib, pc)))
end

@for_petsc function PCFactorSetUpMatSolverType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetUpMatSolverType", "pc")

    @chk ccall(
               (:PCFactorSetUpMatSolverType, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCFactorSetUseInPlace(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Tells the preconditioner to do an in-place factorization.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` to enable, `PETSC_FALSE` to disable

Options Database Key:
- `-pc_factor_in_place (true|false)` - Activate/deactivate in-place factorization

See also: `PC`, `Mat`, `PCLU`, `PCCHOLESKY`, `PCILU`, `PCICC`, `PCFactorGetUseInPlace()`

# External Links
$(_doc_external("PC/PCFactorSetUseInPlace"))
"""
function PCFactorSetUseInPlace(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFactorSetUseInPlace, (petsclib, pc, flg)))
end

@for_petsc function PCFactorSetUseInPlace(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetUseInPlace", "pc")

    @chk ccall(
               (:PCFactorSetUseInPlace, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFactorSetZeroPivot(petsclib::PetscLibType, pc::AbstractPC, zero::PetscReal) 
Sets the size at which smaller pivots are declared to be zero

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `zero` - all pivots smaller than this will be considered zero

Options Database Key:
- `-pc_factor_zeropivot zero` - Sets tolerance for what is considered a zero pivot

Level: intermediate

See also: `PCCHOLESKY`, `PCLU`, `PCFactorSetShiftType()`, `PCFactorSetShiftAmount()`

# External Links
$(_doc_external("PC/PCFactorSetZeroPivot"))
"""
function PCFactorSetZeroPivot(petsclib::PetscLibType, pc::AbstractPC, zero::Real)
    throw(MethodError(PCFactorSetZeroPivot, (petsclib, pc, zero)))
end

@for_petsc function PCFactorSetZeroPivot(petsclib::$UnionPetscLib, pc::AbstractPC, zero::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFactorSetZeroPivot", "pc")

    @chk ccall(
               (:PCFactorSetZeroPivot, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, zero,
              )


	return nothing
end 

"""
	flg::PetscBool = PCFieldSplitGetDMSplits(petsclib::PetscLibType, pc::AbstractPC) 
Returns flag indicating whether `DMCreateFieldDecomposition()` should be used to define the splits in a `PCFIELDSPLIT`, whenever possible.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - boolean indicating whether to use field splits defined by the `DM`

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetDMSplits()`, `DMCreateFieldDecomposition()`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`

# External Links
$(_doc_external("PC/PCFieldSplitGetDMSplits"))
"""
function PCFieldSplitGetDMSplits(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetDMSplits, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetDMSplits(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetDMSplits", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFieldSplitGetDMSplits, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = PCFieldSplitGetDetectSaddlePoint(petsclib::PetscLibType, pc::AbstractPC) 
Returns flag indicating whether `PCFIELDSPLIT` will attempt to automatically determine fields based on zero diagonal entries.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - boolean indicating whether to detect fields or not

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetDetectSaddlePoint()`

# External Links
$(_doc_external("PC/PCFieldSplitGetDetectSaddlePoint"))
"""
function PCFieldSplitGetDetectSaddlePoint(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetDetectSaddlePoint, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetDetectSaddlePoint(petsclib::$UnionPetscLib, pc::AbstractPC )
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFieldSplitGetDetectSaddlePoint, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = PCFieldSplitGetDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC) 
get the flag indicating whether to extract diagonal blocks from Amat (rather than Pmat) to build
the sub-matrices associated with each split.  Where `KSPSetOperators`(ksp,Amat,Pmat) was used to supply the operators.

Logically Collective

Input Parameter:
- `pc` - the preconditioner object

Output Parameter:
- `flg` - boolean flag indicating whether or not to use Amat to extract the diagonal blocks from

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPSetOperators()`, `PCFieldSplitSetDiagUseAmat()`, `PCFieldSplitGetOffDiagUseAmat()`, `PCFIELDSPLIT`

# External Links
$(_doc_external("PC/PCFieldSplitGetDiagUseAmat"))
"""
function PCFieldSplitGetDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetDiagUseAmat, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetDiagUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetDiagUseAmat", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFieldSplitGetDiagUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	is::IS = PCFieldSplitGetIS(petsclib::PetscLibType, pc::AbstractPC, splitname::String) 
Retrieves the elements for a split as an `IS`

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `splitname` - name of this split

Output Parameter:
- `is` - the index set that defines the elements in this split, or `NULL` if the split is not found

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetIS()`, `PCFieldSplitGetISByIndex()`

# External Links
$(_doc_external("PC/PCFieldSplitGetIS"))
"""
function PCFieldSplitGetIS(petsclib::PetscLibType, pc::AbstractPC, splitname::String)
    throw(MethodError(PCFieldSplitGetIS, (petsclib, pc, splitname)))
end

@for_petsc function PCFieldSplitGetIS(petsclib::$UnionPetscLib, pc::AbstractPC, splitname::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetIS", "pc")
	is_ = Ref{CIS}()

    @chk ccall(
               (:PCFieldSplitGetIS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}, Ptr{CIS}),
               pc, splitname, is_,
              )

	is = IS(is_[], petsclib; own = false)

	return is
end 

"""
	is::IS = PCFieldSplitGetISByIndex(petsclib::PetscLibType, pc::AbstractPC, index::PetscInt) 
Retrieves the elements for a given split as an `IS`

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `index` - index of this split

Output Parameter:
- `is` - the index set that defines the elements in this split

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitGetIS()`, `PCFieldSplitSetIS()`

# External Links
$(_doc_external("PC/PCFieldSplitGetISByIndex"))
"""
function PCFieldSplitGetISByIndex(petsclib::PetscLibType, pc::AbstractPC, index::Integer)
    throw(MethodError(PCFieldSplitGetISByIndex, (petsclib, pc, index)))
end

@for_petsc function PCFieldSplitGetISByIndex(petsclib::$UnionPetscLib, pc::AbstractPC, index::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetISByIndex", "pc")
	is_ = Ref{CIS}()

    @chk ccall(
               (:PCFieldSplitGetISByIndex, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}),
               pc, index, is_,
              )

	is = IS(is_[], petsclib; own = false)

	return is
end 

"""
	flg::PetscBool = PCFieldSplitGetOffDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC) 
get the flag indicating whether to extract off-diagonal blocks from Amat (rather than Pmat) to build
the sub-matrices associated with each split.  Where `KSPSetOperators`(ksp,Amat,Pmat) was used to supply the operators.

Logically Collective

Input Parameter:
- `pc` - the preconditioner object

Output Parameter:
- `flg` - boolean flag indicating whether or not to use Amat to extract the off-diagonal blocks from

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPSetOperators()`, `PCFieldSplitSetOffDiagUseAmat()`, `PCFieldSplitGetDiagUseAmat()`, `PCFIELDSPLIT`

# External Links
$(_doc_external("PC/PCFieldSplitGetOffDiagUseAmat"))
"""
function PCFieldSplitGetOffDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetOffDiagUseAmat, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetOffDiagUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetOffDiagUseAmat", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCFieldSplitGetOffDiagUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	A00::PetscMat,A01::PetscMat,A10::PetscMat,A11::PetscMat = PCFieldSplitGetSchurBlocks(petsclib::PetscLibType, pc::AbstractPC) 
Gets all matrix blocks for the Schur complement

Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `A00` - the (0,0) block
- `A01` - the (0,1) block
- `A10` - the (1,0) block
- `A11` - the (1,1) block

Level: advanced

See also: `PC`, `PCFIELDSPLIT`, `MatSchurComplementGetSubMatrices()`, `MatSchurComplementSetSubMatrices()`

# External Links
$(_doc_external("PC/PCFieldSplitGetSchurBlocks"))
"""
function PCFieldSplitGetSchurBlocks(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetSchurBlocks, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetSchurBlocks(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetSchurBlocks", "pc")
	A00_ = Ref{CMat}()
	A01_ = Ref{CMat}()
	A10_ = Ref{CMat}()
	A11_ = Ref{CMat}()

    @chk ccall(
               (:PCFieldSplitGetSchurBlocks, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}, Ptr{CMat}, Ptr{CMat}, Ptr{CMat}),
               pc, A00_, A01_, A10_, A11_,
              )

	A00 = PetscMat(A00_[], petsclib; own = false)
	A01 = PetscMat(A01_[], petsclib; own = false)
	A10 = PetscMat(A10_[], petsclib; own = false)
	A11 = PetscMat(A11_[], petsclib; own = false)

	return A00,A01,A10,A11
end 

"""
	ptype::PCFieldSplitSchurPreType,pre::PetscMat = PCFieldSplitGetSchurPre(petsclib::PetscLibType, pc::AbstractPC) 
For Schur complement fieldsplit, determine how the Schur complement will be
preconditioned.  See `PCFieldSplitSetSchurPre()` for details.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `ptype` - which matrix to use for preconditioning the Schur complement: `PC_FIELDSPLIT_SCHUR_PRE_A11`, `PC_FIELDSPLIT_SCHUR_PRE_SELF`, `PC_FIELDSPLIT_SCHUR_PRE_USER`
- `pre`   - matrix to use for preconditioning (with `PC_FIELDSPLIT_SCHUR_PRE_USER`), or `NULL`

Level: intermediate

See also: `PC`, `PCFieldSplitSetSchurPre()`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSchurPreType`, `PCLSC`

# External Links
$(_doc_external("PC/PCFieldSplitGetSchurPre"))
"""
function PCFieldSplitGetSchurPre(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetSchurPre, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetSchurPre(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetSchurPre", "pc")
	ptype_ = Ref{PCFieldSplitSchurPreType}()
	pre_ = Ref{CMat}()

    @chk ccall(
               (:PCFieldSplitGetSchurPre, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCFieldSplitSchurPreType}, Ptr{CMat}),
               pc, ptype_, pre_,
              )

	ptype = ptype_[]
	pre = PetscMat(pre_[], petsclib; own = false)

	return ptype,pre
end 

"""
	n::PetscInt,subksp::Vector{KSP} = PCFieldSplitGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` contexts for all splits

Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`      - the number of splits
- `subksp` - the array of `KSP` contexts

Level: advanced

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`, `PCFieldSplitSchurGetSubKSP()`

# External Links
$(_doc_external("PC/PCFieldSplitGetSubKSP"))
"""
function PCFieldSplitGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetSubKSP", "pc")
	n_ = Ref{$PetscInt}()
	subksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCFieldSplitGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, n_, subksp_,
              )

	n = n_[]
	subksp = subksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, subksp_[], n; own = false)]

	return n,subksp
end 

"""
	type::PCCompositeType = PCFieldSplitGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type, `PCCompositeType`, of a `PCFIELDSPLIT`

Not collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE` (default), `PC_COMPOSITE_SYMMETRIC_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PC_COMPOSITE_SCHUR`

Level: intermediate

See also: `PC`, `PCCompositeSetType()`, `PCFIELDSPLIT`, `PCCompositeType`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`,
`PC_COMPOSITE_SYMMETRIC_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PC_COMPOSITE_SCHUR`

# External Links
$(_doc_external("PC/PCFieldSplitGetType"))
"""
function PCFieldSplitGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitGetType, (petsclib, pc)))
end

@for_petsc function PCFieldSplitGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitGetType", "pc")
	type_ = Ref{PCCompositeType}()

    @chk ccall(
               (:PCFieldSplitGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCCompositeType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	PCFieldSplitRestrictIS(petsclib::PetscLibType, pc::AbstractPC, isy::AbstractIS) 
Restricts the fieldsplit `IS`s to be within a given `IS`.

Input Parameters:
- `pc`  - the preconditioner context
- `isy` - the index set that defines the indices to which the fieldsplit is to be restricted

Level: advanced

See also: `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`

# External Links
$(_doc_external("PC/PCFieldSplitRestrictIS"))
"""
function PCFieldSplitRestrictIS(petsclib::PetscLibType, pc::AbstractPC, isy::AbstractIS)
    throw(MethodError(PCFieldSplitRestrictIS, (petsclib, pc, isy)))
end

@for_petsc function PCFieldSplitRestrictIS(petsclib::$UnionPetscLib, pc::AbstractPC, isy::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitRestrictIS", "pc")
	isy.ptr == C_NULL && throw_null_handle(isy, "PCFieldSplitRestrictIS", "isy")

    @chk ccall(
               (:PCFieldSplitRestrictIS, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, isy,
              )


	return nothing
end 

"""
	S::PetscMat = PCFieldSplitSchurGetS(petsclib::PetscLibType, pc::AbstractPC) 
extract the `MATSCHURCOMPLEMENT` object used by this `PCFIELDSPLIT` in case it needs to be configured separately

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `S` - the Schur complement matrix

Level: advanced

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSchurPreType`, `PCFieldSplitSetSchurPre()`, `MATSCHURCOMPLEMENT`, `PCFieldSplitSchurRestoreS()`,
`MatCreateSchurComplement()`, `MatSchurComplementGetKSP()`, `MatSchurComplementComputeExplicitOperator()`, `MatGetSchurComplement()`

# External Links
$(_doc_external("PC/PCFieldSplitSchurGetS"))
"""
function PCFieldSplitSchurGetS(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitSchurGetS, (petsclib, pc)))
end

@for_petsc function PCFieldSplitSchurGetS(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSchurGetS", "pc")
	S_ = Ref{CMat}()

    @chk ccall(
               (:PCFieldSplitSchurGetS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}),
               pc, S_,
              )

	S = PetscMat(S_[], petsclib; own = false)

	return S
end 

"""
	n::PetscInt,subksp::Vector{KSP} = PCFieldSplitSchurGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` contexts used inside the Schur complement based `PCFIELDSPLIT`

Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`      - the number of splits
- `subksp` - the array of `KSP` contexts

Level: advanced

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`, `PCFieldSplitGetSubKSP()`

# External Links
$(_doc_external("PC/PCFieldSplitSchurGetSubKSP"))
"""
function PCFieldSplitSchurGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCFieldSplitSchurGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCFieldSplitSchurGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSchurGetSubKSP", "pc")
	n_ = Ref{$PetscInt}()
	subksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCFieldSplitSchurGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, n_, subksp_,
              )

	n = n_[]
	subksp = subksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, subksp_[], n; own = false)]

	return n,subksp
end 

"""
	PCFieldSplitSchurRestoreS(petsclib::PetscLibType, pc::AbstractPC, S::AbstractPetscMat) 
returns the `MATSCHURCOMPLEMENT` matrix used by this `PC`

Not Collective

Input Parameters:
- `pc` - the preconditioner context
- `S`  - the Schur complement matrix

Level: advanced

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSchurPreType`, `PCFieldSplitSetSchurPre()`, `MatSchurComplement`, `PCFieldSplitSchurGetS()`

# External Links
$(_doc_external("PC/PCFieldSplitSchurRestoreS"))
"""
function PCFieldSplitSchurRestoreS(petsclib::PetscLibType, pc::AbstractPC, S::AbstractPetscMat)
    throw(MethodError(PCFieldSplitSchurRestoreS, (petsclib, pc, S)))
end

@for_petsc function PCFieldSplitSchurRestoreS(petsclib::$UnionPetscLib, pc::AbstractPC, S::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSchurRestoreS", "pc")
	S_ = Ref(S.ptr)

    @chk ccall(
               (:PCFieldSplitSchurRestoreS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}),
               pc, S_,
              )

	S.ptr = S_[]

	return nothing
end 

"""
	PCFieldSplitSetBlockSize(petsclib::PetscLibType, pc::AbstractPC, bs::PetscInt) 
Sets the block size for defining where fields start in the
fieldsplit preconditioner when calling `PCFieldSplitSetFields()`. If not set the matrix block size is used.

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `bs` - the block size

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`

# External Links
$(_doc_external("PC/PCFieldSplitSetBlockSize"))
"""
function PCFieldSplitSetBlockSize(petsclib::PetscLibType, pc::AbstractPC, bs::Integer)
    throw(MethodError(PCFieldSplitSetBlockSize, (petsclib, pc, bs)))
end

@for_petsc function PCFieldSplitSetBlockSize(petsclib::$UnionPetscLib, pc::AbstractPC, bs::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetBlockSize", "pc")

    @chk ccall(
               (:PCFieldSplitSetBlockSize, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, bs,
              )


	return nothing
end 

"""
	PCFieldSplitSetDMSplits(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Flags whether `DMCreateFieldDecomposition()` should be used to define the splits in a `PCFIELDSPLIT`, whenever possible.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - boolean indicating whether to use field splits defined by the `DM`

Options Database Key:
- `-pc_fieldsplit_dm_splits (true|false)` - use the field splits defined by the `DM`

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitGetDMSplits()`, `DMCreateFieldDecomposition()`, `PCFieldSplitSetFields()`, `PCFieldSplitSetIS()`

# External Links
$(_doc_external("PC/PCFieldSplitSetDMSplits"))
"""
function PCFieldSplitSetDMSplits(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFieldSplitSetDMSplits, (petsclib, pc, flg)))
end

@for_petsc function PCFieldSplitSetDMSplits(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetDMSplits", "pc")

    @chk ccall(
               (:PCFieldSplitSetDMSplits, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFieldSplitSetDetectSaddlePoint(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Sets flag indicating whether `PCFIELDSPLIT` will attempt to automatically determine fields based on zero diagonal entries.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - boolean indicating whether to detect fields or not

Options Database Key:
- `-pc_fieldsplit_detect_saddle_point (true|false)` - detect and use the saddle point

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitGetDetectSaddlePoint()`, `PCFieldSplitSetType()`, `PCFieldSplitSetSchurPre()`, `PC_FIELDSPLIT_SCHUR_PRE_SELF`

# External Links
$(_doc_external("PC/PCFieldSplitSetDetectSaddlePoint"))
"""
function PCFieldSplitSetDetectSaddlePoint(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFieldSplitSetDetectSaddlePoint, (petsclib, pc, flg)))
end

@for_petsc function PCFieldSplitSetDetectSaddlePoint(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )

    @chk ccall(
               (:PCFieldSplitSetDetectSaddlePoint, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFieldSplitSetDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
set flag indicating whether to extract diagonal blocks from Amat (rather than Pmat) to build
the sub-matrices associated with each split. Where `KSPSetOperators`(ksp,Amat,Pmat) was used to supply the operators.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner object
- `flg` - boolean flag indicating whether or not to use Amat to extract the diagonal blocks from

Options Database Key:
- `-pc_fieldsplit_diag_use_amat` - use the Amat to provide the diagonal blocks

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPSetOperators()`, `PCFieldSplitGetDiagUseAmat()`, `PCFieldSplitSetOffDiagUseAmat()`, `PCFIELDSPLIT`

# External Links
$(_doc_external("PC/PCFieldSplitSetDiagUseAmat"))
"""
function PCFieldSplitSetDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFieldSplitSetDiagUseAmat, (petsclib, pc, flg)))
end

@for_petsc function PCFieldSplitSetDiagUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetDiagUseAmat", "pc")

    @chk ccall(
               (:PCFieldSplitSetDiagUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFieldSplitSetFields(petsclib::PetscLibType, pc::AbstractPC, splitname::String, n::PetscInt, fields::Vector{PetscInt}, fields_col::Vector{PetscInt}) 
Sets the fields that define one particular split in `PCFIELDSPLIT`

Logically Collective

Input Parameters:
- `pc`         - the preconditioner context
- `splitname`  - name of this split, if `NULL` the number of the split is used
- `n`          - the number of fields in this split
- `fields`     - the fields in this split
- `fields_col` - generally the same as `fields`, if it does not match `fields` then the submatrix that is solved for this set of fields comes from an off-diagonal block
of the matrix and `fields_col` provides the column indices for that block

Options Database Key:
- `-pc_fieldsplit_%d_fields a,b,...` - indicates the fields to be used in the `%d`'th split

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetBlockSize()`, `PCFieldSplitSetIS()`, `PCFieldSplitRestrictIS()`,
`MatSetBlockSize()`, `MatCreateNest()`

# External Links
$(_doc_external("PC/PCFieldSplitSetFields"))
"""
function PCFieldSplitSetFields(petsclib::PetscLibType, pc::AbstractPC, splitname::String, n::Integer, fields::AbstractVector{<:Number}, fields_col::AbstractVector{<:Number})
    throw(MethodError(PCFieldSplitSetFields, (petsclib, pc, splitname, n, fields, fields_col)))
end

@for_petsc function PCFieldSplitSetFields(petsclib::$UnionPetscLib, pc::AbstractPC, splitname::String, n::$PetscInt, fields::Vector{$PetscInt}, fields_col::Vector{$PetscInt} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetFields", "pc")

    @chk ccall(
               (:PCFieldSplitSetFields, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}, $PetscInt, Ptr{$PetscInt}, Ptr{$PetscInt}),
               pc, splitname, n, fields, fields_col,
              )


	return nothing
end 

"""
	PCFieldSplitSetGKBDelay(petsclib::PetscLibType, pc::AbstractPC, delay::PetscInt) 
Sets the delay in the lower bound error estimate in the generalized Golub-Kahan bidiagonalization {cite}`arioli2013` in `PCFIELDSPLIT`
preconditioner.

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `delay` - the delay window in the lower bound estimate

Options Database Key:
- `-pc_fieldsplit_gkb_delay delay` - default is 5

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetGKBNu()`, `PCFieldSplitSetGKBTol()`, `PCFieldSplitSetGKBMaxit()`

# External Links
$(_doc_external("PC/PCFieldSplitSetGKBDelay"))
"""
function PCFieldSplitSetGKBDelay(petsclib::PetscLibType, pc::AbstractPC, delay::Integer)
    throw(MethodError(PCFieldSplitSetGKBDelay, (petsclib, pc, delay)))
end

@for_petsc function PCFieldSplitSetGKBDelay(petsclib::$UnionPetscLib, pc::AbstractPC, delay::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetGKBDelay", "pc")

    @chk ccall(
               (:PCFieldSplitSetGKBDelay, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, delay,
              )


	return nothing
end 

"""
	PCFieldSplitSetGKBMaxit(petsclib::PetscLibType, pc::AbstractPC, maxit::PetscInt) 
Sets the maximum number of iterations for the generalized Golub-Kahan bidiagonalization preconditioner {cite}`arioli2013` in `PCFIELDSPLIT`

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `maxit` - the maximum number of iterations

Options Database Key:
- `-pc_fieldsplit_gkb_maxit maxit` - default is 100

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetGKBDelay()`, `PCFieldSplitSetGKBTol()`, `PCFieldSplitSetGKBNu()`

# External Links
$(_doc_external("PC/PCFieldSplitSetGKBMaxit"))
"""
function PCFieldSplitSetGKBMaxit(petsclib::PetscLibType, pc::AbstractPC, maxit::Integer)
    throw(MethodError(PCFieldSplitSetGKBMaxit, (petsclib, pc, maxit)))
end

@for_petsc function PCFieldSplitSetGKBMaxit(petsclib::$UnionPetscLib, pc::AbstractPC, maxit::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetGKBMaxit", "pc")

    @chk ccall(
               (:PCFieldSplitSetGKBMaxit, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, maxit,
              )


	return nothing
end 

"""
	PCFieldSplitSetGKBNu(petsclib::PetscLibType, pc::AbstractPC, nu::PetscReal) 
Sets the scalar value nu >= 0 in the transformation H = A00 + nu*A01*A01' of the (1,1) block in the
Golub-Kahan bidiagonalization preconditioner {cite}`arioli2013` in `PCFIELDSPLIT`

Collective

Input Parameters:
- `pc` - the preconditioner context
- `nu` - the shift parameter

Options Database Key:
- `-pc_fieldsplit_gkb_nu nu` - default is 1

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetGKBDelay()`, `PCFieldSplitSetGKBTol()`, `PCFieldSplitSetGKBMaxit()`

# External Links
$(_doc_external("PC/PCFieldSplitSetGKBNu"))
"""
function PCFieldSplitSetGKBNu(petsclib::PetscLibType, pc::AbstractPC, nu::Real)
    throw(MethodError(PCFieldSplitSetGKBNu, (petsclib, pc, nu)))
end

@for_petsc function PCFieldSplitSetGKBNu(petsclib::$UnionPetscLib, pc::AbstractPC, nu::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetGKBNu", "pc")

    @chk ccall(
               (:PCFieldSplitSetGKBNu, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, nu,
              )


	return nothing
end 

"""
	PCFieldSplitSetGKBTol(petsclib::PetscLibType, pc::AbstractPC, tolerance::PetscReal) 
Sets the solver tolerance for the generalized Golub-Kahan bidiagonalization preconditioner {cite}`arioli2013` in `PCFIELDSPLIT`

Collective

Input Parameters:
- `pc`        - the preconditioner context
- `tolerance` - the solver tolerance

Options Database Key:
- `-pc_fieldsplit_gkb_tol tolerance` - default is 1e-5

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetGKBDelay()`, `PCFieldSplitSetGKBNu()`, `PCFieldSplitSetGKBMaxit()`

# External Links
$(_doc_external("PC/PCFieldSplitSetGKBTol"))
"""
function PCFieldSplitSetGKBTol(petsclib::PetscLibType, pc::AbstractPC, tolerance::Real)
    throw(MethodError(PCFieldSplitSetGKBTol, (petsclib, pc, tolerance)))
end

@for_petsc function PCFieldSplitSetGKBTol(petsclib::$UnionPetscLib, pc::AbstractPC, tolerance::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetGKBTol", "pc")

    @chk ccall(
               (:PCFieldSplitSetGKBTol, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, tolerance,
              )


	return nothing
end 

"""
	PCFieldSplitSetIS(petsclib::PetscLibType, pc::AbstractPC, splitname::String, is::AbstractIS) 
Sets the exact elements for a split in a `PCFIELDSPLIT`

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `splitname` - name of this split, if `NULL` the number of the split is used
- `is`        - the index set that defines the elements in this split

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetBlockSize()`, `PCFieldSplitSetFields()`

# External Links
$(_doc_external("PC/PCFieldSplitSetIS"))
"""
function PCFieldSplitSetIS(petsclib::PetscLibType, pc::AbstractPC, splitname::String, is::AbstractIS)
    throw(MethodError(PCFieldSplitSetIS, (petsclib, pc, splitname, is)))
end

@for_petsc function PCFieldSplitSetIS(petsclib::$UnionPetscLib, pc::AbstractPC, splitname::String, is::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetIS", "pc")
	is.ptr == C_NULL && throw_null_handle(is, "PCFieldSplitSetIS", "is")

    @chk ccall(
               (:PCFieldSplitSetIS, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}, CIS),
               pc, splitname, is,
              )


	return nothing
end 

"""
	PCFieldSplitSetOffDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
set flag indicating whether to extract off-diagonal blocks from Amat (rather than Pmat) to build
the sub-matrices associated with each split.  Where `KSPSetOperators`(ksp,Amat,Pmat) was used to supply the operators.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner object
- `flg` - boolean flag indicating whether or not to use Amat to extract the off-diagonal blocks from

Options Database Key:
- `-pc_fieldsplit_off_diag_use_amat (true|false)` - use the Amat to extract the off-diagonal blocks

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPSetOperators()`, `PCFieldSplitGetOffDiagUseAmat()`, `PCFieldSplitSetDiagUseAmat()`, `PCFIELDSPLIT`

# External Links
$(_doc_external("PC/PCFieldSplitSetOffDiagUseAmat"))
"""
function PCFieldSplitSetOffDiagUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCFieldSplitSetOffDiagUseAmat, (petsclib, pc, flg)))
end

@for_petsc function PCFieldSplitSetOffDiagUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetOffDiagUseAmat", "pc")

    @chk ccall(
               (:PCFieldSplitSetOffDiagUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCFieldSplitSetSchurFactType(petsclib::PetscLibType, pc::AbstractPC, ftype::PCFieldSplitSchurFactType) 
sets which blocks of the approximate block factorization to retain in the preconditioner {cite}`murphy2000note` and {cite}`ipsen2001note`

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `ftype` - which blocks of factorization to retain, `PC_FIELDSPLIT_SCHUR_FACT_FULL` is default

Options Database Key:
- `-pc_fieldsplit_schur_fact_type (diag|lower|upper|full)` - default is `full`

Level: intermediate

See also: `PC`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSchurPreType`, `PCFieldSplitSetSchurScale()`,
`PCFieldSplitSetSchurPre()`

# External Links
$(_doc_external("PC/PCFieldSplitSetSchurFactType"))
"""
function PCFieldSplitSetSchurFactType(petsclib::PetscLibType, pc::AbstractPC, ftype::PCFieldSplitSchurFactType)
    throw(MethodError(PCFieldSplitSetSchurFactType, (petsclib, pc, ftype)))
end

@for_petsc function PCFieldSplitSetSchurFactType(petsclib::$UnionPetscLib, pc::AbstractPC, ftype::PCFieldSplitSchurFactType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetSchurFactType", "pc")

    @chk ccall(
               (:PCFieldSplitSetSchurFactType, $petsc_library),
               PetscErrorCode,
               (CPC, PCFieldSplitSchurFactType),
               pc, ftype,
              )


	return nothing
end 

"""
	PCFieldSplitSetSchurPre(petsclib::PetscLibType, pc::AbstractPC, ptype::PCFieldSplitSchurPreType, pre::AbstractPetscMat) 
Indicates from what operator the preconditioner is constructed for the Schur complement.
The default is the A11 matrix.

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `ptype` - which matrix to use for preconditioning the Schur complement: `PC_FIELDSPLIT_SCHUR_PRE_A11` (default),
`PC_FIELDSPLIT_SCHUR_PRE_SELF`, `PC_FIELDSPLIT_SCHUR_PRE_USER`,
`PC_FIELDSPLIT_SCHUR_PRE_SELFP`, and `PC_FIELDSPLIT_SCHUR_PRE_FULL`
- `pre`   - matrix to use for preconditioning, or `NULL`

Options Database Keys:
- `-pc_fieldsplit_schur_precondition (self|selfp|user|a11|full)` - default is `a11`. See notes for meaning of various arguments
- `-fieldsplit_1_pc_type pctype`                                 - the preconditioner algorithm that is used to construct the preconditioner from the operator

Level: intermediate

See also: `PC`, `PCFieldSplitGetSchurPre()`, `PCFieldSplitGetSubKSP()`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSchurPreType`,
`MatSchurComplementSetAinvType()`, `PCLSC`, `PCFieldSplitSetSchurFactType()`

# External Links
$(_doc_external("PC/PCFieldSplitSetSchurPre"))
"""
function PCFieldSplitSetSchurPre(petsclib::PetscLibType, pc::AbstractPC, ptype::PCFieldSplitSchurPreType, pre::AbstractPetscMat)
    throw(MethodError(PCFieldSplitSetSchurPre, (petsclib, pc, ptype, pre)))
end

@for_petsc function PCFieldSplitSetSchurPre(petsclib::$UnionPetscLib, pc::AbstractPC, ptype::PCFieldSplitSchurPreType, pre::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetSchurPre", "pc")

    @chk ccall(
               (:PCFieldSplitSetSchurPre, $petsc_library),
               PetscErrorCode,
               (CPC, PCFieldSplitSchurPreType, CMat),
               pc, ptype, pre,
              )


	return nothing
end 

"""
	PCFieldSplitSetSchurScale(petsclib::PetscLibType, pc::AbstractPC, scale::PetscScalar) 
Controls the sign flip of S for `PC_FIELDSPLIT_SCHUR_FACT_DIAG`.

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `scale` - scaling factor for the Schur complement

Options Database Key:
- `-pc_fieldsplit_schur_scale scale` - default is -1.0

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCFieldSplitSetFields()`, `PCFieldSplitSchurFactType`, `PCFieldSplitSetSchurFactType()`

# External Links
$(_doc_external("PC/PCFieldSplitSetSchurScale"))
"""
function PCFieldSplitSetSchurScale(petsclib::PetscLibType, pc::AbstractPC, scale::Number)
    throw(MethodError(PCFieldSplitSetSchurScale, (petsclib, pc, scale)))
end

@for_petsc function PCFieldSplitSetSchurScale(petsclib::$UnionPetscLib, pc::AbstractPC, scale::$PetscScalar )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetSchurScale", "pc")

    @chk ccall(
               (:PCFieldSplitSetSchurScale, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscScalar),
               pc, scale,
              )


	return nothing
end 

"""
	PCFieldSplitSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType) 
Sets the type, `PCCompositeType`, of a `PCFIELDSPLIT`

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE` (default), `PC_COMPOSITE_SYMMETRIC_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PC_COMPOSITE_SCHUR`,
`PC_COMPOSITE_GKB`

Options Database Key:
- `-pc_fieldsplit_type (multiplicative|additive|symmetric_multiplicative|special|schur)` - Sets fieldsplit preconditioner type

Level: intermediate

See also: `PC`, `PCFIELDSPLIT`, `PCCompositeType`, `PCCompositeGetType()`, `PC_COMPOSITE_ADDITIVE`, `PC_COMPOSITE_MULTIPLICATIVE`,
`PC_COMPOSITE_SYMMETRIC_MULTIPLICATIVE`, `PC_COMPOSITE_SPECIAL`, `PC_COMPOSITE_SCHUR`, `PCFieldSplitSetSchurFactType()`

# External Links
$(_doc_external("PC/PCFieldSplitSetType"))
"""
function PCFieldSplitSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCCompositeType)
    throw(MethodError(PCFieldSplitSetType, (petsclib, pc, type)))
end

@for_petsc function PCFieldSplitSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCCompositeType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCFieldSplitSetType", "pc")

    @chk ccall(
               (:PCFieldSplitSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCCompositeType),
               pc, type,
              )


	return nothing
end 

"""
	PCFinalizePackage(petsclib::PetscLibType) 
This function destroys everything in the `PC` package. It is
called from `PetscFinalize()`.

Level: developer

See also: `PetscFinalize()`, `PCInitializePackage()`

# External Links
$(_doc_external("KSP/PCFinalizePackage"))
"""
function PCFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(PCFinalizePackage, (petsclib, )))
end

@for_petsc function PCFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCGAMGASMSetHEM(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Sets the number of HEM matching passed

Collective

Input Parameters:
- `pc` - the preconditioner
- `n`  - number of HEM matching passed to construct ASM subdomains

Options Database Key:
- `-pc_gamg_asm_hem n` - set the number of HEM matching passed

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`

# External Links
$(_doc_external("PC/PCGAMGASMSetHEM"))
"""
function PCGAMGASMSetHEM(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGASMSetHEM, (petsclib, pc, n)))
end

@for_petsc function PCGAMGASMSetHEM(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGASMSetHEM", "pc")

    @chk ccall(
               (:PCGAMGASMSetHEM, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGASMSetUseAggs(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Have the `PCGAMG` smoother on each level use `PCASM` where the aggregates defined by the coarsening process are
used as the subdomains for the additive Schwarz preconditioner smoother

Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` to use aggregates, `PETSC_FALSE` to not

Options Database Key:
- `-pc_gamg_asm_use_agg (true|false)` - use aggregates to define the additive Schwarz subdomains

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCASM`, `PCSetType`

# External Links
$(_doc_external("PC/PCGAMGASMSetUseAggs"))
"""
function PCGAMGASMSetUseAggs(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCGAMGASMSetUseAggs, (petsclib, pc, flg)))
end

@for_petsc function PCGAMGASMSetUseAggs(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGASMSetUseAggs", "pc")

    @chk ccall(
               (:PCGAMGASMSetUseAggs, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	type::String = PCGAMGClassicalGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the type of classical interpolation to use with `PCGAMG`

Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - the type used, see `PCGAMGClassicalType()`

Level: intermediate

See also: `PCGAMG`, `PCGAMGClassicalType`, `PCGAMGClassicalSetType()`

# External Links
$(_doc_external("PC/PCGAMGClassicalGetType"))
"""
function PCGAMGClassicalGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGAMGClassicalGetType, (petsclib, pc)))
end

@for_petsc function PCGAMGClassicalGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGClassicalGetType", "pc")
	type_ = Ref{PCGAMGClassicalType}()

    @chk ccall(
               (:PCGAMGClassicalGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCGAMGClassicalType}),
               pc, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	PCGAMGClassicalSetType(petsclib::PetscLibType, pc::AbstractPC, type::String) 
Sets the type of classical interpolation to use with `PCGAMG`

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - the interpolation to use, see `PCGAMGClassicalType()`

Options Database Key:
- `-pc_gamg_classical_type (direct|standard)` - set type of classical AMG prolongation

Level: intermediate

See also: `PCGAMG`, `PCGAMGClassicalType`, `PCGAMGClassicalGetType()`

# External Links
$(_doc_external("PC/PCGAMGClassicalSetType"))
"""
function PCGAMGClassicalSetType(petsclib::PetscLibType, pc::AbstractPC, type::String)
    throw(MethodError(PCGAMGClassicalSetType, (petsclib, pc, type)))
end

@for_petsc function PCGAMGClassicalSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGClassicalSetType", "pc")

    @chk ccall(
               (:PCGAMGClassicalSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCGAMGClassicalType),
               pc, type,
              )


	return nothing
end 

"""
	G::PetscMat = PCGAMGCreateGraph(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat) 
Creates a graph that is used by the `PCGAMGType` in the coarsening process

Input Parameters:
- `pc` - the `PCGAMG`
- `A`  - the matrix, for any level

Output Parameter:
- `G` - the graph

Level: advanced

See also: `PCGAMGType`, `PCGAMG`, `PCGAMGSetType()`

# External Links
$(_doc_external("PC/PCGAMGCreateGraph"))
"""
function PCGAMGCreateGraph(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat)
    throw(MethodError(PCGAMGCreateGraph, (petsclib, pc, A)))
end

@for_petsc function PCGAMGCreateGraph(petsclib::$UnionPetscLib, pc::AbstractPC, A::AbstractPetscMat )
	G_ = Ref{CMat}()

    @chk ccall(
               (:PCGAMGCreateGraph, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, Ptr{CMat}),
               pc, A, G_,
              )

	G = PetscMat(G_[], petsclib)

	return G
end 

"""
	PCGAMGFinalizePackage(petsclib::PetscLibType) 
This function frees everything from the `PCGAMG` package. It is
called from `PetscFinalize()` automatically.

Level: developer

See also: `PetscFinalize()`

# External Links
$(_doc_external("PC/PCGAMGFinalizePackage"))
"""
function PCGAMGFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(PCGAMGFinalizePackage, (petsclib, )))
end

@for_petsc function PCGAMGFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCGAMGFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	type::String = PCGAMGGetType(petsclib::PetscLibType, pc::AbstractPC) 
Get the type of algorithm `PCGAMG` will use

Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - the type of algorithm used

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetType()`, `PCGAMGType`

# External Links
$(_doc_external("PC/PCGAMGGetType"))
"""
function PCGAMGGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGAMGGetType, (petsclib, pc)))
end

@for_petsc function PCGAMGGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGGetType", "pc")
	type_ = Ref{PCGAMGType}()

    @chk ccall(
               (:PCGAMGGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCGAMGType}),
               pc, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	PCGAMGInitializePackage(petsclib::PetscLibType) 
This function initializes everything in the `PCGAMG` package. It is called
from `PCInitializePackage()`.

Level: developer

See also: `PetscInitialize()`

# External Links
$(_doc_external("PC/PCGAMGInitializePackage"))
"""
function PCGAMGInitializePackage(petsclib::PetscLibType)
    throw(MethodError(PCGAMGInitializePackage, (petsclib, )))
end

@for_petsc function PCGAMGInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCGAMGInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCGAMGMISkSetAggressive(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Number (k) distance in MIS coarsening (> 2 is aggressive)

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - 1 or more (default = 2)

Options Database Key:
- `-pc_gamg_aggressive_mis_k n` - the distance to use

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`, `PCGAMGSetAggressiveLevels()`,
`PCGAMGSetAggressiveSquareGraph()`, `PCGAMGMISkSetMinDegreeOrdering()`, `PCGAMGSetLowMemoryFilter()`

# External Links
$(_doc_external("PC/PCGAMGMISkSetAggressive"))
"""
function PCGAMGMISkSetAggressive(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGMISkSetAggressive, (petsclib, pc, n)))
end

@for_petsc function PCGAMGMISkSetAggressive(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGMISkSetAggressive", "pc")

    @chk ccall(
               (:PCGAMGMISkSetAggressive, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGMISkSetMinDegreeOrdering(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Use minimum degree ordering in greedy MIS algorithm

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - default false

Options Database Key:
- `-pc_gamg_mis_k_minimum_degree_ordering (true|false)` - use the minimum degree ordering

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`,
`PCGAMGSetAggressiveLevels()`, `PCGAMGMISkSetAggressive()`, `PCGAMGSetAggressiveSquareGraph()`, `PCGAMGSetLowMemoryFilter()`

# External Links
$(_doc_external("PC/PCGAMGMISkSetMinDegreeOrdering"))
"""
function PCGAMGMISkSetMinDegreeOrdering(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGMISkSetMinDegreeOrdering, (petsclib, pc, b)))
end

@for_petsc function PCGAMGMISkSetMinDegreeOrdering(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGMISkSetMinDegreeOrdering", "pc")

    @chk ccall(
               (:PCGAMGMISkSetMinDegreeOrdering, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	PCGAMGRegister(petsclib::PetscLibType, type::String, create::external) 
Register a `PCGAMG` implementation.

Input Parameters:
- `type`   - string that will be used as the name of the `PCGAMG` type.
- `create` - function for creating the gamg context.

Level: developer

See also: `PCGAMGType`, `PCGAMG`, `PCGAMGSetType()`

# External Links
$(_doc_external("PC/PCGAMGRegister"))
"""
function PCGAMGRegister(petsclib::PetscLibType, type::String, create::external)
    throw(MethodError(PCGAMGRegister, (petsclib, type, create)))
end

@for_petsc function PCGAMGRegister(petsclib::$UnionPetscLib, type::String, create::external )

    @chk ccall(
               (:PCGAMGRegister, $petsc_library),
               PetscErrorCode,
               (PCGAMGType, external),
               type, create,
              )


	return nothing
end 

"""
	PCGAMGSetAggressiveLevels(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Use aggressive coarsening on first n levels

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - 0, 1 or more, the default is 1

Options Database Key:
- `-pc_gamg_aggressive_coarsening n` - the number of coarsenings to do aggressively

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`, `PCGAMGMISkSetAggressive()`,
`PCGAMGSetAggressiveSquareGraph()`, `PCGAMGMISkSetMinDegreeOrdering()`, `PCGAMGSetLowMemoryFilter()`

# External Links
$(_doc_external("PC/PCGAMGSetAggressiveLevels"))
"""
function PCGAMGSetAggressiveLevels(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGSetAggressiveLevels, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetAggressiveLevels(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetAggressiveLevels", "pc")

    @chk ccall(
               (:PCGAMGSetAggressiveLevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetAggressiveSquareGraph(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Use graph square (A^T A) for aggressive coarsening. Coarsening is slower than the alternative (MIS-2), which is faster and uses less memory

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - default true

Options Database Key:
- `-pc_gamg_aggressive_square_graph (true|false)` - whether to use the graph square to aggressively coarsen

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`, `PCGAMGSetAggressiveLevels()`, `PCGAMGMISkSetAggressive()`, `PCGAMGMISkSetMinDegreeOrdering()`, `PCGAMGSetLowMemoryFilter()`

# External Links
$(_doc_external("PC/PCGAMGSetAggressiveSquareGraph"))
"""
function PCGAMGSetAggressiveSquareGraph(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGSetAggressiveSquareGraph, (petsclib, pc, b)))
end

@for_petsc function PCGAMGSetAggressiveSquareGraph(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetAggressiveSquareGraph", "pc")

    @chk ccall(
               (:PCGAMGSetAggressiveSquareGraph, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	PCGAMGSetCoarseEqLim(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Set maximum number of equations on the coarsest grid of `PCGAMG`

Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - maximum number of equations to aim for

Options Database Key:
- `-pc_gamg_coarse_eq_limit limit` - set the limit

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetProcEqLim()`, `PCGAMGSetRankReductionFactors()`, `PCGAMGSetRepartition()`,
`PCGAMGSetParallelCoarseGridSolve()`

# External Links
$(_doc_external("PC/PCGAMGSetCoarseEqLim"))
"""
function PCGAMGSetCoarseEqLim(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGSetCoarseEqLim, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetCoarseEqLim(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetCoarseEqLim", "pc")

    @chk ccall(
               (:PCGAMGSetCoarseEqLim, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetCoarseGridLayoutType(petsclib::PetscLibType, pc::AbstractPC, flg::PCGAMGLayoutType) 
place coarse grids on processors with natural order (compact type)

Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PCGAMGLayoutType` type, either `PCGAMG_LAYOUT_COMPACT` or `PCGAMG_LAYOUT_SPREAD`

Options Database Key:
- `-pc_gamg_coarse_grid_layout_type (compact|spread)` - place the coarse grids with natural ordering

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetParallelCoarseGridSolve()`, `PCGAMGSetCpuPinCoarseGrids()`, `PCGAMGLayoutType`, `PCGAMG_LAYOUT_COMPACT`, `PCGAMG_LAYOUT_SPREAD`

# External Links
$(_doc_external("PC/PCGAMGSetCoarseGridLayoutType"))
"""
function PCGAMGSetCoarseGridLayoutType(petsclib::PetscLibType, pc::AbstractPC, flg::PCGAMGLayoutType)
    throw(MethodError(PCGAMGSetCoarseGridLayoutType, (petsclib, pc, flg)))
end

@for_petsc function PCGAMGSetCoarseGridLayoutType(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PCGAMGLayoutType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetCoarseGridLayoutType", "pc")

    @chk ccall(
               (:PCGAMGSetCoarseGridLayoutType, $petsc_library),
               PetscErrorCode,
               (CPC, PCGAMGLayoutType),
               pc, flg,
              )


	return nothing
end 

"""
	PCGAMGSetCpuPinCoarseGrids(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
pin the coarse grids created in `PCGAMG` to run only on the CPU since the problems may be too small to run efficiently on the GPUs

Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` to pin coarse grids to the CPU

Options Database Key:
- `-pc_gamg_cpu_pin_coarse_grids (true|false)` - pin the coarse grids to the CPU

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetCoarseGridLayoutType()`, `PCGAMGSetParallelCoarseGridSolve()`

# External Links
$(_doc_external("PC/PCGAMGSetCpuPinCoarseGrids"))
"""
function PCGAMGSetCpuPinCoarseGrids(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCGAMGSetCpuPinCoarseGrids, (petsclib, pc, flg)))
end

@for_petsc function PCGAMGSetCpuPinCoarseGrids(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetCpuPinCoarseGrids", "pc")

    @chk ccall(
               (:PCGAMGSetCpuPinCoarseGrids, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCGAMGSetEigenvalues(petsclib::PetscLibType, pc::AbstractPC, emax::PetscReal, emin::PetscReal) 
Set WHAT eigenvalues WHY?

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `emax` - max eigenvalue
- `emin` - min eigenvalue

Options Database Key:
- `-pc_gamg_eigenvalues emin,emax` - estimates of the eigenvalues

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetUseSAEstEig()`

# External Links
$(_doc_external("PC/PCGAMGSetEigenvalues"))
"""
function PCGAMGSetEigenvalues(petsclib::PetscLibType, pc::AbstractPC, emax::Real, emin::Real)
    throw(MethodError(PCGAMGSetEigenvalues, (petsclib, pc, emax, emin)))
end

@for_petsc function PCGAMGSetEigenvalues(petsclib::$UnionPetscLib, pc::AbstractPC, emax::$PetscReal, emin::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetEigenvalues", "pc")

    @chk ccall(
               (:PCGAMGSetEigenvalues, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal, $PetscReal),
               pc, emax, emin,
              )


	return nothing
end 

"""
	PCGAMGSetGraphSymmetrize(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Symmetrize graph used for coarsening. Defaults to true, but if matrix has symmetric attribute, then not needed since the graph is already known to be symmetric

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - default true

Options Database Key:
- `-pc_gamg_graph_symmetrize (true|false)` - symmetrize the graph

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`, `PCGAMGSetAggressiveLevels()`, `MatCreateGraph()`,
`PCGAMGMISkSetAggressive()`, `PCGAMGSetAggressiveSquareGraph()`, `PCGAMGMISkSetMinDegreeOrdering()`

# External Links
$(_doc_external("PC/PCGAMGSetGraphSymmetrize"))
"""
function PCGAMGSetGraphSymmetrize(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGSetGraphSymmetrize, (petsclib, pc, b)))
end

@for_petsc function PCGAMGSetGraphSymmetrize(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetGraphSymmetrize", "pc")

    @chk ccall(
               (:PCGAMGSetGraphSymmetrize, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	PCGAMGSetInjectionIndex(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt, idx::Vector{PetscInt}) 
Array of subset of variables per vertex to inject into coarse grid space

Logically Collective

Input Parameters:
- `pc`  - the coarsen context
- `n`   - number of indices
- `idx` - array of indices

Options Database Key:
- `-pc_gamg_injection_index` - array of subset of variables per vertex to use for injection coarse grid space

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`

# External Links
$(_doc_external("PC/PCGAMGSetInjectionIndex"))
"""
function PCGAMGSetInjectionIndex(petsclib::PetscLibType, pc::AbstractPC, n::Integer, idx::AbstractVector{<:Number})
    throw(MethodError(PCGAMGSetInjectionIndex, (petsclib, pc, n, idx)))
end

@for_petsc function PCGAMGSetInjectionIndex(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt, idx::Vector{$PetscInt} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetInjectionIndex", "pc")

    @chk ccall(
               (:PCGAMGSetInjectionIndex, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{$PetscInt}),
               pc, n, idx,
              )


	return nothing
end 

"""
	PCGAMGSetLowMemoryFilter(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Use low memory graph/matrix filter

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - default false

Options Database Key:
- `-pc_gamg_low_memory_threshold_filter (true|false)` - use the low memory filter

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`, `PCGAMGSetAggressiveLevels()`,
`PCGAMGMISkSetAggressive()`, `PCGAMGSetAggressiveSquareGraph()`, `PCGAMGMISkSetMinDegreeOrdering()`

# External Links
$(_doc_external("PC/PCGAMGSetLowMemoryFilter"))
"""
function PCGAMGSetLowMemoryFilter(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGSetLowMemoryFilter, (petsclib, pc, b)))
end

@for_petsc function PCGAMGSetLowMemoryFilter(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetLowMemoryFilter", "pc")

    @chk ccall(
               (:PCGAMGSetLowMemoryFilter, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	PCGAMGSetNSmooths(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Set number of smoothing steps (1 is typical) used to construct the prolongation operator

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - the number of smooths, default is 1

Options Database Key:
- `-pc_gamg_agg_nsmooths nsmooth` - number of smoothing steps to use

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCMG`, `PCGAMG`

# External Links
$(_doc_external("PC/PCGAMGSetNSmooths"))
"""
function PCGAMGSetNSmooths(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGSetNSmooths, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetNSmooths(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetNSmooths", "pc")

    @chk ccall(
               (:PCGAMGSetNSmooths, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetNlevels(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Sets the maximum number of levels `PCGAMG` will use

Collective

Input Parameters:
- `pc` - the preconditioner
- `n`  - the maximum number of levels to use

Options Database Key:
- `-pc_mg_levels n` - set the maximum number of levels to allow

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`

# External Links
$(_doc_external("PC/PCGAMGSetNlevels"))
"""
function PCGAMGSetNlevels(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGSetNlevels, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetNlevels(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetNlevels", "pc")

    @chk ccall(
               (:PCGAMGSetNlevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetParallelCoarseGridSolve(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
allow a parallel coarse grid solver

Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - `PETSC_TRUE` to not force coarse grid onto one processor

Options Database Key:
- `-pc_gamg_parallel_coarse_grid_solver (true|false)` - use a parallel coarse grid solver

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetCoarseGridLayoutType()`, `PCGAMGSetCpuPinCoarseGrids()`, `PCGAMGSetRankReductionFactors()`

# External Links
$(_doc_external("PC/PCGAMGSetParallelCoarseGridSolve"))
"""
function PCGAMGSetParallelCoarseGridSolve(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCGAMGSetParallelCoarseGridSolve, (petsclib, pc, flg)))
end

@for_petsc function PCGAMGSetParallelCoarseGridSolve(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetParallelCoarseGridSolve", "pc")

    @chk ccall(
               (:PCGAMGSetParallelCoarseGridSolve, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCGAMGSetProcEqLim(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Set number of equations to aim for per process on the coarse grids via processor reduction in `PCGAMG`

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - the number of equations

Options Database Key:
- `-pc_gamg_process_eq_limit limit` - set the limit

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetCoarseEqLim()`, `PCGAMGSetRankReductionFactors()`, `PCGAMGSetRepartition()`

# External Links
$(_doc_external("PC/PCGAMGSetProcEqLim"))
"""
function PCGAMGSetProcEqLim(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCGAMGSetProcEqLim, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetProcEqLim(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetProcEqLim", "pc")

    @chk ccall(
               (:PCGAMGSetProcEqLim, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetRankReductionFactors(petsclib::PetscLibType, pc::AbstractPC, v::Vector{PetscInt}, n::PetscInt) 
Set a manual schedule for MPI process reduction on coarse grids

Collective

Input Parameters:
- `pc` - the preconditioner context
- `v`  - array of reduction factors. 0 for first value forces a reduction to one process/device on first level in CUDA
- `n`  - number of values provided in array

Options Database Key:
- `-pc_gamg_rank_reduction_factors r0,r1,...` - provide the schedule

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetProcEqLim()`, `PCGAMGSetCoarseEqLim()`, `PCGAMGSetParallelCoarseGridSolve()`

# External Links
$(_doc_external("PC/PCGAMGSetRankReductionFactors"))
"""
function PCGAMGSetRankReductionFactors(petsclib::PetscLibType, pc::AbstractPC, v::AbstractVector{<:Number}, n::Integer)
    throw(MethodError(PCGAMGSetRankReductionFactors, (petsclib, pc, v, n)))
end

@for_petsc function PCGAMGSetRankReductionFactors(petsclib::$UnionPetscLib, pc::AbstractPC, v::Vector{$PetscInt}, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetRankReductionFactors", "pc")

    @chk ccall(
               (:PCGAMGSetRankReductionFactors, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, $PetscInt),
               pc, v, n,
              )


	return nothing
end 

"""
	PCGAMGSetRecomputeEstEig(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Set flag for Chebyshev smoothers to recompute the eigenvalue estimates when a new matrix is used

Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - flag, default is `PETSC_TRUE`

Options Database Key:
- `-pc_gamg_recompute_esteig (true|false)` - recompute the eigenvalue estimate

Level: advanced

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `KSPChebyshevSetEigenvalues()`, `KSPChebyshevEstEigSet()`

# External Links
$(_doc_external("PC/PCGAMGSetRecomputeEstEig"))
"""
function PCGAMGSetRecomputeEstEig(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGSetRecomputeEstEig, (petsclib, pc, b)))
end

@for_petsc function PCGAMGSetRecomputeEstEig(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetRecomputeEstEig", "pc")

    @chk ccall(
               (:PCGAMGSetRecomputeEstEig, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	PCGAMGSetRepartition(petsclib::PetscLibType, pc::AbstractPC, n::PetscBool) 
Repartition the degrees of freedom across the processors on the coarser grids when reducing the number of MPI processes used

Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - `PETSC_TRUE` or `PETSC_FALSE`

Options Database Key:
- `-pc_gamg_repartition (true|false)` - turn on the repartitioning

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetProcEqLim()`, `PCGAMGSetRankReductionFactors()`

# External Links
$(_doc_external("PC/PCGAMGSetRepartition"))
"""
function PCGAMGSetRepartition(petsclib::PetscLibType, pc::AbstractPC, n::PetscBool)
    throw(MethodError(PCGAMGSetRepartition, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetRepartition(petsclib::$UnionPetscLib, pc::AbstractPC, n::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetRepartition", "pc")

    @chk ccall(
               (:PCGAMGSetRepartition, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetReuseInterpolation(petsclib::PetscLibType, pc::AbstractPC, n::PetscBool) 
Reuse prolongation when rebuilding a `PCGAMG` algebraic multigrid preconditioner when the matrix has changed

Collective

Input Parameters:
- `pc` - the preconditioner context
- `n`  - `PETSC_TRUE` or `PETSC_FALSE`

Options Database Key:
- `-pc_gamg_reuse_interpolation (true|false)` - reuse the previous interpolation

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`

# External Links
$(_doc_external("PC/PCGAMGSetReuseInterpolation"))
"""
function PCGAMGSetReuseInterpolation(petsclib::PetscLibType, pc::AbstractPC, n::PetscBool)
    throw(MethodError(PCGAMGSetReuseInterpolation, (petsclib, pc, n)))
end

@for_petsc function PCGAMGSetReuseInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, n::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetReuseInterpolation", "pc")

    @chk ccall(
               (:PCGAMGSetReuseInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, n,
              )


	return nothing
end 

"""
	PCGAMGSetThreshold(petsclib::PetscLibType, pc::AbstractPC, v::Vector{PetscReal}, n::PetscInt) 
Relative threshold to use for dropping edges in aggregation graph

Not Collective

Input Parameters:
- `pc` - the preconditioner context
- `v`  - array of threshold values for finest `n` levels; 0.0 means keep all nonzero entries in the graph; negative means keep even zero entries in the graph
- `n`  - number of threshold values provided in array

Options Database Key:
- `-pc_gamg_threshold l0,l1,...` - the thresholds to drop edges

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetAggressiveLevels()`, `PCGAMGMISkSetAggressive()`,
`PCGAMGMISkSetMinDegreeOrdering()`, `PCGAMGSetThresholdScale()`

# External Links
$(_doc_external("PC/PCGAMGSetThreshold"))
"""
function PCGAMGSetThreshold(petsclib::PetscLibType, pc::AbstractPC, v::AbstractVector{<:Number}, n::Integer)
    throw(MethodError(PCGAMGSetThreshold, (petsclib, pc, v, n)))
end

@for_petsc function PCGAMGSetThreshold(petsclib::$UnionPetscLib, pc::AbstractPC, v::Vector{$PetscReal}, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetThreshold", "pc")

    @chk ccall(
               (:PCGAMGSetThreshold, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}, $PetscInt),
               pc, v, n,
              )


	return nothing
end 

"""
	PCGAMGSetThresholdScale(petsclib::PetscLibType, pc::AbstractPC, v::PetscReal) 
Relative threshold reduction at each level

Not Collective

Input Parameters:
- `pc` - the preconditioner context
- `v`  - the threshold value reduction, usually < 1.0

Options Database Key:
- `-pc_gamg_threshold_scale v` - set the relative threshold reduction on each level

Level: advanced

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `PCGAMGSetThreshold()`

# External Links
$(_doc_external("PC/PCGAMGSetThresholdScale"))
"""
function PCGAMGSetThresholdScale(petsclib::PetscLibType, pc::AbstractPC, v::Real)
    throw(MethodError(PCGAMGSetThresholdScale, (petsclib, pc, v)))
end

@for_petsc function PCGAMGSetThresholdScale(petsclib::$UnionPetscLib, pc::AbstractPC, v::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetThresholdScale", "pc")

    @chk ccall(
               (:PCGAMGSetThresholdScale, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, v,
              )


	return nothing
end 

"""
	PCGAMGSetType(petsclib::PetscLibType, pc::AbstractPC, type::String) 
Set the type of algorithm `PCGAMG` should use

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - `PCGAMGAGG`, `PCGAMGGEO`, or `PCGAMGCLASSICAL`

Options Database Key:
- `-pc_gamg_type (agg|geo|classical)` - type of algebraic multigrid to apply - only agg is supported

Level: intermediate

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMGGetType()`, `PCGAMG`, `PCGAMGType`

# External Links
$(_doc_external("PC/PCGAMGSetType"))
"""
function PCGAMGSetType(petsclib::PetscLibType, pc::AbstractPC, type::String)
    throw(MethodError(PCGAMGSetType, (petsclib, pc, type)))
end

@for_petsc function PCGAMGSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetType", "pc")

    @chk ccall(
               (:PCGAMGSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCGAMGType),
               pc, type,
              )


	return nothing
end 

"""
	PCGAMGSetUseSAEstEig(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool) 
Use the eigenvalue estimate from smoothed aggregation for the Chebyshev smoother during the solution process

Collective

Input Parameters:
- `pc` - the preconditioner context
- `b`  - flag

Options Database Key:
- `-pc_gamg_use_sa_esteig (true|false)` - use the eigen estimate

Level: advanced

See also: the Users Manual section on PCGAMG, the Users Manual section on PCMG, `PCGAMG`, `KSPChebyshevSetEigenvalues()`, `KSPChebyshevEstEigSet()`, `PCGAMGSetRecomputeEstEig()`

# External Links
$(_doc_external("PC/PCGAMGSetUseSAEstEig"))
"""
function PCGAMGSetUseSAEstEig(petsclib::PetscLibType, pc::AbstractPC, b::PetscBool)
    throw(MethodError(PCGAMGSetUseSAEstEig, (petsclib, pc, b)))
end

@for_petsc function PCGAMGSetUseSAEstEig(petsclib::$UnionPetscLib, pc::AbstractPC, b::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGAMGSetUseSAEstEig", "pc")

    @chk ccall(
               (:PCGAMGSetUseSAEstEig, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, b,
              )


	return nothing
end 

"""
	M_n::PetscInt,iis::Vector{IS} = PCGASMCreateSubdomains(petsclib::PetscLibType, A::AbstractPetscMat, N::PetscInt) 
Creates `n` index sets defining `n` nonoverlapping subdomains on this MPI process for the `PCGASM` additive
Schwarz preconditioner for a any problem based on its matrix.

Collective

Input Parameters:
- `A` - The global matrix operator
- `N` - the number of global subdomains requested

Output Parameters:
- `n`   - the number of subdomains created on this MPI process
- `iis` - the array of index sets defining the local inner subdomains (on which the correction is applied)

Level: advanced

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMDestroySubdomains()`

# External Links
$(_doc_external("PC/PCGASMCreateSubdomains"))
"""
function PCGASMCreateSubdomains(petsclib::PetscLibType, A::AbstractPetscMat, N::Integer)
    throw(MethodError(PCGASMCreateSubdomains, (petsclib, A, N)))
end

@for_petsc function PCGASMCreateSubdomains(petsclib::$UnionPetscLib, A::AbstractPetscMat, N::$PetscInt )
	A.ptr == C_NULL && throw_null_handle(A, "PCGASMCreateSubdomains", "A")
	M_n_ = Ref{$PetscInt}()
	iis_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCGASMCreateSubdomains, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscInt, Ptr{$PetscInt}, Ptr{Ptr{CIS}}),
               A, N, M_n_, iis_,
              )

	M_n = M_n_[]
	iis = iis_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, iis_[], M_n; own = false)]
	iis_[] == C_NULL || PetscFree(petsclib, iis_[])

	return M_n,iis
end 

"""
	nsub::PetscInt,iis::Vector{IS},ois::Vector{IS} = PCGASMCreateSubdomains2D(petsclib::PetscLibType, pc::AbstractPC, M::PetscInt, N::PetscInt, Mdomains::PetscInt, Ndomains::PetscInt, dof::PetscInt, overlap::PetscInt) 
Creates the index sets for the `PCGASM` overlapping Schwarz
preconditioner for a two-dimensional problem on a regular grid.

Collective

Input Parameters:
- `pc`       - the preconditioner context
- `M`        - the global number of grid points in the x direction
- `N`        - the global number of grid points in the y direction
- `Mdomains` - the global number of subdomains in the x direction
- `Ndomains` - the global number of subdomains in the y direction
- `dof`      - degrees of freedom per node
- `overlap`  - overlap in mesh lines

Output Parameters:
- `nsub` - the number of local subdomains created
- `iis`  - array of index sets defining inner (nonoverlapping) subdomains
- `ois`  - array of index sets defining outer (overlapping, if overlap > 0) subdomains

Level: advanced

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMGetSubKSP()`, `PCGASMSetOverlap()`, `PCASMCreateSubdomains2D()`,
`PCGASMDestroySubdomains()`

# External Links
$(_doc_external("PC/PCGASMCreateSubdomains2D"))
"""
function PCGASMCreateSubdomains2D(petsclib::PetscLibType, pc::AbstractPC, M::Integer, N::Integer, Mdomains::Integer, Ndomains::Integer, dof::Integer, overlap::Integer)
    throw(MethodError(PCGASMCreateSubdomains2D, (petsclib, pc, M, N, Mdomains, Ndomains, dof, overlap)))
end

@for_petsc function PCGASMCreateSubdomains2D(petsclib::$UnionPetscLib, pc::AbstractPC, M::$PetscInt, N::$PetscInt, Mdomains::$PetscInt, Ndomains::$PetscInt, dof::$PetscInt, overlap::$PetscInt )
	nsub_ = Ref{$PetscInt}()
	iis_ = Ref{Ptr{CIS}}()
	ois_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCGASMCreateSubdomains2D, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, $PetscInt, $PetscInt, $PetscInt, $PetscInt, $PetscInt, Ptr{$PetscInt}, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
               pc, M, N, Mdomains, Ndomains, dof, overlap, nsub_, iis_, ois_,
              )

	nsub = nsub_[]
	iis = iis_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, iis_[], nsub; own = false)]
	iis_[] == C_NULL || PetscFree(petsclib, iis_[])
	ois = ois_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, ois_[], nsub; own = false)]
	ois_[] == C_NULL || PetscFree(petsclib, ois_[])

	return nsub,iis,ois
end 

# override for PCGASMDestroySubdomains; C signature: PCGASMDestroySubdomains(PetscInt n, IS* iis[], IS* ois[])
"""
	PCGASMDestroySubdomains(petsclib::PetscLibType, n::PetscInt, iis::Union{Ptr, AbstractVector{<:AbstractIS}}, ois = nothing)
Destroys the index sets created with
`PCGASMCreateSubdomains()` or `PCGASMCreateSubdomains2D()`. Should be
called after setting subdomains with `PCGASMSetSubdomains()`.

Collective

Input Parameters:
- `n`   - the number of index sets
- `iis` - the vector of inner subdomains, or the raw pointer to a PETSc array of them
- `ois` - the vector of outer subdomains, or the raw pointer to a PETSc array of them, can be `nothing`

With vectors, each index set is destroyed and left with a null pointer: the creators have already freed PETSc's array.
With pointers, PETSc destroys the index sets and frees both arrays.

Level: intermediate

See also: `PCGASM`, `PCGASMCreateSubdomains()`, `PCGASMSetSubdomains()`

# External Links
$(_doc_external("PC/PCGASMDestroySubdomains"))
"""
function PCGASMDestroySubdomains(petsclib::PetscLibType, n::Integer, iis::Union{Ptr, AbstractVector{<:AbstractIS}}, ois = nothing) end

@for_petsc function PCGASMDestroySubdomains(petsclib::$UnionPetscLib, n::$PetscInt, iis::Union{Ptr, AbstractVector{<:AbstractIS}}, ois = nothing)
	if iis isa AbstractVector
		ois isa Union{Nothing, AbstractVector{<:AbstractIS}} ||
			throw(ArgumentError("iis is a vector, so ois must be a vector or nothing"))
		destroy_index_sets(petsclib, n, iis)
		ois === nothing || isempty(ois) || destroy_index_sets(petsclib, n, ois)
		return nothing
	end
	ois isa Union{Nothing, Ptr} || throw(ArgumentError("iis is a pointer, so ois must be a pointer or nothing"))
	iis_ = Ref{Ptr{CIS}}(iis)
	ois_ = Ref{Ptr{CIS}}(ois === nothing ? C_NULL : ois)

	@chk ccall(
		(:PCGASMDestroySubdomains, $petsc_library),
		PetscErrorCode,
		($PetscInt, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
		n, iis_, ois_,
	)

	return nothing
end
"""
	n_local::PetscInt,first_local::PetscInt,ksp::Vector{KSP} = PCGASMGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local `KSP` contexts for all subdomains on this MPI process.

Collective iff first_local is requested

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n_local`     - the number of blocks on this MPI process or `NULL`
- `first_local` - the global number of the first block on this process or `NULL`, all processes must request or all must pass `NULL`
- `ksp`         - the array of `KSP` contexts

Level: advanced

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMSetOverlap()`,
`PCGASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCGASMGetSubKSP"))
"""
function PCGASMGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGASMGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCGASMGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMGetSubKSP", "pc")
	n_local_ = Ref{$PetscInt}()
	first_local_ = Ref{$PetscInt}()
	ksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCGASMGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, n_local_, first_local_, ksp_,
              )

	n_local = n_local_[]
	first_local = first_local_[]
	ksp = ksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, ksp_[], n_local; own = false)]

	return n_local,first_local,ksp
end 

"""
	n::PetscInt,iis::Vector{IS},ois::Vector{IS} = PCGASMGetSubdomains(petsclib::PetscLibType, pc::AbstractPC) 
Gets the subdomains supported on this MPI process
for the `PCGASM` additive Schwarz preconditioner.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`   - the number of subdomains for this MPI process (default value = 1)
- `iis` - the index sets that define the inner subdomains (without overlap) supported on this process (can be `NULL`)
- `ois` - the index sets that define the outer subdomains (with overlap) supported on this process (can be `NULL`)

Level: advanced

See also: `PCGASM`, `PCGASMSetOverlap()`, `PCGASMGetSubKSP()`, `PCGASMCreateSubdomains2D()`,
`PCGASMSetSubdomains()`, `PCGASMGetSubmatrices()`, `PCGASMDestroySubdomains()`

# External Links
$(_doc_external("PC/PCGASMGetSubdomains"))
"""
function PCGASMGetSubdomains(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGASMGetSubdomains, (petsclib, pc)))
end

@for_petsc function PCGASMGetSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMGetSubdomains", "pc")
	n_ = Ref{$PetscInt}()
	iis_ = Ref{Ptr{CIS}}()
	ois_ = Ref{Ptr{CIS}}()

    @chk ccall(
               (:PCGASMGetSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CIS}}, Ptr{Ptr{CIS}}),
               pc, n_, iis_, ois_,
              )

	n = n_[]
	iis = iis_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, iis_[], n; own = false)]
	iis_[] == C_NULL || PetscFree(petsclib, iis_[])
	ois = ois_[] == C_NULL ? IS{$PetscLib}[] : [IS(p, petsclib) for p in unsafe_wrap(Array, ois_[], n; own = false)]
	ois_[] == C_NULL || PetscFree(petsclib, ois_[])

	return n,iis,ois
end 

"""
	n::PetscInt,mat::Vector{PetscMat} = PCGASMGetSubmatrices(petsclib::PetscLibType, pc::AbstractPC) 
Gets the local submatrices (for this MPI process
only) for the `PCGASM` additive Schwarz preconditioner.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n`   - the number of matrices for this MPI process (default value = 1)
- `mat` - the matrices

Level: advanced

See also: `PCGASM`, `PCGASMSetOverlap()`, `PCGASMGetSubKSP()`,
`PCGASMCreateSubdomains2D()`, `PCGASMSetSubdomains()`, `PCGASMGetSubdomains()`

# External Links
$(_doc_external("PC/PCGASMGetSubmatrices"))
"""
function PCGASMGetSubmatrices(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGASMGetSubmatrices, (petsclib, pc)))
end

@for_petsc function PCGASMGetSubmatrices(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMGetSubmatrices", "pc")
	n_ = Ref{$PetscInt}()
	mat_ = Ref{Ptr{CMat}}()

    @chk ccall(
               (:PCGASMGetSubmatrices, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CMat}}),
               pc, n_, mat_,
              )

	n = n_[]
	mat = mat_[] == C_NULL ? PetscMat{$PetscLib, $PetscScalar}[] : [PetscMat(p, petsclib; own = false) for p in unsafe_wrap(Array, mat_[], n; own = false)]

	return n,mat
end 

"""
	flg::PetscBool = PCGASMGetUseDMSubdomains(petsclib::PetscLibType, pc::AbstractPC) 
Returns flag indicating whether to use `DMCreateDomainDecomposition()` to define the subdomains, whenever possible with `PCGASM`

Not Collective

Input Parameter:
- `pc` - the preconditioner

Output Parameter:
- `flg` - boolean indicating whether to use subdomains defined by the `DM`

Level: intermediate

See also: `PCGASM`, `PCGASMSetUseDMSubdomains()`, `PCGASMSetOverlap()`,
`PCGASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCGASMGetUseDMSubdomains"))
"""
function PCGASMGetUseDMSubdomains(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGASMGetUseDMSubdomains, (petsclib, pc)))
end

@for_petsc function PCGASMGetUseDMSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMGetUseDMSubdomains", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCGASMGetUseDMSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	PCGASMSetOverlap(petsclib::PetscLibType, pc::AbstractPC, ovl::PetscInt) 
Sets the overlap between a pair of subdomains for the
additive Schwarz preconditioner `PCGASM`.  Either all or no MPI processes in the
pc communicator must call this routine.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `ovl` - the amount of overlap between subdomains (ovl >= 0, default value = 0)

Options Database Key:
- `-pc_gasm_overlap overlap` - Sets overlap

Level: intermediate

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMGetSubKSP()`,
`PCGASMCreateSubdomains2D()`, `PCGASMGetSubdomains()`

# External Links
$(_doc_external("PC/PCGASMSetOverlap"))
"""
function PCGASMSetOverlap(petsclib::PetscLibType, pc::AbstractPC, ovl::Integer)
    throw(MethodError(PCGASMSetOverlap, (petsclib, pc, ovl)))
end

@for_petsc function PCGASMSetOverlap(petsclib::$UnionPetscLib, pc::AbstractPC, ovl::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMSetOverlap", "pc")

    @chk ccall(
               (:PCGASMSetOverlap, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, ovl,
              )


	return nothing
end 

"""
	PCGASMSetSortIndices(petsclib::PetscLibType, pc::AbstractPC, doSort::PetscBool) 
Determines whether subdomain indices are sorted.

Logically Collective

Input Parameters:
- `pc`     - the preconditioner context
- `doSort` - sort the subdomain indices

Level: intermediate

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMGetSubKSP()`,
`PCGASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCGASMSetSortIndices"))
"""
function PCGASMSetSortIndices(petsclib::PetscLibType, pc::AbstractPC, doSort::PetscBool)
    throw(MethodError(PCGASMSetSortIndices, (petsclib, pc, doSort)))
end

@for_petsc function PCGASMSetSortIndices(petsclib::$UnionPetscLib, pc::AbstractPC, doSort::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMSetSortIndices", "pc")

    @chk ccall(
               (:PCGASMSetSortIndices, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, doSort,
              )


	return nothing
end 

"""
	PCGASMSetSubdomains(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt, iis::Vector{<:AbstractIS}, ois::Vector{<:AbstractIS}) 
Sets the subdomains for this MPI process
for the additive Schwarz preconditioner with multiple MPI processes per subdomain, `PCGASM`

Collective

Input Parameters:
- `pc`  - the preconditioner object
- `n`   - the number of subdomains for this MPI process
- `iis` - the index sets that define the inner subdomains (or `NULL` for PETSc to determine subdomains), the `iis` array is
copied so may be freed after this call.
- `ois` - the index sets that define the outer subdomains (or `NULL` to use the same as `iis`, or to construct by expanding `iis` by
the requested overlap), the `ois` array is copied so may be freed after this call.

Level: advanced

See also: `PCGASM`, `PCGASMSetOverlap()`, `PCGASMGetSubKSP()`, `PCGASMDestroySubdomains()`,
`PCGASMCreateSubdomains2D()`, `PCGASMGetSubdomains()`

# External Links
$(_doc_external("PC/PCGASMSetSubdomains"))
"""
function PCGASMSetSubdomains(petsclib::PetscLibType, pc::AbstractPC, n::Integer, iis::Vector{<:AbstractIS}, ois::Vector{<:AbstractIS})
    throw(MethodError(PCGASMSetSubdomains, (petsclib, pc, n, iis, ois)))
end

@for_petsc function PCGASMSetSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt, iis::Vector{<:AbstractIS}, ois::Vector{<:AbstractIS} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMSetSubdomains", "pc")

    @chk ccall(
               (:PCGASMSetSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}, Ptr{CIS}),
               pc, n, iis, ois,
              )


	return nothing
end 

"""
	PCGASMSetTotalSubdomains(petsclib::PetscLibType, pc::AbstractPC, N::PetscInt) 
sets the total number of subdomains to use across the communicator for `PCGASM`

Logically Collective

Input Parameters:
- `pc` - the preconditioner
- `N`  - total number of subdomains

Level: beginner

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMSetOverlap()`,
`PCGASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCGASMSetTotalSubdomains"))
"""
function PCGASMSetTotalSubdomains(petsclib::PetscLibType, pc::AbstractPC, N::Integer)
    throw(MethodError(PCGASMSetTotalSubdomains, (petsclib, pc, N)))
end

@for_petsc function PCGASMSetTotalSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, N::$PetscInt )

    @chk ccall(
               (:PCGASMSetTotalSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, N,
              )


	return nothing
end 

"""
	PCGASMSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCGASMType) 
Sets the type of restriction and interpolation used
for local problems in the `PCGASM` additive Schwarz method.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - variant of `PCGASM`, one of
``
`PC_GASM_BASIC`       - full interpolation and restriction
`PC_GASM_RESTRICT`    - full restriction, local MPI process interpolation
`PC_GASM_INTERPOLATE` - full interpolation, local MPI process restriction
`PC_GASM_NONE`        - local MPI process restriction and interpolation
``

Options Database Key:
- `-pc_gasm_type [basic,restrict,interpolate,none]` - Sets `PCGASM` type

Level: intermediate

See also: `PCGASM`, `PCGASMSetSubdomains()`, `PCGASMGetSubKSP()`,
`PCGASMCreateSubdomains2D()`, `PCASM`, `PCASMSetType()`

# External Links
$(_doc_external("PC/PCGASMSetType"))
"""
function PCGASMSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCGASMType)
    throw(MethodError(PCGASMSetType, (petsclib, pc, type)))
end

@for_petsc function PCGASMSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCGASMType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMSetType", "pc")

    @chk ccall(
               (:PCGASMSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCGASMType),
               pc, type,
              )


	return nothing
end 

"""
	PCGASMSetUseDMSubdomains(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Indicates whether to use `DMCreateDomainDecomposition()` to define the subdomains, whenever possible for `PCGASM`

Logically Collective

Input Parameters:
- `pc`  - the preconditioner
- `flg` - boolean indicating whether to use subdomains defined by the `DM`

Options Database Key:
- `-pc_gasm_dm_subdomains`    - configure subdomains
- `-pc_gasm_overlap`          - set overlap
- `-pc_gasm_total_subdomains` - set number of subdomains

Level: intermediate

See also: `PCGASM`, `PCGASMGetUseDMSubdomains()`, `PCGASMSetSubdomains()`, `PCGASMSetOverlap()`,
`PCGASMCreateSubdomains2D()`

# External Links
$(_doc_external("PC/PCGASMSetUseDMSubdomains"))
"""
function PCGASMSetUseDMSubdomains(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCGASMSetUseDMSubdomains, (petsclib, pc, flg)))
end

@for_petsc function PCGASMSetUseDMSubdomains(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGASMSetUseDMSubdomains", "pc")

    @chk ccall(
               (:PCGASMSetUseDMSubdomains, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	ksp::KSP = PCGalerkinGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` object in the `PCGALERKIN`

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `ksp` - the `KSP` object

Level: intermediate

See also: `PC`, `PCCreate()`, `PCSetType()`, `PCType`, `PCGALERKIN`,
`PCGalerkinSetRestriction()`, `PCGalerkinSetInterpolation()`, `PCGalerkinSetComputeSubmatrix()`

# External Links
$(_doc_external("PC/PCGalerkinGetKSP"))
"""
function PCGalerkinGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGalerkinGetKSP, (petsclib, pc)))
end

@for_petsc function PCGalerkinGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGalerkinGetKSP", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCGalerkinGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	PCGalerkinSetComputeSubmatrix(petsclib::PetscLibType, pc::AbstractPC, computeAsub::external, ctx::Ptr{Cvoid}) 
Provide a routine that will be called to compute the Galerkin submatrix

Logically Collective

Input Parameters:
- `pc`          - the preconditioner context
- `computeAsub` - routine that computes the submatrix from the global matrix
- `ctx`         - context used by the routine, or `NULL`

Calling sequence of `computeAsub`:
- `pc`  - the `PCGALERKIN` preconditioner
- `A`   - the matrix in the `PCGALERKIN`
- `Ap`  - the computed submatrix from any previous computation, if `NULL` it has not previously been computed
- `cAp` - the submatrix computed by this routine
- `ctx` - optional user-defined function context

Level: intermediate

See also: `PC`, `PCCreate()`, `PCSetType()`, `PCType`, `PCGALERKIN`,
`PCGalerkinSetRestriction()`, `PCGalerkinSetInterpolation()`, `PCGalerkinGetKSP()`

# External Links
$(_doc_external("PC/PCGalerkinSetComputeSubmatrix"))
"""
function PCGalerkinSetComputeSubmatrix(petsclib::PetscLibType, pc::AbstractPC, computeAsub::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCGalerkinSetComputeSubmatrix, (petsclib, pc, computeAsub, ctx)))
end

@for_petsc function PCGalerkinSetComputeSubmatrix(petsclib::$UnionPetscLib, pc::AbstractPC, computeAsub::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCGalerkinSetComputeSubmatrix, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, computeAsub, ctx,
              )


	return nothing
end 

"""
	PCGalerkinSetInterpolation(petsclib::PetscLibType, pc::AbstractPC, P::AbstractPetscMat) 
Sets the interpolation operator for the `PCGALERKIN` preconditioner

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `P`  - the interpolation operator

Level: intermediate

See also: `PC`, `PCCreate()`, `PCSetType()`, `PCType`, `PCGALERKIN`,
`PCGalerkinSetRestriction()`, `PCGalerkinGetKSP()`

# External Links
$(_doc_external("PC/PCGalerkinSetInterpolation"))
"""
function PCGalerkinSetInterpolation(petsclib::PetscLibType, pc::AbstractPC, P::AbstractPetscMat)
    throw(MethodError(PCGalerkinSetInterpolation, (petsclib, pc, P)))
end

@for_petsc function PCGalerkinSetInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, P::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGalerkinSetInterpolation", "pc")

    @chk ccall(
               (:PCGalerkinSetInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, P,
              )


	return nothing
end 

"""
	PCGalerkinSetRestriction(petsclib::PetscLibType, pc::AbstractPC, R::AbstractPetscMat) 
Sets the restriction operator for the `PCGALERKIN` preconditioner

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `R`  - the restriction operator

Level: intermediate

See also: `PC`, `PCCreate()`, `PCSetType()`, `PCType`, `PCGALERKIN`,
`PCGalerkinSetInterpolation()`, `PCGalerkinGetKSP()`

# External Links
$(_doc_external("PC/PCGalerkinSetRestriction"))
"""
function PCGalerkinSetRestriction(petsclib::PetscLibType, pc::AbstractPC, R::AbstractPetscMat)
    throw(MethodError(PCGalerkinSetRestriction, (petsclib, pc, R)))
end

@for_petsc function PCGalerkinSetRestriction(petsclib::$UnionPetscLib, pc::AbstractPC, R::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGalerkinSetRestriction", "pc")

    @chk ccall(
               (:PCGalerkinSetRestriction, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, R,
              )


	return nothing
end 

"""
	ctx::Ptr{Cvoid} = PCGetApplicationContext(petsclib::PetscLibType, pc::AbstractPC) 
Gets the user-defined context for the preconditioner set with `PCSetApplicationContext()`

Not Collective

Input Parameter:
- `pc` - `PC` context

Output Parameter:
- `ctx` - application context

Level: intermediate

See also: `PC`, `PCSetApplicationContext()`, `KSPSetApplicationContext()`, `KSPGetApplicationContext()`

# External Links
$(_doc_external("PC/PCGetApplicationContext"))
"""
function PCGetApplicationContext(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetApplicationContext, (petsclib, pc)))
end

@for_petsc function PCGetApplicationContext(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetApplicationContext", "pc")
	ctx_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:PCGetApplicationContext, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, ctx_,
              )

	ctx = ctx_[]

	return ctx
end 

"""
	num_levels::PetscInt,coarseOperators::Vector{PetscMat} = PCGetCoarseOperators(petsclib::PetscLibType, pc::AbstractPC) 
Gets coarse operator matrices for all levels (except the finest level)

Logically Collective

Input Parameter:
- `pc` - the precondition context

Output Parameters:
- `num_levels`      - the number of levels
- `coarseOperators` - the coarse operator matrices (size of `num_levels`-1)

Level: advanced

See also: `PC`, `PCMG`, `PCMGGetRestriction()`, `PCMGSetInterpolation()`, `PCMGGetRScale()`, `PCMGGetInterpolation()`, `PCGetInterpolations()`

# External Links
$(_doc_external("PC/PCGetCoarseOperators"))
"""
function PCGetCoarseOperators(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetCoarseOperators, (petsclib, pc)))
end

@for_petsc function PCGetCoarseOperators(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetCoarseOperators", "pc")
	num_levels_ = Ref{$PetscInt}()
	coarseOperators_ = Ref{Ptr{CMat}}()

    @chk ccall(
               (:PCGetCoarseOperators, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CMat}}),
               pc, num_levels_, coarseOperators_,
              )

	num_levels = num_levels_[]
	coarseOperators = coarseOperators_[] == C_NULL ? PetscMat{$PetscLib, $PetscScalar}[] : [PetscMat(p, petsclib) for p in unsafe_wrap(Array, coarseOperators_[], num_levels - 1; own = false)]
	coarseOperators_[] == C_NULL || PetscFree(petsclib, coarseOperators_[])

	return num_levels,coarseOperators
end 

"""
	dm::PetscDM = PCGetDM(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `DM` that may be used by some preconditioners

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `dm` - the `DM`

Level: intermediate

See also: `PC`, `DM`, `PCSetDM()`, `KSPSetDM()`, `KSPGetDM()`

# External Links
$(_doc_external("PC/PCGetDM"))
"""
function PCGetDM(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetDM, (petsclib, pc)))
end

@for_petsc function PCGetDM(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetDM", "pc")
	dm_ = Ref{CDM}()

    @chk ccall(
               (:PCGetDM, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CDM}),
               pc, dm_,
              )

	dm = PetscDM(dm_[], petsclib; own = false)

	return dm
end 

"""
	flag::PetscBool = PCGetDiagonalScale(petsclib::PetscLibType, pc::AbstractPC) 
Indicates if the preconditioner applies an additional left and right
scaling as needed by certain time-stepping codes.

Logically Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `flag` - `PETSC_TRUE` if it applies the scaling

Level: developer

See also: `PC`, `PCCreate()`, `PCSetUp()`, `PCDiagonalScaleLeft()`, `PCDiagonalScaleRight()`, `PCSetDiagonalScale()`

# External Links
$(_doc_external("PC/PCGetDiagonalScale"))
"""
function PCGetDiagonalScale(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetDiagonalScale, (petsclib, pc)))
end

@for_petsc function PCGetDiagonalScale(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetDiagonalScale", "pc")
	flag_ = Ref{PetscBool}()

    @chk ccall(
               (:PCGetDiagonalScale, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flag_,
              )

	flag = flag_[]

	return flag
end 

"""
	reason::PCFailedReason = PCGetFailedReason(petsclib::PetscLibType, pc::AbstractPC) 
Gets the reason a `PCSetUp()` failed or `PC_NOERROR` if it did not fail

Not Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `reason` - the reason it failed

Level: advanced

See also: `PC`, `PCCreate()`, `PCApply()`, `PCDestroy()`, `PCSetFailedReason()`, `PCFailedReason`

# External Links
$(_doc_external("PC/PCGetFailedReason"))
"""
function PCGetFailedReason(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetFailedReason, (petsclib, pc)))
end

@for_petsc function PCGetFailedReason(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetFailedReason", "pc")
	reason_ = Ref{PCFailedReason}()

    @chk ccall(
               (:PCGetFailedReason, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCFailedReason}),
               pc, reason_,
              )

	reason = reason_[]

	return reason
end 

"""
	num_levels::PetscInt,interpolations::Vector{PetscMat} = PCGetInterpolations(petsclib::PetscLibType, pc::AbstractPC) 
Gets interpolation matrices for all levels (except level 0)

Logically Collective

Input Parameter:
- `pc` - the precondition context

Output Parameters:
- `num_levels`     - the number of levels
- `interpolations` - the interpolation matrices (size of `num_levels`-1)

Level: advanced

See also: `PC`, `PCMG`, `PCMGGetRestriction()`, `PCMGSetInterpolation()`, `PCMGGetInterpolation()`, `PCGetCoarseOperators()`

# External Links
$(_doc_external("PC/PCGetInterpolations"))
"""
function PCGetInterpolations(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetInterpolations, (petsclib, pc)))
end

@for_petsc function PCGetInterpolations(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetInterpolations", "pc")
	num_levels_ = Ref{$PetscInt}()
	interpolations_ = Ref{Ptr{CMat}}()

    @chk ccall(
               (:PCGetInterpolations, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CMat}}),
               pc, num_levels_, interpolations_,
              )

	num_levels = num_levels_[]
	interpolations = interpolations_[] == C_NULL ? PetscMat{$PetscLib, $PetscScalar}[] : [PetscMat(p, petsclib) for p in unsafe_wrap(Array, interpolations_[], num_levels - 1; own = false)]
	interpolations_[] == C_NULL || PetscFree(petsclib, interpolations_[])

	return num_levels,interpolations
end 

"""
	level::PetscInt = PCGetKSPNestLevel(petsclib::PetscLibType, pc::AbstractPC) 
gets the amount of nesting the `KSP` that contains this `PC` has

Not Collective

Input Parameter:
- `pc` - the `PC`

Output Parameter:
- `level` - the nest level

Level: developer

See also: `KSPSetUp()`, `KSPSolve()`, `KSPDestroy()`, `KSP`, `KSPGMRES`, `KSPType`, `KSPSetNestLevel()`, `PCSetKSPNestLevel()`, `KSPGetNestLevel()`

# External Links
$(_doc_external("PC/PCGetKSPNestLevel"))
"""
function PCGetKSPNestLevel(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetKSPNestLevel, (petsclib, pc)))
end

@for_petsc function PCGetKSPNestLevel(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetKSPNestLevel", "pc")
	level_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCGetKSPNestLevel, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}),
               pc, level_,
              )

	level = level_[]

	return level
end 

"""
	Amat::PetscMat,Pmat::PetscMat = PCGetOperators(petsclib::PetscLibType, pc::AbstractPC) 
Gets the matrix associated with the linear system and
possibly a different one which is used to construct the preconditioner.

Not Collective, though parallel `Mat`s are returned if `pc` is parallel

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameters:
- `Amat` - the matrix defining the linear system
- `Pmat` - the matrix from which the preconditioner is constructed, usually the same as Amat.

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPGetOperators()`, `KSPSetOperators()`, `PCGetOperatorsSet()`

# External Links
$(_doc_external("PC/PCGetOperators"))
"""
function PCGetOperators(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetOperators, (petsclib, pc)))
end

@for_petsc function PCGetOperators(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetOperators", "pc")
	Amat_ = Ref{CMat}()
	Pmat_ = Ref{CMat}()

    @chk ccall(
               (:PCGetOperators, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}, Ptr{CMat}),
               pc, Amat_, Pmat_,
              )

	Amat = PetscMat(Amat_[], petsclib; own = false)
	Pmat = PetscMat(Pmat_[], petsclib; own = false)

	return Amat,Pmat
end 

"""
	mat::PetscBool,pmat::PetscBool = PCGetOperatorsSet(petsclib::PetscLibType, pc::AbstractPC) 
Determines if the matrix associated with the linear system and
possibly a different one associated with the preconditioner have been set in the `PC`.

Not Collective, though the results on all processes should be the same

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameters:
- `mat`  - the matrix associated with the linear system was set
- `pmat` - matrix associated with the preconditioner was set, usually the same

Level: intermediate

See also: `PC`, `PCSetOperators()`, `KSPGetOperators()`, `KSPSetOperators()`, `PCGetOperators()`

# External Links
$(_doc_external("PC/PCGetOperatorsSet"))
"""
function PCGetOperatorsSet(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetOperatorsSet, (petsclib, pc)))
end

@for_petsc function PCGetOperatorsSet(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetOperatorsSet", "pc")
	mat_ = Ref{PetscBool}()
	pmat_ = Ref{PetscBool}()

    @chk ccall(
               (:PCGetOperatorsSet, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}, Ptr{PetscBool}),
               pc, mat_, pmat_,
              )

	mat = mat_[]
	pmat = pmat_[]

	return mat,pmat
end 

"""
	prefix::String = PCGetOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC) 
Gets the prefix used for searching for all
`PC` options in the database.

Not Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `prefix` - pointer to the prefix string used, is returned

Level: advanced

See also: `PC`, `PCSetFromOptions()`, `PCSetOptionsPrefix()`, `PCAppendOptionsPrefix()`

# External Links
$(_doc_external("PC/PCGetOptionsPrefix"))
"""
function PCGetOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetOptionsPrefix, (petsclib, pc)))
end

@for_petsc function PCGetOptionsPrefix(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetOptionsPrefix", "pc")
	prefix_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:PCGetOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{Cchar}}),
               pc, prefix_,
              )

	prefix = prefix_[] == C_NULL ? "" : unsafe_string(prefix_[])

	return prefix
end 

"""
	flag::PetscBool = PCGetReusePreconditioner(petsclib::PetscLibType, pc::AbstractPC) 
Determines if the `PC` reuses the current preconditioner even if the operator in the preconditioner has changed.

Not Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `flag` - `PETSC_TRUE` do not compute a new preconditioner, `PETSC_FALSE` do compute a new preconditioner

Level: intermediate

See also: `PC`, `PCGetOperators()`, `MatZeroEntries()`, `PCSetReusePreconditioner()`

# External Links
$(_doc_external("PC/PCGetReusePreconditioner"))
"""
function PCGetReusePreconditioner(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetReusePreconditioner, (petsclib, pc)))
end

@for_petsc function PCGetReusePreconditioner(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetReusePreconditioner", "pc")
	flag_ = Ref{PetscBool}()

    @chk ccall(
               (:PCGetReusePreconditioner, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flag_,
              )

	flag = flag_[]

	return flag
end 

"""
	type::String = PCGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `PCType` (as a string) from the `PC`
context.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - name of preconditioner method

Level: intermediate

See also: `PC`, `PCType`, `PCSetType()`, `PetscObjectTypeCompare()`, `PetscObjectTypeCompareAny()`

# External Links
$(_doc_external("PC/PCGetType"))
"""
function PCGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetType, (petsclib, pc)))
end

@for_petsc function PCGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetType", "pc")
	type_ = Ref{PCType}()

    @chk ccall(
               (:PCGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCType}),
               pc, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	flg::PetscBool = PCGetUseAmat(petsclib::PetscLibType, pc::AbstractPC) 
Gets the flag that indicates that when the preconditioner needs to apply (part of) the
operator during the preconditioning process it applies the `Amat` provided to `TSSetRHSJacobian()`,
`TSSetIJacobian()`, `SNESSetJacobian()`, `KSPSetOperators()` or `PCSetOperators()` not the `Pmat`.

Logically Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Output Parameter:
- `flg` - `PETSC_TRUE` to use the `Amat`, `PETSC_FALSE` to use the `Pmat`

Level: intermediate

See also: `PC`, `PCSetUseAmat()`, `PCBJACOBI`, `PCMG`, `PCFIELDSPLIT`, `PCCOMPOSITE`

# External Links
$(_doc_external("PC/PCGetUseAmat"))
"""
function PCGetUseAmat(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCGetUseAmat, (petsclib, pc)))
end

@for_petsc function PCGetUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCGetUseAmat", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCGetUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	PCHMGSetCoarseningComponent(petsclib::PetscLibType, pc::AbstractPC, component::PetscInt) 
Set which component of the PDE is used for the subspace-based coarsening algorithm in the preconditioner `PCHMG`

Logically Collective

Input Parameters:
- `pc`        - the `PCHMG` context
- `component` - which component `PC` will coarsen

Options Database Key:
- `-pc_hmg_coarsening_component i` - Which component is chosen for the subspace-based coarsening algorithm

Level: beginner

See also: `PCHMG`, `PCType`, `PCGAMG`, `PCHMGSetReuseInterpolation()`, `PCHMGSetUseSubspaceCoarsening()`, `PCHMGSetInnerPCType()`

# External Links
$(_doc_external("PC/PCHMGSetCoarseningComponent"))
"""
function PCHMGSetCoarseningComponent(petsclib::PetscLibType, pc::AbstractPC, component::Integer)
    throw(MethodError(PCHMGSetCoarseningComponent, (petsclib, pc, component)))
end

@for_petsc function PCHMGSetCoarseningComponent(petsclib::$UnionPetscLib, pc::AbstractPC, component::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHMGSetCoarseningComponent", "pc")

    @chk ccall(
               (:PCHMGSetCoarseningComponent, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, component,
              )


	return nothing
end 

"""
	PCHMGSetInnerPCType(petsclib::PetscLibType, pc::AbstractPC, type::String) 
Set an inner `PC` type to be used in the `PCHMG` preconditioner. That is the method used to compute
the hierarchy of restriction operators.

Logically Collective

Input Parameters:
- `pc`   - the `PCHMG` context
- `type` - `PCHYPRE` or `PCGAMG` coarsening algorithm

Options Database Key:
- `-hmg_inner_pc_type (hypre|gamg)` - What method is used to coarsen matrix

Level: beginner

See also: `PCHMG`, `PCType`, `PCHMGSetReuseInterpolation()`, `PCHMGSetUseSubspaceCoarsening()`, `PCHMGSetCoarseningComponent()`

# External Links
$(_doc_external("PC/PCHMGSetInnerPCType"))
"""
function PCHMGSetInnerPCType(petsclib::PetscLibType, pc::AbstractPC, type::String)
    throw(MethodError(PCHMGSetInnerPCType, (petsclib, pc, type)))
end

@for_petsc function PCHMGSetInnerPCType(petsclib::$UnionPetscLib, pc::AbstractPC, type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHMGSetInnerPCType", "pc")

    @chk ccall(
               (:PCHMGSetInnerPCType, $petsc_library),
               PetscErrorCode,
               (CPC, PCType),
               pc, type,
              )


	return nothing
end 

"""
	PCHMGSetReuseInterpolation(petsclib::PetscLibType, pc::AbstractPC, reuse::PetscBool) 
Reuse the interpolation matrices in `PCHMG` after changing the matrices numerical values

Logically Collective

Input Parameters:
- `pc`    - the `PCHMG` context
- `reuse` - `PETSC_TRUE` indicates that `PCHMG` will reuse the interpolations

Options Database Key:
- `-pc_hmg_reuse_interpolation (true|false)` - Whether or not to reuse the interpolations. If true, it potentially save the compute time.

Level: beginner

See also: `PCHMG`, `PCGAMG`, `PCHMGSetUseSubspaceCoarsening()`, `PCHMGSetCoarseningComponent()`, `PCHMGSetInnerPCType()`

# External Links
$(_doc_external("PC/PCHMGSetReuseInterpolation"))
"""
function PCHMGSetReuseInterpolation(petsclib::PetscLibType, pc::AbstractPC, reuse::PetscBool)
    throw(MethodError(PCHMGSetReuseInterpolation, (petsclib, pc, reuse)))
end

@for_petsc function PCHMGSetReuseInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, reuse::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHMGSetReuseInterpolation", "pc")

    @chk ccall(
               (:PCHMGSetReuseInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, reuse,
              )


	return nothing
end 

"""
	PCHMGSetUseSubspaceCoarsening(petsclib::PetscLibType, pc::AbstractPC, subspace::PetscBool) 
Use subspace coarsening in `PCHMG`

Logically Collective

Input Parameters:
- `pc`       - the `PCHMG` context
- `subspace` - `PETSC_TRUE` indicates that `PCHMG` will use the subspace coarsening

Options Database Key:
- `-pc_hmg_use_subspace_coarsening  (true|false)` - Whether or not to use subspace coarsening (that is, coarsen a submatrix).

Level: beginner

See also: `PCHMG`, `PCHMGSetReuseInterpolation()`, `PCHMGSetCoarseningComponent()`, `PCHMGSetInnerPCType()`

# External Links
$(_doc_external("PC/PCHMGSetUseSubspaceCoarsening"))
"""
function PCHMGSetUseSubspaceCoarsening(petsclib::PetscLibType, pc::AbstractPC, subspace::PetscBool)
    throw(MethodError(PCHMGSetUseSubspaceCoarsening, (petsclib, pc, subspace)))
end

@for_petsc function PCHMGSetUseSubspaceCoarsening(petsclib::$UnionPetscLib, pc::AbstractPC, subspace::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHMGSetUseSubspaceCoarsening", "pc")

    @chk ccall(
               (:PCHMGSetUseSubspaceCoarsening, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, subspace,
              )


	return nothing
end 

"""
	PCHMGUseMatMAIJ(petsclib::PetscLibType, pc::AbstractPC, usematmaij::PetscBool) 
Set a flag that indicates if or not to use `MATMAIJ` for the interpolation matrices to save memory

Logically Collective

Input Parameters:
- `pc`         - the `PCHMG` context
- `usematmaij` - `PETSC_TRUE` (default) to use `MATMAIJ` for interpolations.

Options Database Key:
- `-pc_hmg_use_matmaij (true|false)` - use `MATMAIJ` for interpolations

Level: beginner

See also: `PCHMG`, `PCType`, `PCGAMG`

# External Links
$(_doc_external("PC/PCHMGUseMatMAIJ"))
"""
function PCHMGUseMatMAIJ(petsclib::PetscLibType, pc::AbstractPC, usematmaij::PetscBool)
    throw(MethodError(PCHMGUseMatMAIJ, (petsclib, pc, usematmaij)))
end

@for_petsc function PCHMGUseMatMAIJ(petsclib::$UnionPetscLib, pc::AbstractPC, usematmaij::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHMGUseMatMAIJ", "pc")

    @chk ccall(
               (:PCHMGUseMatMAIJ, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, usematmaij,
              )


	return nothing
end 

"""
	PCHPDDMFinalizePackage(petsclib::PetscLibType) 

# External Links
$(_doc_external("KSP/PCHPDDMFinalizePackage"))
"""
function PCHPDDMFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(PCHPDDMFinalizePackage, (petsclib, )))
end

@for_petsc function PCHPDDMFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCHPDDMFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	type::PCHPDDMCoarseCorrectionType = PCHPDDMGetCoarseCorrectionType(petsclib::PetscLibType, pc::AbstractPC) 

# External Links
$(_doc_external("KSP/PCHPDDMGetCoarseCorrectionType"))
"""
function PCHPDDMGetCoarseCorrectionType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCHPDDMGetCoarseCorrectionType, (petsclib, pc)))
end

@for_petsc function PCHPDDMGetCoarseCorrectionType(petsclib::$UnionPetscLib, pc::AbstractPC )
	type_ = Ref{PCHPDDMCoarseCorrectionType}()

    @chk ccall(
               (:PCHPDDMGetCoarseCorrectionType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCHPDDMCoarseCorrectionType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	gc::PetscReal,oc::PetscReal = PCHPDDMGetComplexities(petsclib::PetscLibType, pc::AbstractPC) 

# External Links
$(_doc_external("KSP/PCHPDDMGetComplexities"))
"""
function PCHPDDMGetComplexities(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCHPDDMGetComplexities, (petsclib, pc)))
end

@for_petsc function PCHPDDMGetComplexities(petsclib::$UnionPetscLib, pc::AbstractPC )
	gc_ = Ref{$PetscReal}()
	oc_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCHPDDMGetComplexities, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}, Ptr{$PetscReal}),
               pc, gc_, oc_,
              )

	gc = gc_[]
	oc = oc_[]

	return gc,oc
end 

"""
	share::PetscBool = PCHPDDMGetSTShareSubKSP(petsclib::PetscLibType, pc::AbstractPC) 

# External Links
$(_doc_external("KSP/PCHPDDMGetSTShareSubKSP"))
"""
function PCHPDDMGetSTShareSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCHPDDMGetSTShareSubKSP, (petsclib, pc)))
end

@for_petsc function PCHPDDMGetSTShareSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	share_ = Ref{PetscBool}()

    @chk ccall(
               (:PCHPDDMGetSTShareSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, share_,
              )

	share = share_[]

	return share
end 

"""
	PCHPDDMHasNeumannMat(petsclib::PetscLibType, pc::AbstractPC, has::PetscBool) 

# External Links
$(_doc_external("KSP/PCHPDDMHasNeumannMat"))
"""
function PCHPDDMHasNeumannMat(petsclib::PetscLibType, pc::AbstractPC, has::PetscBool)
    throw(MethodError(PCHPDDMHasNeumannMat, (petsclib, pc, has)))
end

@for_petsc function PCHPDDMHasNeumannMat(petsclib::$UnionPetscLib, pc::AbstractPC, has::PetscBool )

    @chk ccall(
               (:PCHPDDMHasNeumannMat, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, has,
              )


	return nothing
end 

"""
	PCHPDDMInitializePackage(petsclib::PetscLibType) 

# External Links
$(_doc_external("KSP/PCHPDDMInitializePackage"))
"""
function PCHPDDMInitializePackage(petsclib::PetscLibType)
    throw(MethodError(PCHPDDMInitializePackage, (petsclib, )))
end

@for_petsc function PCHPDDMInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCHPDDMInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCHPDDMSetAuxiliaryMat(petsclib::PetscLibType, pc::AbstractPC, is::AbstractIS, A::AbstractPetscMat, setup::external, ctx::Ptr{Cvoid}) 

# External Links
$(_doc_external("KSP/PCHPDDMSetAuxiliaryMat"))
"""
function PCHPDDMSetAuxiliaryMat(petsclib::PetscLibType, pc::AbstractPC, is::AbstractIS, A::AbstractPetscMat, setup::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCHPDDMSetAuxiliaryMat, (petsclib, pc, is, A, setup, ctx)))
end

@for_petsc function PCHPDDMSetAuxiliaryMat(petsclib::$UnionPetscLib, pc::AbstractPC, is::AbstractIS, A::AbstractPetscMat, setup::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCHPDDMSetAuxiliaryMat, $petsc_library),
               PetscErrorCode,
               (CPC, CIS, CMat, external, Ptr{Cvoid}),
               pc, is, A, setup, ctx,
              )


	return nothing
end 

"""
	PCHPDDMSetCoarseCorrectionType(petsclib::PetscLibType, pc::AbstractPC, type::PCHPDDMCoarseCorrectionType) 

# External Links
$(_doc_external("KSP/PCHPDDMSetCoarseCorrectionType"))
"""
function PCHPDDMSetCoarseCorrectionType(petsclib::PetscLibType, pc::AbstractPC, type::PCHPDDMCoarseCorrectionType)
    throw(MethodError(PCHPDDMSetCoarseCorrectionType, (petsclib, pc, type)))
end

@for_petsc function PCHPDDMSetCoarseCorrectionType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCHPDDMCoarseCorrectionType )

    @chk ccall(
               (:PCHPDDMSetCoarseCorrectionType, $petsc_library),
               PetscErrorCode,
               (CPC, PCHPDDMCoarseCorrectionType),
               pc, type,
              )


	return nothing
end 

"""
	PCHPDDMSetDeflationMat(petsclib::PetscLibType, pc::AbstractPC, is::AbstractIS, U::AbstractPetscMat) 

# External Links
$(_doc_external("KSP/PCHPDDMSetDeflationMat"))
"""
function PCHPDDMSetDeflationMat(petsclib::PetscLibType, pc::AbstractPC, is::AbstractIS, U::AbstractPetscMat)
    throw(MethodError(PCHPDDMSetDeflationMat, (petsclib, pc, is, U)))
end

@for_petsc function PCHPDDMSetDeflationMat(petsclib::$UnionPetscLib, pc::AbstractPC, is::AbstractIS, U::AbstractPetscMat )

    @chk ccall(
               (:PCHPDDMSetDeflationMat, $petsc_library),
               PetscErrorCode,
               (CPC, CIS, CMat),
               pc, is, U,
              )


	return nothing
end 

"""
	PCHPDDMSetRHSMat(petsclib::PetscLibType, pc::AbstractPC, B::AbstractPetscMat) 

# External Links
$(_doc_external("KSP/PCHPDDMSetRHSMat"))
"""
function PCHPDDMSetRHSMat(petsclib::PetscLibType, pc::AbstractPC, B::AbstractPetscMat)
    throw(MethodError(PCHPDDMSetRHSMat, (petsclib, pc, B)))
end

@for_petsc function PCHPDDMSetRHSMat(petsclib::$UnionPetscLib, pc::AbstractPC, B::AbstractPetscMat )

    @chk ccall(
               (:PCHPDDMSetRHSMat, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, B,
              )


	return nothing
end 

"""
	PCHPDDMSetSTShareSubKSP(petsclib::PetscLibType, pc::AbstractPC, share::PetscBool) 

# External Links
$(_doc_external("KSP/PCHPDDMSetSTShareSubKSP"))
"""
function PCHPDDMSetSTShareSubKSP(petsclib::PetscLibType, pc::AbstractPC, share::PetscBool)
    throw(MethodError(PCHPDDMSetSTShareSubKSP, (petsclib, pc, share)))
end

@for_petsc function PCHPDDMSetSTShareSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC, share::PetscBool )

    @chk ccall(
               (:PCHPDDMSetSTShareSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, share,
              )


	return nothing
end 

"""
	PCHYPREAMSSetInteriorNodes(petsclib::PetscLibType, pc::AbstractPC, interior::AbstractPetscVec) 
Set the list of interior nodes to a zero-conductivity region for `PCHYPRE` of type AMS

Collective

Input Parameters:
- `pc`       - the preconditioning context
- `interior` - vector. node is interior if its entry in the array is 1.0.

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteGradient()`, `PCHYPRESetDiscreteCurl()`, `PCHYPRESetAlphaPoissonMatrix()`

# External Links
$(_doc_external("PC/PCHYPREAMSSetInteriorNodes"))
"""
function PCHYPREAMSSetInteriorNodes(petsclib::PetscLibType, pc::AbstractPC, interior::AbstractPetscVec)
    throw(MethodError(PCHYPREAMSSetInteriorNodes, (petsclib, pc, interior)))
end

@for_petsc function PCHYPREAMSSetInteriorNodes(petsclib::$UnionPetscLib, pc::AbstractPC, interior::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPREAMSSetInteriorNodes", "pc")
	interior.ptr == C_NULL && throw_null_handle(interior, "PCHYPREAMSSetInteriorNodes", "interior")

    @chk ccall(
               (:PCHYPREAMSSetInteriorNodes, $petsc_library),
               PetscErrorCode,
               (CPC, CVec),
               pc, interior,
              )


	return nothing
end 

"""
	n_per_level::Ptr{PetscInt},CFMarkers::Ptr{PetscBT} = PCHYPREGetCFMarkers(petsclib::PetscLibType, pc::AbstractPC) 
Gets CF marker arrays for all levels (except the finest level)

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `n_per_level` - the number of nodes per level (size of `num_levels`)
- `CFMarkers`   - the Coarse/Fine Boolean arrays (size of `num_levels` - 1)

Level: advanced

See also: `PC`, `PCMG`, `PCMGGetRestriction()`, `PCMGSetInterpolation()`, `PCMGGetRScale()`, `PCMGGetInterpolation()`, `PCGetInterpolations()`

# External Links
$(_doc_external("PC/PCHYPREGetCFMarkers"))
"""
function PCHYPREGetCFMarkers(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCHYPREGetCFMarkers, (petsclib, pc)))
end

@for_petsc function PCHYPREGetCFMarkers(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPREGetCFMarkers", "pc")
	n_per_level_ = Ref{Ptr{$PetscInt}}()
	CFMarkers_ = Ref{Ptr{PetscBT}}()

    @chk ccall(
               (:PCHYPREGetCFMarkers, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{$PetscInt}}, Ptr{Ptr{PetscBT}}),
               pc, n_per_level_, CFMarkers_,
              )

	n_per_level = n_per_level_[]
	CFMarkers = CFMarkers_[]

	return n_per_level,CFMarkers
end 

"""
	name::String = PCHYPREGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets which hypre preconditioner you are using

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `name` - either euclid, ilu, pilut, parasails, boomeramg, ams, or ads

Level: intermediate

See also: `PCCreate()`, `PCHYPRESetType()`, `PCType`, `PC`, `PCHYPRE`

# External Links
$(_doc_external("PC/PCHYPREGetType"))
"""
function PCHYPREGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCHYPREGetType, (petsclib, pc)))
end

@for_petsc function PCHYPREGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPREGetType", "pc")
	name_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:PCHYPREGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{Cchar}}),
               pc, name_,
              )

	name = name_[] == C_NULL ? "" : unsafe_string(name_[])

	return name
end 

"""
	PCHYPRESetAlphaPoissonMatrix(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat) 
Set the vector Poisson matrix for `PCHYPRE` of type AMS

Collective

Input Parameters:
- `pc` - the preconditioning context
- `A`  - the matrix

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteGradient()`, `PCHYPRESetDiscreteCurl()`, `PCHYPRESetBetaPoissonMatrix()`

# External Links
$(_doc_external("PC/PCHYPRESetAlphaPoissonMatrix"))
"""
function PCHYPRESetAlphaPoissonMatrix(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat)
    throw(MethodError(PCHYPRESetAlphaPoissonMatrix, (petsclib, pc, A)))
end

@for_petsc function PCHYPRESetAlphaPoissonMatrix(petsclib::$UnionPetscLib, pc::AbstractPC, A::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetAlphaPoissonMatrix", "pc")
	A.ptr == C_NULL && throw_null_handle(A, "PCHYPRESetAlphaPoissonMatrix", "A")

    @chk ccall(
               (:PCHYPRESetAlphaPoissonMatrix, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, A,
              )


	return nothing
end 

"""
	PCHYPRESetBetaPoissonMatrix(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat) 
Set the Poisson matrix for `PCHYPRE` of type AMS

Collective

Input Parameters:
- `pc` - the preconditioning context
- `A`  - the matrix, or `NULL` to turn it off

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteGradient()`, `PCHYPRESetDiscreteCurl()`, `PCHYPRESetAlphaPoissonMatrix()`

# External Links
$(_doc_external("PC/PCHYPRESetBetaPoissonMatrix"))
"""
function PCHYPRESetBetaPoissonMatrix(petsclib::PetscLibType, pc::AbstractPC, A::AbstractPetscMat)
    throw(MethodError(PCHYPRESetBetaPoissonMatrix, (petsclib, pc, A)))
end

@for_petsc function PCHYPRESetBetaPoissonMatrix(petsclib::$UnionPetscLib, pc::AbstractPC, A::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetBetaPoissonMatrix", "pc")

    @chk ccall(
               (:PCHYPRESetBetaPoissonMatrix, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, A,
              )


	return nothing
end 

"""
	PCHYPRESetDiscreteCurl(petsclib::PetscLibType, pc::AbstractPC, C::AbstractPetscMat) 
Set the discrete curl matrix for `PCHYPRE` type of ADS

Collective

Input Parameters:
- `pc` - the preconditioning context
- `C`  - the discrete curl

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteGradient()`

# External Links
$(_doc_external("PC/PCHYPRESetDiscreteCurl"))
"""
function PCHYPRESetDiscreteCurl(petsclib::PetscLibType, pc::AbstractPC, C::AbstractPetscMat)
    throw(MethodError(PCHYPRESetDiscreteCurl, (petsclib, pc, C)))
end

@for_petsc function PCHYPRESetDiscreteCurl(petsclib::$UnionPetscLib, pc::AbstractPC, C::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetDiscreteCurl", "pc")
	C.ptr == C_NULL && throw_null_handle(C, "PCHYPRESetDiscreteCurl", "C")

    @chk ccall(
               (:PCHYPRESetDiscreteCurl, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, C,
              )


	return nothing
end 

"""
	PCHYPRESetDiscreteGradient(petsclib::PetscLibType, pc::AbstractPC, G::AbstractPetscMat) 
Set the discrete gradient matrix for `PCHYPRE` type of AMS or ADS

Collective

Input Parameters:
- `pc` - the preconditioning context
- `G`  - the discrete gradient

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteCurl()`

# External Links
$(_doc_external("PC/PCHYPRESetDiscreteGradient"))
"""
function PCHYPRESetDiscreteGradient(petsclib::PetscLibType, pc::AbstractPC, G::AbstractPetscMat)
    throw(MethodError(PCHYPRESetDiscreteGradient, (petsclib, pc, G)))
end

@for_petsc function PCHYPRESetDiscreteGradient(petsclib::$UnionPetscLib, pc::AbstractPC, G::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetDiscreteGradient", "pc")
	G.ptr == C_NULL && throw_null_handle(G, "PCHYPRESetDiscreteGradient", "G")

    @chk ccall(
               (:PCHYPRESetDiscreteGradient, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, G,
              )


	return nothing
end 

"""
	PCHYPRESetEdgeConstantVectors(petsclib::PetscLibType, pc::AbstractPC, ozz::AbstractPetscVec, zoz::AbstractPetscVec, zzo::AbstractPetscVec) 
Set the representation of the constant vector fields in the edge element basis for `PCHYPRE` of type AMS

Collective

Input Parameters:
- `pc`  - the preconditioning context
- `ozz` - vector representing (1,0,0) (or (1,0) in 2D)
- `zoz` - vector representing (0,1,0) (or (0,1) in 2D)
- `zzo` - vector representing (0,0,1) (use NULL in 2D)

Level: intermediate

See also: `PCHYPRE`, `PCHYPRESetDiscreteGradient()`, `PCHYPRESetDiscreteCurl()`, `PCHYPRESetAlphaPoissonMatrix()`

# External Links
$(_doc_external("PC/PCHYPRESetEdgeConstantVectors"))
"""
function PCHYPRESetEdgeConstantVectors(petsclib::PetscLibType, pc::AbstractPC, ozz::AbstractPetscVec, zoz::AbstractPetscVec, zzo::AbstractPetscVec)
    throw(MethodError(PCHYPRESetEdgeConstantVectors, (petsclib, pc, ozz, zoz, zzo)))
end

@for_petsc function PCHYPRESetEdgeConstantVectors(petsclib::$UnionPetscLib, pc::AbstractPC, ozz::AbstractPetscVec, zoz::AbstractPetscVec, zzo::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetEdgeConstantVectors", "pc")
	ozz.ptr == C_NULL && throw_null_handle(ozz, "PCHYPRESetEdgeConstantVectors", "ozz")
	zoz.ptr == C_NULL && throw_null_handle(zoz, "PCHYPRESetEdgeConstantVectors", "zoz")

    @chk ccall(
               (:PCHYPRESetEdgeConstantVectors, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec, CVec),
               pc, ozz, zoz, zzo,
              )


	return nothing
end 

"""
	PCHYPRESetInterpolations(petsclib::PetscLibType, pc::AbstractPC, dim::PetscInt, RT_PiFull::AbstractPetscMat, RT_Pi::Vector{<:AbstractPetscMat}, ND_PiFull::AbstractPetscMat, ND_Pi::Vector{<:AbstractPetscMat}) 
Set the interpolation matrices for `PCHYPRE` type of AMS or ADS

Collective

Input Parameters:
- `pc`        - the preconditioning context
- `dim`       - the dimension of the problem, only used in AMS
- `RT_PiFull` - Raviart-Thomas interpolation matrix
- `RT_Pi`     - x/y/z component of Raviart-Thomas interpolation matrix
- `ND_PiFull` - Nedelec interpolation matrix
- `ND_Pi`     - x/y/z component of Nedelec interpolation matrix

Level: intermediate

See also: `PCHYPRE`

# External Links
$(_doc_external("PC/PCHYPRESetInterpolations"))
"""
function PCHYPRESetInterpolations(petsclib::PetscLibType, pc::AbstractPC, dim::Integer, RT_PiFull::AbstractPetscMat, RT_Pi::Vector{<:AbstractPetscMat}, ND_PiFull::AbstractPetscMat, ND_Pi::Vector{<:AbstractPetscMat})
    throw(MethodError(PCHYPRESetInterpolations, (petsclib, pc, dim, RT_PiFull, RT_Pi, ND_PiFull, ND_Pi)))
end

@for_petsc function PCHYPRESetInterpolations(petsclib::$UnionPetscLib, pc::AbstractPC, dim::$PetscInt, RT_PiFull::AbstractPetscMat, RT_Pi::Vector{<:AbstractPetscMat}, ND_PiFull::AbstractPetscMat, ND_Pi::Vector{<:AbstractPetscMat} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetInterpolations", "pc")

    @chk ccall(
               (:PCHYPRESetInterpolations, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CMat, Ptr{CMat}, CMat, Ptr{CMat}),
               pc, dim, RT_PiFull, RT_Pi, ND_PiFull, ND_Pi,
              )


	return nothing
end 

"""
	PCHYPRESetType(petsclib::PetscLibType, pc::AbstractPC, name::String) 
Sets which hypre preconditioner you wish to use

Input Parameters:
- `pc`   - the preconditioner context
- `name` - either euclid, ilu, pilut, parasails, boomeramg, ams, or ads

Options Database Key:
- `pc_hypre_type` - One of euclid, ilu, pilut, parasails, boomeramg, ams, or ads

Level: intermediate

See also: `PCCreate()`, `PCSetType()`, `PCType`, `PC`, `PCHYPRE`

# External Links
$(_doc_external("PC/PCHYPRESetType"))
"""
function PCHYPRESetType(petsclib::PetscLibType, pc::AbstractPC, name::String)
    throw(MethodError(PCHYPRESetType, (petsclib, pc, name)))
end

@for_petsc function PCHYPRESetType(petsclib::$UnionPetscLib, pc::AbstractPC, name::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCHYPRESetType", "pc")

    @chk ccall(
               (:PCHYPRESetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, name,
              )


	return nothing
end 

"""
	PCISApplyInvSchur(petsclib::PetscLibType, pc::AbstractPC, b::AbstractPetscVec, x::AbstractPetscVec, vec1_N::AbstractPetscVec, vec2_N::AbstractPetscVec) 
Solves the Neumann problem related to applying the inverse of the Schur complement.

Input Parameters:
- `pc`     - preconditioner context
- `b`      - vector of local interface nodes (including ghosts)
- `x`      - vector of local interface nodes (including ghosts); returns the application of the inverse of the Schur complement to `b`
- `vec1_N` - vector of local nodes (interior and interface, including ghosts); used as work space
- `vec2_N` - vector of local nodes (interior and interface, including ghosts); used as work space

Level: advanced

See also: `PCBDDC`, `PCNN`, `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`,
`PCISReset()`, `PCISInitialize()`

# External Links
$(_doc_external("PC/PCISApplyInvSchur"))
"""
function PCISApplyInvSchur(petsclib::PetscLibType, pc::AbstractPC, b::AbstractPetscVec, x::AbstractPetscVec, vec1_N::AbstractPetscVec, vec2_N::AbstractPetscVec)
    throw(MethodError(PCISApplyInvSchur, (petsclib, pc, b, x, vec1_N, vec2_N)))
end

@for_petsc function PCISApplyInvSchur(petsclib::$UnionPetscLib, pc::AbstractPC, b::AbstractPetscVec, x::AbstractPetscVec, vec1_N::AbstractPetscVec, vec2_N::AbstractPetscVec )
	b.ptr == C_NULL && throw_null_handle(b, "PCISApplyInvSchur", "b")
	x.ptr == C_NULL && throw_null_handle(x, "PCISApplyInvSchur", "x")
	vec1_N.ptr == C_NULL && throw_null_handle(vec1_N, "PCISApplyInvSchur", "vec1_N")
	vec2_N.ptr == C_NULL && throw_null_handle(vec2_N, "PCISApplyInvSchur", "vec2_N")

    @chk ccall(
               (:PCISApplyInvSchur, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec, CVec, CVec),
               pc, b, x, vec1_N, vec2_N,
              )


	return nothing
end 

"""
	PCISApplySchur(petsclib::PetscLibType, pc::AbstractPC, v::AbstractPetscVec, vec1_B::AbstractPetscVec, vec2_B::AbstractPetscVec, vec1_D::AbstractPetscVec, vec2_D::AbstractPetscVec) 
applies the Schur complement arising from the `MATIS` inside the `PCNN` preconditioner

Input Parameters:
- `pc`     - preconditioner context
- `v`      - vector to which the Schur complement is to be applied (it is NOT modified inside this function, UNLESS vec2_B is null)
- `vec1_B` - location to store the result of Schur complement applied to chunk
- `vec2_B` - workspace or `NULL`, `v` is used as workspace in that case
- `vec1_D` - work space
- `vec2_D` - work space

Level: advanced

See also: `PCBDDC`, `PCNN`, `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`, `PCISApplyInvSchur()`,
`PCISReset()`, `PCISInitialize()`

# External Links
$(_doc_external("PC/PCISApplySchur"))
"""
function PCISApplySchur(petsclib::PetscLibType, pc::AbstractPC, v::AbstractPetscVec, vec1_B::AbstractPetscVec, vec2_B::AbstractPetscVec, vec1_D::AbstractPetscVec, vec2_D::AbstractPetscVec)
    throw(MethodError(PCISApplySchur, (petsclib, pc, v, vec1_B, vec2_B, vec1_D, vec2_D)))
end

@for_petsc function PCISApplySchur(petsclib::$UnionPetscLib, pc::AbstractPC, v::AbstractPetscVec, vec1_B::AbstractPetscVec, vec2_B::AbstractPetscVec, vec1_D::AbstractPetscVec, vec2_D::AbstractPetscVec )
	v.ptr == C_NULL && throw_null_handle(v, "PCISApplySchur", "v")
	vec1_B.ptr == C_NULL && throw_null_handle(vec1_B, "PCISApplySchur", "vec1_B")
	vec1_D.ptr == C_NULL && throw_null_handle(vec1_D, "PCISApplySchur", "vec1_D")
	vec2_D.ptr == C_NULL && throw_null_handle(vec2_D, "PCISApplySchur", "vec2_D")

    @chk ccall(
               (:PCISApplySchur, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec, CVec, CVec, CVec),
               pc, v, vec1_B, vec2_B, vec1_D, vec2_D,
              )


	return nothing
end 

"""
	PCISInitialize(petsclib::PetscLibType, pc::AbstractPC) 
initializes the `PC_IS` portion of `PCNN` and `PCBDDC` preconditioner context

Input Parameter:
- `pc` - the `PC` object, must be of type `PCNN` or `PCBDDC`

Level: advanced

See also: `PCBDDC`, `PCNN`, `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`,
`PCISReset()`, `PCISApplySchur()`, `PCISApplyInvSchur()`

# External Links
$(_doc_external("PC/PCISInitialize"))
"""
function PCISInitialize(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCISInitialize, (petsclib, pc)))
end

@for_petsc function PCISInitialize(petsclib::$UnionPetscLib, pc::AbstractPC )

    @chk ccall(
               (:PCISInitialize, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCISReset(petsclib::PetscLibType, pc::AbstractPC) 
Removes all the `PC_IS` parts of the `PC` implementation data structure

Input Parameter:
- `pc` - the `PC` object, must be of type `PCNN` or `PCBDDC`

Level: advanced

See also: `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`, `PCISSetSubdomainScalingFactor()`,
`PCISInitialize()`, `PCISApplySchur()`, `PCISApplyInvSchur()`

# External Links
$(_doc_external("PC/PCISReset"))
"""
function PCISReset(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCISReset, (petsclib, pc)))
end

@for_petsc function PCISReset(petsclib::$UnionPetscLib, pc::AbstractPC )

    @chk ccall(
               (:PCISReset, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCISScatterArrayNToVecB(petsclib::PetscLibType, pc::AbstractPC, array_N::Vector{PetscScalar}, v_B::AbstractPetscVec, imode::InsertMode, smode::ScatterMode) 
Scatters interface node values from a big array (of all local nodes, interior or interface,
including ghosts) into an interface vector, when in `SCATTER_FORWARD` mode, or vice-versa, when in `SCATTER_REVERSE`
mode.

Input Parameters:
- `pc`      - preconditioner context
- `array_N` - [when in `SCATTER_FORWARD` mode] Array to be scattered into the vector otherwise output array
- `imode`   - insert mode, `ADD_VALUES` or `INSERT_VALUES`
- `smode`   - scatter mode, `SCATTER_FORWARD` or `SCATTER_REVERSE` mode]
- `v_B`     - [when in `SCATTER_REVERSE` mode] Vector to be scattered into the array, otherwise output vector

Level: advanced

See also: `PCBDDC`, `PCNN`, `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`,
`PCISSetSubdomainScalingFactor()`, `PCISApplySchur()`, `PCISApplyInvSchur()`,
`PCISReset()`, `PCISInitialize()`, `InsertMode`

# External Links
$(_doc_external("PC/PCISScatterArrayNToVecB"))
"""
function PCISScatterArrayNToVecB(petsclib::PetscLibType, pc::AbstractPC, array_N::AbstractVector{<:Number}, v_B::AbstractPetscVec, imode::InsertMode, smode::ScatterMode)
    throw(MethodError(PCISScatterArrayNToVecB, (petsclib, pc, array_N, v_B, imode, smode)))
end

@for_petsc function PCISScatterArrayNToVecB(petsclib::$UnionPetscLib, pc::AbstractPC, array_N::Vector{$PetscScalar}, v_B::AbstractPetscVec, imode::InsertMode, smode::ScatterMode )
	v_B.ptr == C_NULL && throw_null_handle(v_B, "PCISScatterArrayNToVecB", "v_B")

    @chk ccall(
               (:PCISScatterArrayNToVecB, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscScalar}, CVec, InsertMode, ScatterMode),
               pc, array_N, v_B, imode, smode,
              )


	return nothing
end 

"""
	PCISSetSubdomainDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC, scaling_factors::AbstractPetscVec) 
Set diagonal scaling for `PCIS`.

Logically Collective

Input Parameters:
- `pc`              - the preconditioning context
- `scaling_factors` - scaling factors for the subdomain

Level: intermediate

See also: `PCBDDC`, `PCNN`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`, `PCISSetUseStiffnessScaling()`,
`PCISReset()`, `PCISInitialize()`, `PCISApplyInvSchur()`, `PCISApplySchur()`

# External Links
$(_doc_external("PC/PCISSetSubdomainDiagonalScaling"))
"""
function PCISSetSubdomainDiagonalScaling(petsclib::PetscLibType, pc::AbstractPC, scaling_factors::AbstractPetscVec)
    throw(MethodError(PCISSetSubdomainDiagonalScaling, (petsclib, pc, scaling_factors)))
end

@for_petsc function PCISSetSubdomainDiagonalScaling(petsclib::$UnionPetscLib, pc::AbstractPC, scaling_factors::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCISSetSubdomainDiagonalScaling", "pc")
	scaling_factors.ptr == C_NULL && throw_null_handle(scaling_factors, "PCISSetSubdomainDiagonalScaling", "scaling_factors")

    @chk ccall(
               (:PCISSetSubdomainDiagonalScaling, $petsc_library),
               PetscErrorCode,
               (CPC, CVec),
               pc, scaling_factors,
              )


	return nothing
end 

"""
	PCISSetSubdomainScalingFactor(petsclib::PetscLibType, pc::AbstractPC, scal::PetscScalar) 
Set scaling factor for `PCIS`.

Not Collective

Input Parameters:
- `pc`   - the preconditioning context
- `scal` - scaling factor for the subdomain

Level: intermediate

See also: `PCBDDC`, `PCNN`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainDiagonalScaling()`, `PCISSetUseStiffnessScaling()`,
`PCISReset()`, `PCISInitialize()`, `PCISApplyInvSchur()`, `PCISApplySchur()`

# External Links
$(_doc_external("PC/PCISSetSubdomainScalingFactor"))
"""
function PCISSetSubdomainScalingFactor(petsclib::PetscLibType, pc::AbstractPC, scal::Number)
    throw(MethodError(PCISSetSubdomainScalingFactor, (petsclib, pc, scal)))
end

@for_petsc function PCISSetSubdomainScalingFactor(petsclib::$UnionPetscLib, pc::AbstractPC, scal::$PetscScalar )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCISSetSubdomainScalingFactor", "pc")

    @chk ccall(
               (:PCISSetSubdomainScalingFactor, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscScalar),
               pc, scal,
              )


	return nothing
end 

"""
	PCISSetUp(petsclib::PetscLibType, pc::AbstractPC, computematrices::PetscBool, computesolvers::PetscBool) 
sets up the `PC_IS` portion of `PCNN` and `PCBDDC` preconditioner context as part of their setup process

Input Parameters:
- `pc`              - the `PC` object, must be of type `PCNN` or `PCBDDC`
- `computematrices` - Extract the blocks `A_II`, `A_BI`, `A_IB` and `A_BB` from the matrix
- `computesolvers`  - Create the `KSP` for the local Dirichlet and Neumann problems

Level: advanced

See also: `PCBDDC`, `PCNN`, `PCISSetUseStiffnessScaling()`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`,
`PCISReset()`, `PCISApplySchur()`, `PCISApplyInvSchur()`

# External Links
$(_doc_external("PC/PCISSetUp"))
"""
function PCISSetUp(petsclib::PetscLibType, pc::AbstractPC, computematrices::PetscBool, computesolvers::PetscBool)
    throw(MethodError(PCISSetUp, (petsclib, pc, computematrices, computesolvers)))
end

@for_petsc function PCISSetUp(petsclib::$UnionPetscLib, pc::AbstractPC, computematrices::PetscBool, computesolvers::PetscBool )

    @chk ccall(
               (:PCISSetUp, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool, PetscBool),
               pc, computematrices, computesolvers,
              )


	return nothing
end 

"""
	PCISSetUseStiffnessScaling(petsclib::PetscLibType, pc::AbstractPC, use::PetscBool) 
Tells `PCIS` to construct partition of unity using
the local matrices' diagonal entries

Logically Collective

Input Parameters:
- `pc`  - the preconditioning context
- `use` - whether or not it should use matrix diagonal to build partition of unity.

Level: intermediate

See also: `PCBDDC`, `PCNN`, `PCISSetSubdomainDiagonalScaling()`, `PCISScatterArrayNToVecB()`,
`PCISSetSubdomainScalingFactor()`,
`PCISReset()`, `PCISInitialize()`, `PCISApplyInvSchur()`, `PCISApplySchur()`

# External Links
$(_doc_external("PC/PCISSetUseStiffnessScaling"))
"""
function PCISSetUseStiffnessScaling(petsclib::PetscLibType, pc::AbstractPC, use::PetscBool)
    throw(MethodError(PCISSetUseStiffnessScaling, (petsclib, pc, use)))
end

@for_petsc function PCISSetUseStiffnessScaling(petsclib::$UnionPetscLib, pc::AbstractPC, use::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCISSetUseStiffnessScaling", "pc")

    @chk ccall(
               (:PCISSetUseStiffnessScaling, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, use,
              )


	return nothing
end 

"""
	PCInitializePackage(petsclib::PetscLibType) 
This function initializes everything in the `PC` package. It is called
from `PetscDLLibraryRegister_petscksp()` when using dynamic libraries, and on the first call to `PCCreate()`
when using shared static libraries.

Level: developer

See also: `PetscInitialize()`, `PCFinalizePackage()`

# External Links
$(_doc_external("KSP/PCInitializePackage"))
"""
function PCInitializePackage(petsclib::PetscLibType)
    throw(MethodError(PCInitializePackage, (petsclib, )))
end

@for_petsc function PCInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCJacobiGetDiagonal(petsclib::PetscLibType, pc::AbstractPC, diagonal::AbstractPetscVec, diagonal_sqrt::AbstractPetscVec) 
Returns copy of the diagonal and/or diagonal squareroot `Vec`

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `diagonal`      - Copy of `Vec` of the inverted diagonal
- `diagonal_sqrt` - Copy of `Vec` of the inverted square root diagonal

Level: developer

See also: `PCJACOBI`, `PCJacobiSetType()`

# External Links
$(_doc_external("PC/PCJacobiGetDiagonal"))
"""
function PCJacobiGetDiagonal(petsclib::PetscLibType, pc::AbstractPC, diagonal::AbstractPetscVec, diagonal_sqrt::AbstractPetscVec)
    throw(MethodError(PCJacobiGetDiagonal, (petsclib, pc, diagonal, diagonal_sqrt)))
end

@for_petsc function PCJacobiGetDiagonal(petsclib::$UnionPetscLib, pc::AbstractPC, diagonal::AbstractPetscVec, diagonal_sqrt::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiGetDiagonal", "pc")

    @chk ccall(
               (:PCJacobiGetDiagonal, $petsc_library),
               PetscErrorCode,
               (CPC, CVec, CVec),
               pc, diagonal, diagonal_sqrt,
              )


	return nothing
end 

"""
	flg::PetscBool = PCJacobiGetFixDiagonal(petsclib::PetscLibType, pc::AbstractPC) 
Determines if the Jacobi preconditioner `PCJACOBI` checks for zero diagonal terms

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - the boolean flag

Options Database Key:
- `-pc_jacobi_fixdiagonal (true|false)` - Fix 0 terms on diagonal by using 1

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiSetFixDiagonal()`

# External Links
$(_doc_external("PC/PCJacobiGetFixDiagonal"))
"""
function PCJacobiGetFixDiagonal(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCJacobiGetFixDiagonal, (petsclib, pc)))
end

@for_petsc function PCJacobiGetFixDiagonal(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiGetFixDiagonal", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCJacobiGetFixDiagonal, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	scale::PetscReal = PCJacobiGetRowl1Scale(petsclib::PetscLibType, pc::AbstractPC) 
Get scaling of off-diagonal elements summed into l1-norm diagonal

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `scale` - scaling

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiSetRowl1Scale()`, `PCJacobiGetType()`

# External Links
$(_doc_external("PC/PCJacobiGetRowl1Scale"))
"""
function PCJacobiGetRowl1Scale(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCJacobiGetRowl1Scale, (petsclib, pc)))
end

@for_petsc function PCJacobiGetRowl1Scale(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiGetRowl1Scale", "pc")
	scale_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCJacobiGetRowl1Scale, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}),
               pc, scale_,
              )

	scale = scale_[]

	return scale
end 

"""
	type::PCJacobiType = PCJacobiGetType(petsclib::PetscLibType, pc::AbstractPC) 
Gets how the diagonal matrix is produced for the preconditioner

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - `PC_JACOBI_DIAGONAL`, `PC_JACOBI_ROWL1`, `PC_JACOBI_ROWMAX`, `PC_JACOBI_ROWSUM`

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetUseAbs()`, `PCJacobiSetType()`

# External Links
$(_doc_external("PC/PCJacobiGetType"))
"""
function PCJacobiGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCJacobiGetType, (petsclib, pc)))
end

@for_petsc function PCJacobiGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiGetType", "pc")
	type_ = Ref{PCJacobiType}()

    @chk ccall(
               (:PCJacobiGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCJacobiType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	flg::PetscBool = PCJacobiGetUseAbs(petsclib::PetscLibType, pc::AbstractPC) 
Determines if the Jacobi preconditioner `PCJACOBI` uses the
absolute values of the diagonal divisors in the preconditioner

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flg` - whether to use absolute values or not

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiSetUseAbs()`, `PCJacobiGetType()`

# External Links
$(_doc_external("PC/PCJacobiGetUseAbs"))
"""
function PCJacobiGetUseAbs(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCJacobiGetUseAbs, (petsclib, pc)))
end

@for_petsc function PCJacobiGetUseAbs(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiGetUseAbs", "pc")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCJacobiGetUseAbs, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	PCJacobiSetFixDiagonal(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Check for zero values on the diagonal and replace them with 1.0

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - the boolean flag

Options Database Key:
- `-pc_jacobi_fixdiagonal (true|false)` - check for zero values on the diagonal

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiGetFixDiagonal()`, `PCJacobiSetUseAbs()`

# External Links
$(_doc_external("PC/PCJacobiSetFixDiagonal"))
"""
function PCJacobiSetFixDiagonal(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCJacobiSetFixDiagonal, (petsclib, pc, flg)))
end

@for_petsc function PCJacobiSetFixDiagonal(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiSetFixDiagonal", "pc")

    @chk ccall(
               (:PCJacobiSetFixDiagonal, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCJacobiSetRowl1Scale(petsclib::PetscLibType, pc::AbstractPC, scale::PetscReal) 
Set scaling of off-diagonal of operator when computing l1 row norms, eg,
Remark 6.1 in "Multigrid Smoothers for Ultraparallel Computing", Baker et al, with 0.5 scaling

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `scale` - scaling

Options Database Key:
- `-pc_jacobi_rowl1_scale scale` - scaling of off diagonal values

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiGetRowl1Scale()`

# External Links
$(_doc_external("PC/PCJacobiSetRowl1Scale"))
"""
function PCJacobiSetRowl1Scale(petsclib::PetscLibType, pc::AbstractPC, scale::Real)
    throw(MethodError(PCJacobiSetRowl1Scale, (petsclib, pc, scale)))
end

@for_petsc function PCJacobiSetRowl1Scale(petsclib::$UnionPetscLib, pc::AbstractPC, scale::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiSetRowl1Scale", "pc")

    @chk ccall(
               (:PCJacobiSetRowl1Scale, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, scale,
              )


	return nothing
end 

"""
	PCJacobiSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCJacobiType) 
Causes the Jacobi preconditioner to use either the diagonal, the maximum entry in each row,
of the sum of rows entries for the diagonal preconditioner

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - `PC_JACOBI_DIAGONAL`, `PC_JACOBI_ROWL1`, `PC_JACOBI_ROWMAX`, `PC_JACOBI_ROWSUM`

Options Database Key:
- `-pc_jacobi_type [diagonal, rowl1, rowmax, rowsum]` - the type of diagonal matrix to use for Jacobi

Level: intermediate

See also: `PCJACOBI`, `PCJacobiSetUseAbs()`, `PCJacobiGetType()`

# External Links
$(_doc_external("PC/PCJacobiSetType"))
"""
function PCJacobiSetType(petsclib::PetscLibType, pc::AbstractPC, type::PCJacobiType)
    throw(MethodError(PCJacobiSetType, (petsclib, pc, type)))
end

@for_petsc function PCJacobiSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCJacobiType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiSetType", "pc")

    @chk ccall(
               (:PCJacobiSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCJacobiType),
               pc, type,
              )


	return nothing
end 

"""
	PCJacobiSetUseAbs(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Causes the Jacobi preconditioner `PCJACOBI` to use the
absolute values of the diagonal divisors in the preconditioner

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `flg` - whether to use absolute values or not

Options Database Key:
- `-pc_jacobi_abs (true|false)` - use absolute values

See also: `PCJACOBI`, `PCJacobiSetType()`, `PCJacobiGetUseAbs()`

# External Links
$(_doc_external("PC/PCJacobiSetUseAbs"))
"""
function PCJacobiSetUseAbs(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCJacobiSetUseAbs, (petsclib, pc, flg)))
end

@for_petsc function PCJacobiSetUseAbs(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCJacobiSetUseAbs", "pc")

    @chk ccall(
               (:PCJacobiSetUseAbs, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	ksp::KSP = PCKSPGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` context for a `PCKSP`.

Not Collective but ksp returned is parallel if pc was parallel

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `ksp` - the `KSP` solver

See also: `PCKSP`, `PCKSPSetKSP()`

# External Links
$(_doc_external("PC/PCKSPGetKSP"))
"""
function PCKSPGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCKSPGetKSP, (petsclib, pc)))
end

@for_petsc function PCKSPGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCKSPGetKSP", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCKSPGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	PCKSPSetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP) 
Sets the `KSP` context for a `PCKSP`.

Collective

Input Parameters:
- `pc`  - the preconditioner context
- `ksp` - the `KSP` solver

Level: advanced

See also: `PCKSP`, `PCKSPGetKSP()`

# External Links
$(_doc_external("PC/PCKSPSetKSP"))
"""
function PCKSPSetKSP(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP)
    throw(MethodError(PCKSPSetKSP, (petsclib, pc, ksp)))
end

@for_petsc function PCKSPSetKSP(petsclib::$UnionPetscLib, pc::AbstractPC, ksp::AbstractKSP )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCKSPSetKSP", "pc")
	ksp.ptr == C_NULL && throw_null_handle(ksp, "PCKSPSetKSP", "ksp")

    @chk ccall(
               (:PCKSPSetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, CKSP),
               pc, ksp,
              )


	return nothing
end 

"""
	PCLMVMClearIS(petsclib::PetscLibType, pc::AbstractPC) 
Removes the inactive variable index set from a `PCLMVM`

Input Parameter:
- `pc` - An `PCLMVM` preconditioner

Level: intermediate

See also: `PCLMVMSetIS()`

# External Links
$(_doc_external("PC/PCLMVMClearIS"))
"""
function PCLMVMClearIS(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCLMVMClearIS, (petsclib, pc)))
end

@for_petsc function PCLMVMClearIS(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCLMVMClearIS", "pc")

    @chk ccall(
               (:PCLMVMClearIS, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	B::PetscMat = PCLMVMGetMatLMVM(petsclib::PetscLibType, pc::AbstractPC) 
Returns a pointer to the underlying `MATLMVM` matrix.

Input Parameter:
- `pc` - An `PCLMVM` preconditioner

Output Parameter:
- `B` - `MATLMVM` matrix used by the preconditioner

Level: intermediate

See also: `PCLMVMSetMatLMVM()`

# External Links
$(_doc_external("PC/PCLMVMGetMatLMVM"))
"""
function PCLMVMGetMatLMVM(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCLMVMGetMatLMVM, (petsclib, pc)))
end

@for_petsc function PCLMVMGetMatLMVM(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCLMVMGetMatLMVM", "pc")
	B_ = Ref{CMat}()

    @chk ccall(
               (:PCLMVMGetMatLMVM, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}),
               pc, B_,
              )

	B = PetscMat(B_[], petsclib; own = false)

	return B
end 

"""
	PCLMVMSetIS(petsclib::PetscLibType, pc::AbstractPC, inactive::AbstractIS) 
Sets the index sets that reduce the `PC` application.

Input Parameters:
- `pc`       - An `PCLMVM` preconditioner
- `inactive` - Index set defining the variables removed from the problem

Level: intermediate

See also: `PCLMVMClearIS()`

# External Links
$(_doc_external("PC/PCLMVMSetIS"))
"""
function PCLMVMSetIS(petsclib::PetscLibType, pc::AbstractPC, inactive::AbstractIS)
    throw(MethodError(PCLMVMSetIS, (petsclib, pc, inactive)))
end

@for_petsc function PCLMVMSetIS(petsclib::$UnionPetscLib, pc::AbstractPC, inactive::AbstractIS )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCLMVMSetIS", "pc")
	inactive.ptr == C_NULL && throw_null_handle(inactive, "PCLMVMSetIS", "inactive")

    @chk ccall(
               (:PCLMVMSetIS, $petsc_library),
               PetscErrorCode,
               (CPC, CIS),
               pc, inactive,
              )


	return nothing
end 

"""
	PCLMVMSetMatLMVM(petsclib::PetscLibType, pc::AbstractPC, B::AbstractPetscMat) 
Replaces the `MATLMVM` matrix inside the preconditioner with the one provided by the user.

Input Parameters:
- `pc` - An `PCLMVM` preconditioner
- `B`  - An `MATLMVM` type matrix

Level: intermediate

See also: `PCLMVMGetMatLMVM()`

# External Links
$(_doc_external("PC/PCLMVMSetMatLMVM"))
"""
function PCLMVMSetMatLMVM(petsclib::PetscLibType, pc::AbstractPC, B::AbstractPetscMat)
    throw(MethodError(PCLMVMSetMatLMVM, (petsclib, pc, B)))
end

@for_petsc function PCLMVMSetMatLMVM(petsclib::$UnionPetscLib, pc::AbstractPC, B::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCLMVMSetMatLMVM", "pc")
	B.ptr == C_NULL && throw_null_handle(B, "PCLMVMSetMatLMVM", "B")

    @chk ccall(
               (:PCLMVMSetMatLMVM, $petsc_library),
               PetscErrorCode,
               (CPC, CMat),
               pc, B,
              )


	return nothing
end 

"""
	PCLMVMSetUpdateVec(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscVec) 
Set the vector to be used as solution update for the internal LMVM matrix.

Input Parameters:
- `pc` - The preconditioner
- `X`  - Solution vector

Level: intermediate

See also: `MatLMVMUpdate()`, `PCLMVMSetMatLMVM()`

# External Links
$(_doc_external("PC/PCLMVMSetUpdateVec"))
"""
function PCLMVMSetUpdateVec(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscVec)
    throw(MethodError(PCLMVMSetUpdateVec, (petsclib, pc, X)))
end

@for_petsc function PCLMVMSetUpdateVec(petsclib::$UnionPetscLib, pc::AbstractPC, X::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCLMVMSetUpdateVec", "pc")

    @chk ccall(
               (:PCLMVMSetUpdateVec, $petsc_library),
               PetscErrorCode,
               (CPC, CVec),
               pc, X,
              )


	return nothing
end 

"""
	PCLoad(petsclib::PetscLibType, newdm::AbstractPC, viewer::PetscViewer) 
Loads a `PC` that has been stored in binary  with `PCView()`.

Collective

Input Parameters:
- `newdm`  - the newly loaded `PC`, this needs to have been created with `PCCreate()` or
some related function before a call to `PCLoad()`.
- `viewer` - binary file viewer `PETSCVIEWERBINARY`, obtained from `PetscViewerBinaryOpen()`

Level: intermediate

See also: `PC`, `PetscViewerBinaryOpen()`, `PCView()`, `MatLoad()`, `VecLoad()`, `PETSCVIEWERBINARY`

# External Links
$(_doc_external("PC/PCLoad"))
"""
function PCLoad(petsclib::PetscLibType, newdm::AbstractPC, viewer::PetscViewer)
    throw(MethodError(PCLoad, (petsclib, newdm, viewer)))
end

@for_petsc function PCLoad(petsclib::$UnionPetscLib, newdm::AbstractPC, viewer::PetscViewer )
	newdm.ptr == C_NULL && throw_null_handle(newdm, "PCLoad", "newdm")

    @chk ccall(
               (:PCLoad, $petsc_library),
               PetscErrorCode,
               (CPC, PetscViewer),
               newdm, viewer,
              )


	return nothing
end 

"""
	name::String = PCMGGalerkinGetMatProductAlgorithm(petsclib::PetscLibType, pc::AbstractPC) 
Get type of sparse matrix-matrix product for hypre's BoomerAMG to use on GPUs

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `name` - one of `cusparse`, `hypre`

Level: intermediate

See also: `PCHYPRE`, `PCMGGalerkinSetMatProductAlgorithm()`

# External Links
$(_doc_external("PC/PCMGGalerkinGetMatProductAlgorithm"))
"""
function PCMGGalerkinGetMatProductAlgorithm(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGalerkinGetMatProductAlgorithm, (petsclib, pc)))
end

@for_petsc function PCMGGalerkinGetMatProductAlgorithm(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGalerkinGetMatProductAlgorithm", "pc")
	name_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:PCMGGalerkinGetMatProductAlgorithm, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{Cchar}}),
               pc, name_,
              )

	name = name_[] == C_NULL ? "" : unsafe_string(name_[])

	return name
end 

"""
	PCMGGalerkinSetMatProductAlgorithm(petsclib::PetscLibType, pc::AbstractPC, name::String) 
Set type of sparse matrix-matrix product for hypre's BoomerAMG to use on GPUs

Logically Collective

Input Parameters:
- `pc`   - the hypre context
- `name` - one of `cusparse`, `hypre`

Options Database Key:
- `-pc_mg_galerkin_mat_product_algorithm (cusparse|hypre)` - Type of sparse matrix-matrix product to use in hypre

Level: intermediate

See also: `PCHYPRE`, `PCMGGalerkinGetMatProductAlgorithm()`

# External Links
$(_doc_external("PC/PCMGGalerkinSetMatProductAlgorithm"))
"""
function PCMGGalerkinSetMatProductAlgorithm(petsclib::PetscLibType, pc::AbstractPC, name::String)
    throw(MethodError(PCMGGalerkinSetMatProductAlgorithm, (petsclib, pc, name)))
end

@for_petsc function PCMGGalerkinSetMatProductAlgorithm(petsclib::$UnionPetscLib, pc::AbstractPC, name::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGalerkinSetMatProductAlgorithm", "pc")

    @chk ccall(
               (:PCMGGalerkinSetMatProductAlgorithm, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, name,
              )


	return nothing
end 

"""
	cr::PetscBool = PCMGGetAdaptCR(petsclib::PetscLibType, pc::AbstractPC) 
Get the flag to monitor coarse space quality using an auxiliary solve with compatible relaxation.

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `cr` - flag for compatible relaxaion

Level: intermediate

See also: `PCMGSetAdaptCR()`, `PCMGGetAdaptInterpolation()`, `PCMGSetGalerkin()`, `PCMGGetAdaptCoarseSpaceType()`, `PCMGSetAdaptCoarseSpaceType()`

# External Links
$(_doc_external("PC/PCMGGetAdaptCR"))
"""
function PCMGGetAdaptCR(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetAdaptCR, (petsclib, pc)))
end

@for_petsc function PCMGGetAdaptCR(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetAdaptCR", "pc")
	cr_ = Ref{PetscBool}()

    @chk ccall(
               (:PCMGGetAdaptCR, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, cr_,
              )

	cr = cr_[]

	return cr
end 

"""
	ctype::PCMGCoarseSpaceType = PCMGGetAdaptCoarseSpaceType(petsclib::PetscLibType, pc::AbstractPC) 
Get the type of adaptive coarse space.

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `ctype` - the type of coarse space

Level: intermediate

See also: `PCMG`, `PCMGCoarseSpaceType`, `PCMGSetAdaptCoarseSpaceType()`, `PCMGSetGalerkin()`, `PCMGSetAdaptInterpolation()`

# External Links
$(_doc_external("PC/PCMGGetAdaptCoarseSpaceType"))
"""
function PCMGGetAdaptCoarseSpaceType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetAdaptCoarseSpaceType, (petsclib, pc)))
end

@for_petsc function PCMGGetAdaptCoarseSpaceType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetAdaptCoarseSpaceType", "pc")
	ctype_ = Ref{PCMGCoarseSpaceType}()

    @chk ccall(
               (:PCMGGetAdaptCoarseSpaceType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCMGCoarseSpaceType}),
               pc, ctype_,
              )

	ctype = ctype_[]

	return ctype
end 

"""
	adapt::PetscBool = PCMGGetAdaptInterpolation(petsclib::PetscLibType, pc::AbstractPC) 
Get the flag to adapt the interpolator based upon a vector space which should be accurately captured by the next coarser mesh,
and thus accurately interpolated.

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `adapt` - flag for adaptation of the interpolator

Level: intermediate

See also: `PCMG`, `PCMGSetAdaptInterpolation()`, `PCMGSetGalerkin()`, `PCMGGetAdaptCoarseSpaceType()`, `PCMGSetAdaptCoarseSpaceType()`

# External Links
$(_doc_external("PC/PCMGGetAdaptInterpolation"))
"""
function PCMGGetAdaptInterpolation(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetAdaptInterpolation, (petsclib, pc)))
end

@for_petsc function PCMGGetAdaptInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetAdaptInterpolation", "pc")
	adapt_ = Ref{PetscBool}()

    @chk ccall(
               (:PCMGGetAdaptInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, adapt_,
              )

	adapt = adapt_[]

	return adapt
end 

"""
	ksp::KSP = PCMGGetCoarseSolve(petsclib::PetscLibType, pc::AbstractPC) 
Gets the solver context to be used on the coarse grid.

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `ksp` - the coarse grid solver context

Level: advanced

See also: `PCMG`, `PCMGGetSmootherUp()`, `PCMGGetSmootherDown()`, `PCMGGetSmoother()`

# External Links
$(_doc_external("PC/PCMGGetCoarseSolve"))
"""
function PCMGGetCoarseSolve(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetCoarseSolve, (petsclib, pc)))
end

@for_petsc function PCMGGetCoarseSolve(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetCoarseSolve", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCMGGetCoarseSolve, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	fnc::Ptr{Cvoid} = PCMGGetCoarseSpaceConstructor(petsclib::PetscLibType, name::String) 
Returns the given coarse space construction method.

Not Collective, No Fortran Support

Input Parameter:
- `name` - name of the constructor

Output Parameter:
- `function` - constructor routine

Level: advanced

See also: `PCMGCoarseSpaceConstructorFn`, `PCMG`, `PCMGRegisterCoarseSpaceConstructor()`, `PCRegister()`

# External Links
$(_doc_external("PC/PCMGGetCoarseSpaceConstructor"))
"""
function PCMGGetCoarseSpaceConstructor(petsclib::PetscLibType, name::String)
    throw(MethodError(PCMGGetCoarseSpaceConstructor, (petsclib, name)))
end

@for_petsc function PCMGGetCoarseSpaceConstructor(petsclib::$UnionPetscLib, name::String )
	fnc_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:PCMGGetCoarseSpaceConstructor, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, Ptr{Ptr{Cvoid}}),
               name, fnc_,
              )

	fnc = fnc_[]

	return fnc
end 

"""
	galerkin::PCMGGalerkinType = PCMGGetGalerkin(petsclib::PetscLibType, pc::AbstractPC) 
Checks if Galerkin multigrid is being used, i.e. A_{i-1} = r_i * A_i * p_i.

Not Collective

Input Parameter:
- `pc` - the multigrid context

Output Parameter:
- `galerkin` - one of `PC_MG_GALERKIN_BOTH`,`PC_MG_GALERKIN_PMAT`,`PC_MG_GALERKIN_MAT`, `PC_MG_GALERKIN_NONE`, or `PC_MG_GALERKIN_EXTERNAL`

Level: intermediate

See also: `PCMG`, `PCMGSetGalerkin()`, `PCMGGalerkinType`, `PC_MG_GALERKIN_BOTH`, `PC_MG_GALERKIN_PMAT`, `PC_MG_GALERKIN_MAT`, `PC_MG_GALERKIN_NONE`, `PC_MG_GALERKIN_EXTERNAL`

# External Links
$(_doc_external("PC/PCMGGetGalerkin"))
"""
function PCMGGetGalerkin(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetGalerkin, (petsclib, pc)))
end

@for_petsc function PCMGGetGalerkin(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetGalerkin", "pc")
	galerkin_ = Ref{PCMGGalerkinType}()

    @chk ccall(
               (:PCMGGetGalerkin, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCMGGalerkinType}),
               pc, galerkin_,
              )

	galerkin = galerkin_[]

	return galerkin
end 

"""
	gc::PetscReal,oc::PetscReal = PCMGGetGridComplexity(petsclib::PetscLibType, pc::AbstractPC) 
compute operator and grid complexity of the `PCMG` hierarchy

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `gc` - grid complexity, \\frac{\\sum_i n_i}{n_0}, where n_0 is the number of unknowns on the finest grid
- `oc` - operator complexity, \\frac{\\sum_i nnz_i}{nnz_0}, where nnz_0 is the number of nonzeros on the finest grid

Level: advanced

See also: `PCMG`, `PCMGGetLevels()`, `PCMGSetLevels()`

# External Links
$(_doc_external("PC/PCMGGetGridComplexity"))
"""
function PCMGGetGridComplexity(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetGridComplexity, (petsclib, pc)))
end

@for_petsc function PCMGGetGridComplexity(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetGridComplexity", "pc")
	gc_ = Ref{$PetscReal}()
	oc_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCMGGetGridComplexity, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}, Ptr{$PetscReal}),
               pc, gc_, oc_,
              )

	gc = gc_[]
	oc = oc_[]

	return gc,oc
end 

"""
	mat::PetscMat = PCMGGetInjection(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the function to be used to inject primal vectors (i.e. solutions)
from level l to l-1.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply [Do not supply 0]

Output Parameter:
- `mat` - the restriction matrix (may be `NULL` if no injection is available).

Level: advanced

See also: `PCMG`, `PCMGSetInjection()`, `PCMGetGetRestriction()`

# External Links
$(_doc_external("PC/PCMGGetInjection"))
"""
function PCMGGetInjection(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetInjection, (petsclib, pc, l)))
end

@for_petsc function PCMGGetInjection(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetInjection", "pc")
	mat_ = Ref{CMat}()

    @chk ccall(
               (:PCMGGetInjection, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CMat}),
               pc, l, mat_,
              )

	mat = PetscMat(mat_[], petsclib; own = false)

	return mat
end 

"""
	mat::PetscMat = PCMGGetInterpolation(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the function to be used to calculate the
interpolation from l-1 to the lth level

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply [Do not supply 0]

Output Parameter:
- `mat` - the interpolation matrix, can be `NULL`

Level: advanced

See also: `PCMG`, `PCMGGetRestriction()`, `PCMGSetInterpolation()`, `PCMGGetRScale()`

# External Links
$(_doc_external("PC/PCMGGetInterpolation"))
"""
function PCMGGetInterpolation(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetInterpolation, (petsclib, pc, l)))
end

@for_petsc function PCMGGetInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetInterpolation", "pc")
	mat_ = Ref{CMat}()

    @chk ccall(
               (:PCMGGetInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CMat}),
               pc, l, mat_,
              )

	mat = PetscMat(mat_[], petsclib; own = false)

	return mat
end 

"""
	levels::PetscInt = PCMGGetLevels(petsclib::PetscLibType, pc::AbstractPC) 
Gets the number of levels to use with `PCMG`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `levels` - the number of levels

Level: advanced

See also: `PCMG`, `PCMGSetLevels()`

# External Links
$(_doc_external("PC/PCMGGetLevels"))
"""
function PCMGGetLevels(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetLevels, (petsclib, pc)))
end

@for_petsc function PCMGGetLevels(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetLevels", "pc")
	levels_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCMGGetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}),
               pc, levels_,
              )

	levels = levels_[]

	return levels
end 

"""
	PCMGGetRScale(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, rscale::AbstractPetscVec) 
Gets the pointwise scaling for the restriction operator from level l to l-1.

Collective

Input Parameters:
- `pc`     - the multigrid context
- `rscale` - the scaling
- `l`      - the level (0 is coarsest) to supply [Do not supply 0]

Level: advanced

See also: `PCMG`, `PCMGSetInterpolation()`, `PCMGGetRestriction()`, `PCMGGetInjection()`

# External Links
$(_doc_external("PC/PCMGGetRScale"))
"""
function PCMGGetRScale(petsclib::PetscLibType, pc::AbstractPC, l::Integer, rscale::AbstractPetscVec)
    throw(MethodError(PCMGGetRScale, (petsclib, pc, l, rscale)))
end

@for_petsc function PCMGGetRScale(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, rscale::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetRScale", "pc")
	rscale_ = Ref(rscale.ptr)

    @chk ccall(
               (:PCMGGetRScale, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CVec}),
               pc, l, rscale_,
              )

	rscale.ptr = rscale_[]

	return nothing
end 

"""
	mat::PetscMat = PCMGGetRestriction(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the function to be used to restrict dual (i.e. residual) vectors
from level l to l-1.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply [Do not supply 0]

Output Parameter:
- `mat` - the restriction matrix

Level: advanced

See also: `PCMG`, `PCMGGetInterpolation()`, `PCMGSetRestriction()`, `PCMGGetRScale()`, `PCMGGetInjection()`

# External Links
$(_doc_external("PC/PCMGGetRestriction"))
"""
function PCMGGetRestriction(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetRestriction, (petsclib, pc, l)))
end

@for_petsc function PCMGGetRestriction(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetRestriction", "pc")
	mat_ = Ref{CMat}()

    @chk ccall(
               (:PCMGGetRestriction, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CMat}),
               pc, l, mat_,
              )

	mat = PetscMat(mat_[], petsclib; own = false)

	return mat
end 

"""
	ksp::KSP = PCMGGetSmoother(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the `KSP` context to be used as smoother for
both pre- and post-smoothing.  Call both `PCMGGetSmootherUp()` and
`PCMGGetSmootherDown()` to use different functions for pre- and
post-smoothing.

Not Collective, ksp returned is parallel if pc is

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply

Output Parameter:
- `ksp` - the smoother

See also: `PCMG`, `PCMGGetSmootherUp()`, `PCMGGetSmootherDown()`, `PCMGGetCoarseSolve()`

# External Links
$(_doc_external("PC/PCMGGetSmoother"))
"""
function PCMGGetSmoother(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetSmoother, (petsclib, pc, l)))
end

@for_petsc function PCMGGetSmoother(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetSmoother", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCMGGetSmoother, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CKSP}),
               pc, l, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	ksp::KSP = PCMGGetSmootherDown(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the `KSP` context to be used as smoother before
coarse grid correction (pre-smoother).

Not Collective, ksp returned is parallel if pc is

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply

Output Parameter:
- `ksp` - the smoother

Level: advanced

See also: `PCMG`, `PCMGGetSmootherUp()`, `PCMGGetSmoother()`

# External Links
$(_doc_external("PC/PCMGGetSmootherDown"))
"""
function PCMGGetSmootherDown(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetSmootherDown, (petsclib, pc, l)))
end

@for_petsc function PCMGGetSmootherDown(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetSmootherDown", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCMGGetSmootherDown, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CKSP}),
               pc, l, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	ksp::KSP = PCMGGetSmootherUp(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt) 
Gets the KSP context to be used as smoother after
coarse grid correction (post-smoother).

Not Collective, ksp returned is parallel if pc is

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) to supply

Output Parameter:
- `ksp` - the smoother

Level: advanced

See also: `PCMG`, `PCMGGetSmootherDown()`

# External Links
$(_doc_external("PC/PCMGGetSmootherUp"))
"""
function PCMGGetSmootherUp(petsclib::PetscLibType, pc::AbstractPC, l::Integer)
    throw(MethodError(PCMGGetSmootherUp, (petsclib, pc, l)))
end

@for_petsc function PCMGGetSmootherUp(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetSmootherUp", "pc")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCMGGetSmootherUp, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CKSP}),
               pc, l, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	type::PCMGType = PCMGGetType(petsclib::PetscLibType, pc::AbstractPC) 
Finds the form of multigrid the `PCMG` is using  multiplicative, additive, full, or the Kaskade algorithm.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `type` - one of `PC_MG_MULTIPLICATIVE`, `PC_MG_ADDITIVE`, `PC_MG_FULL`, `PC_MG_KASKADE`, `PCMGCycleType`

Level: advanced

See also: `PCMGType`, `PCMG`, `PCMGGetLevels()`, `PCMGSetLevels()`, `PCMGSetType()`,
`PC_MG_MULTIPLICATIVE`, `PC_MG_ADDITIVE`, `PC_MG_FULL`, `PC_MG_KASKADE`

# External Links
$(_doc_external("PC/PCMGGetType"))
"""
function PCMGGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGGetType, (petsclib, pc)))
end

@for_petsc function PCMGGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGGetType", "pc")
	type_ = Ref{PCMGType}()

    @chk ccall(
               (:PCMGGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCMGType}),
               pc, type_,
              )

	type = type_[]

	return type
end 

"""
	PCMGMatResidualDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat) 
Default routine to calculate the residual.

Collective

Input Parameters:
- `mat` - the matrix
- `b`   - the right-hand side
- `x`   - the approximate solution

Output Parameter:
- `r` - location to store the residual

Level: developer

See also: `PCMG`, `PCMGSetMatResidual()`, `PCMGResidualDefault()`

# External Links
$(_doc_external("PC/PCMGMatResidualDefault"))
"""
function PCMGMatResidualDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat)
    throw(MethodError(PCMGMatResidualDefault, (petsclib, mat, b, x, r)))
end

@for_petsc function PCMGMatResidualDefault(petsclib::$UnionPetscLib, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat )
	b.ptr == C_NULL && throw_null_handle(b, "PCMGMatResidualDefault", "b")
	r.ptr == C_NULL && throw_null_handle(r, "PCMGMatResidualDefault", "r")

    @chk ccall(
               (:PCMGMatResidualDefault, $petsc_library),
               PetscErrorCode,
               (CMat, CMat, CMat, CMat),
               mat, b, x, r,
              )


	return nothing
end 

"""
	PCMGMatResidualTransposeDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat) 
Default routine to calculate the residual of the transposed linear system

Collective

Input Parameters:
- `mat` - the matrix
- `b`   - the right-hand side
- `x`   - the approximate solution

Output Parameter:
- `r` - location to store the residual

Level: developer

See also: `PCMG`, `PCMGSetMatResidualTranspose()`

# External Links
$(_doc_external("PC/PCMGMatResidualTransposeDefault"))
"""
function PCMGMatResidualTransposeDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat)
    throw(MethodError(PCMGMatResidualTransposeDefault, (petsclib, mat, b, x, r)))
end

@for_petsc function PCMGMatResidualTransposeDefault(petsclib::$UnionPetscLib, mat::AbstractPetscMat, b::AbstractPetscMat, x::AbstractPetscMat, r::AbstractPetscMat )
	b.ptr == C_NULL && throw_null_handle(b, "PCMGMatResidualTransposeDefault", "b")
	r.ptr == C_NULL && throw_null_handle(r, "PCMGMatResidualTransposeDefault", "r")

    @chk ccall(
               (:PCMGMatResidualTransposeDefault, $petsc_library),
               PetscErrorCode,
               (CMat, CMat, CMat, CMat),
               mat, b, x, r,
              )


	return nothing
end 

"""
	PCMGMultiplicativeSetCycles(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Sets the number of cycles to use for each preconditioner step
of multigrid when `PCMGType` is `PC_MG_MULTIPLICATIVE`

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `n`  - number of cycles (default is 1)

Options Database Key:
- `-pc_mg_multiplicative_cycles n` - set the number of cycles

Level: advanced

See also: `PCMGSetCycleTypeOnLevel()`, `PCMGSetCycleType()`, `PCMGCycleType`, `PCMGType`, `PC_MG_MULTIPLICATIVE`

# External Links
$(_doc_external("PC/PCMGMultiplicativeSetCycles"))
"""
function PCMGMultiplicativeSetCycles(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCMGMultiplicativeSetCycles, (petsclib, pc, n)))
end

@for_petsc function PCMGMultiplicativeSetCycles(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGMultiplicativeSetCycles", "pc")

    @chk ccall(
               (:PCMGMultiplicativeSetCycles, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCMGRegisterCoarseSpaceConstructor(petsclib::PetscLibType, name::String, fnc::Ptr{Cvoid}) 
Adds a method to the `PCMG` package for coarse space construction.

Not Collective, No Fortran Support

Input Parameters:
- `name`     - name of the constructor
- `function` - constructor routine, see `PCMGCoarseSpaceConstructorFn`

Level: advanced

See also: `PCMGCoarseSpaceConstructorFn`, `PCMG`, `PCMGGetCoarseSpaceConstructor()`, `PCRegister()`,
`PCMGSetAdaptCoarseSpaceType()`, `PCMG_ADAPT_EIGENVECTOR`, `PCMG_ADAPT_GENERALIZED_EIGENVECTOR`

# External Links
$(_doc_external("PC/PCMGRegisterCoarseSpaceConstructor"))
"""
function PCMGRegisterCoarseSpaceConstructor(petsclib::PetscLibType, name::String, fnc::Ptr{Cvoid})
    throw(MethodError(PCMGRegisterCoarseSpaceConstructor, (petsclib, name, fnc)))
end

@for_petsc function PCMGRegisterCoarseSpaceConstructor(petsclib::$UnionPetscLib, name::String, fnc::Ptr{Cvoid} )

    @chk ccall(
               (:PCMGRegisterCoarseSpaceConstructor, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, Ptr{Cvoid}),
               name, fnc,
              )


	return nothing
end 

"""
	PCMGResidualDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec) 
Default routine to calculate the residual.

Collective

Input Parameters:
- `mat` - the matrix
- `b`   - the right-hand side
- `x`   - the approximate solution

Output Parameter:
- `r` - location to store the residual

Level: developer

See also: `PCMG`, `PCMGSetResidual()`, `PCMGSetMatResidual()`

# External Links
$(_doc_external("PC/PCMGResidualDefault"))
"""
function PCMGResidualDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec)
    throw(MethodError(PCMGResidualDefault, (petsclib, mat, b, x, r)))
end

@for_petsc function PCMGResidualDefault(petsclib::$UnionPetscLib, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec )
	mat.ptr == C_NULL && throw_null_handle(mat, "PCMGResidualDefault", "mat")
	b.ptr == C_NULL && throw_null_handle(b, "PCMGResidualDefault", "b")
	x.ptr == C_NULL && throw_null_handle(x, "PCMGResidualDefault", "x")
	r.ptr == C_NULL && throw_null_handle(r, "PCMGResidualDefault", "r")

    @chk ccall(
               (:PCMGResidualDefault, $petsc_library),
               PetscErrorCode,
               (CMat, CVec, CVec, CVec),
               mat, b, x, r,
              )


	return nothing
end 

"""
	PCMGResidualTransposeDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec) 
Default routine to calculate the residual of the transposed linear system

Collective

Input Parameters:
- `mat` - the matrix
- `b`   - the right-hand side
- `x`   - the approximate solution

Output Parameter:
- `r` - location to store the residual

Level: developer

See also: `PCMG`, `PCMGSetResidualTranspose()`, `PCMGMatResidualTransposeDefault()`

# External Links
$(_doc_external("PC/PCMGResidualTransposeDefault"))
"""
function PCMGResidualTransposeDefault(petsclib::PetscLibType, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec)
    throw(MethodError(PCMGResidualTransposeDefault, (petsclib, mat, b, x, r)))
end

@for_petsc function PCMGResidualTransposeDefault(petsclib::$UnionPetscLib, mat::AbstractPetscMat, b::AbstractPetscVec, x::AbstractPetscVec, r::AbstractPetscVec )
	mat.ptr == C_NULL && throw_null_handle(mat, "PCMGResidualTransposeDefault", "mat")
	b.ptr == C_NULL && throw_null_handle(b, "PCMGResidualTransposeDefault", "b")
	x.ptr == C_NULL && throw_null_handle(x, "PCMGResidualTransposeDefault", "x")
	r.ptr == C_NULL && throw_null_handle(r, "PCMGResidualTransposeDefault", "r")

    @chk ccall(
               (:PCMGResidualTransposeDefault, $petsc_library),
               PetscErrorCode,
               (CMat, CVec, CVec, CVec),
               mat, b, x, r,
              )


	return nothing
end 

"""
	PCMGSetAdaptCR(petsclib::PetscLibType, pc::AbstractPC, cr::PetscBool) 
Monitor the coarse space quality using an auxiliary solve with compatible relaxation.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `cr` - flag for compatible relaxation

Options Database Key:
- `-pc_mg_adapt_cr (true|false)` - Turn on compatible relaxation

Level: intermediate

See also: `PCMG`, `PCMGGetAdaptCR()`, `PCMGSetAdaptInterpolation()`, `PCMGSetGalerkin()`, `PCMGGetAdaptCoarseSpaceType()`, `PCMGSetAdaptCoarseSpaceType()`

# External Links
$(_doc_external("PC/PCMGSetAdaptCR"))
"""
function PCMGSetAdaptCR(petsclib::PetscLibType, pc::AbstractPC, cr::PetscBool)
    throw(MethodError(PCMGSetAdaptCR, (petsclib, pc, cr)))
end

@for_petsc function PCMGSetAdaptCR(petsclib::$UnionPetscLib, pc::AbstractPC, cr::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetAdaptCR", "pc")

    @chk ccall(
               (:PCMGSetAdaptCR, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, cr,
              )


	return nothing
end 

"""
	PCMGSetAdaptCoarseSpaceType(petsclib::PetscLibType, pc::AbstractPC, ctype::PCMGCoarseSpaceType) 
Set the type of adaptive coarse space. Adapts or creates the interpolator based upon a vector space which should be accurately
captured by the next coarser mesh, and thus accurately interpolated.

Logically Collective

Input Parameters:
- `pc`    - the multigrid context
- `ctype` - the type of coarse space

Options Database Keys:
- `-pc_mg_adapt_interp_n nmodes`                                                                         - The number of modes to use
- `-pc_mg_adapt_interp_coarse_space (none|polynomial|harmonic|eigenvector|generalized_eigenvector|gdsw)` - The type of coarse space to use

Level: intermediate

See also: `PCMG`, `PCMGCoarseSpaceType`, `PCMGGetAdaptCoarseSpaceType()`, `PCMGSetGalerkin()`, `PCMGSetAdaptInterpolation()`, `DM`,
`PCMG_ADAPT_NONE`, `PCMG_ADAPT_POLYNOMIAL`, `PCMG_ADAPT_HARMONIC`, `PCMG_ADAPT_EIGENVECTOR`, `PCMG_ADAPT_GENERALIZED_EIGENVECTOR`,
`PCMG_ADAPT_GDSW`

# External Links
$(_doc_external("PC/PCMGSetAdaptCoarseSpaceType"))
"""
function PCMGSetAdaptCoarseSpaceType(petsclib::PetscLibType, pc::AbstractPC, ctype::PCMGCoarseSpaceType)
    throw(MethodError(PCMGSetAdaptCoarseSpaceType, (petsclib, pc, ctype)))
end

@for_petsc function PCMGSetAdaptCoarseSpaceType(petsclib::$UnionPetscLib, pc::AbstractPC, ctype::PCMGCoarseSpaceType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetAdaptCoarseSpaceType", "pc")

    @chk ccall(
               (:PCMGSetAdaptCoarseSpaceType, $petsc_library),
               PetscErrorCode,
               (CPC, PCMGCoarseSpaceType),
               pc, ctype,
              )


	return nothing
end 

"""
	PCMGSetAdaptInterpolation(petsclib::PetscLibType, pc::AbstractPC, adapt::PetscBool) 
Adapt the interpolator based upon a vector space which should be accurately captured by the next coarser mesh, and thus accurately interpolated.

Logically Collective

Input Parameters:
- `pc`    - the multigrid context
- `adapt` - flag for adaptation of the interpolator

Level: intermediate

See also: `PCMG`, `PCMGGetAdaptInterpolation()`, `PCMGSetGalerkin()`, `PCMGGetAdaptCoarseSpaceType()`, `PCMGSetAdaptCoarseSpaceType()`

# External Links
$(_doc_external("PC/PCMGSetAdaptInterpolation"))
"""
function PCMGSetAdaptInterpolation(petsclib::PetscLibType, pc::AbstractPC, adapt::PetscBool)
    throw(MethodError(PCMGSetAdaptInterpolation, (petsclib, pc, adapt)))
end

@for_petsc function PCMGSetAdaptInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, adapt::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetAdaptInterpolation", "pc")

    @chk ccall(
               (:PCMGSetAdaptInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, adapt,
              )


	return nothing
end 

"""
	PCMGSetCycleType(petsclib::PetscLibType, pc::AbstractPC, n::PCMGCycleType) 
Sets the type of cycles to use.  Use `PCMGSetCycleTypeOnLevel()` for more
complicated cycling.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `n`  - either `PC_MG_CYCLE_V` or `PC_MG_CYCLE_W`

Options Database Key:
- `-pc_mg_cycle_type (v|w)` - provide the cycle desired

Level: advanced

See also: `PCMG`, `PCMGSetCycleTypeOnLevel()`, `PCMGType`, `PCMGCycleType`, `PC_MG_CYCLE_V`, `PC_MG_CYCLE_W`

# External Links
$(_doc_external("PC/PCMGSetCycleType"))
"""
function PCMGSetCycleType(petsclib::PetscLibType, pc::AbstractPC, n::PCMGCycleType)
    throw(MethodError(PCMGSetCycleType, (petsclib, pc, n)))
end

@for_petsc function PCMGSetCycleType(petsclib::$UnionPetscLib, pc::AbstractPC, n::PCMGCycleType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetCycleType", "pc")

    @chk ccall(
               (:PCMGSetCycleType, $petsc_library),
               PetscErrorCode,
               (CPC, PCMGCycleType),
               pc, n,
              )


	return nothing
end 

"""
	PCMGSetCycleTypeOnLevel(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, c::PCMGCycleType) 
Sets the type of cycle (aka cycle index) to run on the specified level.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest)
- `c`  - either `PC_MG_CYCLE_V` or `PC_MG_CYCLE_W`

Level: advanced

See also: `PCMG`, `PCMGCycleType`, `PCMGSetCycleType()`

# External Links
$(_doc_external("PC/PCMGSetCycleTypeOnLevel"))
"""
function PCMGSetCycleTypeOnLevel(petsclib::PetscLibType, pc::AbstractPC, l::Integer, c::PCMGCycleType)
    throw(MethodError(PCMGSetCycleTypeOnLevel, (petsclib, pc, l, c)))
end

@for_petsc function PCMGSetCycleTypeOnLevel(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, c::PCMGCycleType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetCycleTypeOnLevel", "pc")

    @chk ccall(
               (:PCMGSetCycleTypeOnLevel, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, PCMGCycleType),
               pc, l, c,
              )


	return nothing
end 

"""
	PCMGSetDistinctSmoothUp(petsclib::PetscLibType, pc::AbstractPC) 
sets the up (post) smoother to be a separate `KSP` from the down (pre) smoother on all levels
and adds the suffix _up to the options name

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Options Database Key:
- `-pc_mg_distinct_smoothup (true|false)` - use distinct smoothing objects

Level: advanced

See also: `PCMG`, `PCMGSetNumberSmooth()`

# External Links
$(_doc_external("PC/PCMGSetDistinctSmoothUp"))
"""
function PCMGSetDistinctSmoothUp(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMGSetDistinctSmoothUp, (petsclib, pc)))
end

@for_petsc function PCMGSetDistinctSmoothUp(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetDistinctSmoothUp", "pc")

    @chk ccall(
               (:PCMGSetDistinctSmoothUp, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCMGSetGalerkin(petsclib::PetscLibType, pc::AbstractPC, use::PCMGGalerkinType) 
Causes the coarser grid matrices to be computed from the
finest grid via the Galerkin process: A_{i-1} = r_i * A_i * p_i.

Logically Collective

Input Parameters:
- `pc`  - the multigrid context
- `use` - one of `PC_MG_GALERKIN_BOTH`, `PC_MG_GALERKIN_PMAT`, `PC_MG_GALERKIN_MAT`, or `PC_MG_GALERKIN_NONE`

Options Database Key:
- `-pc_mg_galerkin (both|pmat|mat|none)` - set the matrices to form via the Galerkin process

Level: intermediate

See also: `PCMG`, `PCMGGetGalerkin()`, `PCMGGalerkinType`, `PC_MG_GALERKIN_BOTH`, `PC_MG_GALERKIN_PMAT`, `PC_MG_GALERKIN_MAT`, `PC_MG_GALERKIN_NONE`

# External Links
$(_doc_external("PC/PCMGSetGalerkin"))
"""
function PCMGSetGalerkin(petsclib::PetscLibType, pc::AbstractPC, use::PCMGGalerkinType)
    throw(MethodError(PCMGSetGalerkin, (petsclib, pc, use)))
end

@for_petsc function PCMGSetGalerkin(petsclib::$UnionPetscLib, pc::AbstractPC, use::PCMGGalerkinType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetGalerkin", "pc")

    @chk ccall(
               (:PCMGSetGalerkin, $petsc_library),
               PetscErrorCode,
               (CPC, PCMGGalerkinType),
               pc, use,
              )


	return nothing
end 

"""
	PCMGSetInjection(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, mat::AbstractPetscMat) 
Sets the function to be used to inject primal (i.e. solution) vectors
from level l to l-1.

Logically Collective

Input Parameters:
- `pc`  - the multigrid context
- `l`   - the level (0 is coarsest) to supply [Do not supply 0]
- `mat` - the injection matrix

Level: advanced

See also: `PCMG`, `PCMGSetRestriction()`

# External Links
$(_doc_external("PC/PCMGSetInjection"))
"""
function PCMGSetInjection(petsclib::PetscLibType, pc::AbstractPC, l::Integer, mat::AbstractPetscMat)
    throw(MethodError(PCMGSetInjection, (petsclib, pc, l, mat)))
end

@for_petsc function PCMGSetInjection(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetInjection", "pc")
	mat.ptr == C_NULL && throw_null_handle(mat, "PCMGSetInjection", "mat")

    @chk ccall(
               (:PCMGSetInjection, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CMat),
               pc, l, mat,
              )


	return nothing
end 

"""
	PCMGSetInterpolation(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, mat::AbstractPetscMat) 
Sets the function to be used to calculate the
interpolation from l-1 to the lth level

Logically Collective

Input Parameters:
- `pc`  - the multigrid context
- `mat` - the interpolation operator
- `l`   - the level (0 is coarsest) to supply [do not supply 0]

Level: advanced

See also: `PCMG`, `PCMGSetRestriction()`

# External Links
$(_doc_external("PC/PCMGSetInterpolation"))
"""
function PCMGSetInterpolation(petsclib::PetscLibType, pc::AbstractPC, l::Integer, mat::AbstractPetscMat)
    throw(MethodError(PCMGSetInterpolation, (petsclib, pc, l, mat)))
end

@for_petsc function PCMGSetInterpolation(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetInterpolation", "pc")

    @chk ccall(
               (:PCMGSetInterpolation, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CMat),
               pc, l, mat,
              )


	return nothing
end 

"""
	PCMGSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::PetscInt, comms::Union{Ptr, Vector{MPI_Comm}}) 
Sets the number of levels to use with `PCMG`.
Must be called before any other `PCMG` routine.

Logically Collective

Input Parameters:
- `pc`     - the preconditioner context
- `levels` - the number of levels
- `comms`  - optional communicators for each level; this is to allow solving the coarser problems
on smaller sets of processes. For processes that are not included in the computation
you must pass `MPI_COMM_NULL`. Use comms = `NULL` to specify that all processes
should participate in each level of problem.

Options Database Key:
- `-pc_mg_levels levels` - set the number of levels to use

Level: intermediate

See also: `PCMGSetType()`, `PCMGGetLevels()`

# External Links
$(_doc_external("PC/PCMGSetLevels"))
"""
function PCMGSetLevels(petsclib::PetscLibType, pc::AbstractPC, levels::Integer, comms::Union{Ptr, Vector{MPI_Comm}})
    throw(MethodError(PCMGSetLevels, (petsclib, pc, levels, comms)))
end

@for_petsc function PCMGSetLevels(petsclib::$UnionPetscLib, pc::AbstractPC, levels::$PetscInt, comms::Union{Ptr, Vector{MPI_Comm}} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetLevels", "pc")

    @chk ccall(
               (:PCMGSetLevels, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{MPI_Comm}),
               pc, levels, comms,
              )


	return nothing
end 

"""
	PCMGSetNumberSmooth(petsclib::PetscLibType, pc::AbstractPC, n::PetscInt) 
Sets the number of pre and post-smoothing steps to use
on all levels.  Use `PCMGDistinctSmoothUp()` to create separate up and down smoothers if you want different numbers of
pre- and post-smoothing steps.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `n`  - the number of smoothing steps

Options Database Key:
- `-mg_levels_ksp_max_it n` - Sets number of pre and post-smoothing steps

Level: advanced

See also: `PCMG`, `PCMGSetDistinctSmoothUp()`

# External Links
$(_doc_external("PC/PCMGSetNumberSmooth"))
"""
function PCMGSetNumberSmooth(petsclib::PetscLibType, pc::AbstractPC, n::Integer)
    throw(MethodError(PCMGSetNumberSmooth, (petsclib, pc, n)))
end

@for_petsc function PCMGSetNumberSmooth(petsclib::$UnionPetscLib, pc::AbstractPC, n::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetNumberSmooth", "pc")

    @chk ccall(
               (:PCMGSetNumberSmooth, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, n,
              )


	return nothing
end 

"""
	PCMGSetOperators(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, Amat::AbstractPetscMat, Pmat::AbstractPetscMat) 
Sets operator and matrix from which to construct a preconditioner for lth level

Logically Collective

Input Parameters:
- `pc`   - the multigrid context
- `Amat` - the operator
- `Pmat` - the preconditioning operator
- `l`    - the level (0 is the coarsest) to supply

Level: advanced

See also: `PCMG`, `PCMGSetGalerkin()`, `PCMGSetRestriction()`, `PCMGSetInterpolation()`

# External Links
$(_doc_external("PC/PCMGSetOperators"))
"""
function PCMGSetOperators(petsclib::PetscLibType, pc::AbstractPC, l::Integer, Amat::AbstractPetscMat, Pmat::AbstractPetscMat)
    throw(MethodError(PCMGSetOperators, (petsclib, pc, l, Amat, Pmat)))
end

@for_petsc function PCMGSetOperators(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, Amat::AbstractPetscMat, Pmat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetOperators", "pc")
	Amat.ptr == C_NULL && throw_null_handle(Amat, "PCMGSetOperators", "Amat")
	Pmat.ptr == C_NULL && throw_null_handle(Pmat, "PCMGSetOperators", "Pmat")

    @chk ccall(
               (:PCMGSetOperators, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CMat, CMat),
               pc, l, Amat, Pmat,
              )


	return nothing
end 

"""
	PCMGSetR(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, c::AbstractPetscVec) 
Sets the vector to be used to store the residual on a particular level.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) this is to be used for
- `c`  - the Vec

Level: advanced

See also: `PCMG`, `PCMGSetRhs()`, `PCMGSetX()`

# External Links
$(_doc_external("PC/PCMGSetR"))
"""
function PCMGSetR(petsclib::PetscLibType, pc::AbstractPC, l::Integer, c::AbstractPetscVec)
    throw(MethodError(PCMGSetR, (petsclib, pc, l, c)))
end

@for_petsc function PCMGSetR(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, c::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetR", "pc")

    @chk ccall(
               (:PCMGSetR, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CVec),
               pc, l, c,
              )


	return nothing
end 

"""
	PCMGSetRScale(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, rscale::AbstractPetscVec) 
Sets the pointwise scaling for the restriction operator from level l to l-1.

Logically Collective

Input Parameters:
- `pc`     - the multigrid context
- `l`      - the level (0 is coarsest) to supply [Do not supply 0]
- `rscale` - the scaling

Level: advanced

See also: `PCMG`, `PCMGSetInterpolation()`, `PCMGSetRestriction()`, `PCMGGetRScale()`, `PCMGSetInjection()`

# External Links
$(_doc_external("PC/PCMGSetRScale"))
"""
function PCMGSetRScale(petsclib::PetscLibType, pc::AbstractPC, l::Integer, rscale::AbstractPetscVec)
    throw(MethodError(PCMGSetRScale, (petsclib, pc, l, rscale)))
end

@for_petsc function PCMGSetRScale(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, rscale::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetRScale", "pc")

    @chk ccall(
               (:PCMGSetRScale, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CVec),
               pc, l, rscale,
              )


	return nothing
end 

"""
	PCMGSetResidual(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, residual::external, mat::AbstractPetscMat) 
Sets the function to be used to calculate the residual on the lth level.

Logically Collective

Input Parameters:
- `pc`       - the multigrid context
- `l`        - the level (0 is coarsest) to supply
- `residual` - function used to form residual, if none is provided the previously provide one is used, if no
previous one were provided then a default is used
- `mat`      - matrix associated with residual

Level: advanced

See also: `PCMG`, `PCMGResidualDefault()`

# External Links
$(_doc_external("PC/PCMGSetResidual"))
"""
function PCMGSetResidual(petsclib::PetscLibType, pc::AbstractPC, l::Integer, residual::external, mat::AbstractPetscMat)
    throw(MethodError(PCMGSetResidual, (petsclib, pc, l, residual, mat)))
end

@for_petsc function PCMGSetResidual(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, residual::external, mat::AbstractPetscMat )

    @chk ccall(
               (:PCMGSetResidual, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, external, CMat),
               pc, l, residual, mat,
              )


	return nothing
end 

"""
	PCMGSetResidualTranspose(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, residualt::external, mat::AbstractPetscMat) 
Sets the function to be used to calculate the residual of the transposed linear system
on the lth level.

Logically Collective

Input Parameters:
- `pc`        - the multigrid context
- `l`         - the level (0 is coarsest) to supply
- `residualt` - function used to form transpose of residual, if none is provided the previously provide one is used, if no
previous one were provided then a default is used
- `mat`       - matrix associated with residual

Level: advanced

See also: `PCMG`, `PCMGResidualTransposeDefault()`

# External Links
$(_doc_external("PC/PCMGSetResidualTranspose"))
"""
function PCMGSetResidualTranspose(petsclib::PetscLibType, pc::AbstractPC, l::Integer, residualt::external, mat::AbstractPetscMat)
    throw(MethodError(PCMGSetResidualTranspose, (petsclib, pc, l, residualt, mat)))
end

@for_petsc function PCMGSetResidualTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, residualt::external, mat::AbstractPetscMat )

    @chk ccall(
               (:PCMGSetResidualTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, external, CMat),
               pc, l, residualt, mat,
              )


	return nothing
end 

"""
	PCMGSetRestriction(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, mat::AbstractPetscMat) 
Sets the function to be used to restrict dual vectors
from level l to l-1.

Logically Collective

Input Parameters:
- `pc`  - the multigrid context
- `l`   - the level (0 is coarsest) to supply [Do not supply 0]
- `mat` - the restriction matrix

Level: advanced

See also: `PCMG`, `PCMGSetInterpolation()`

# External Links
$(_doc_external("PC/PCMGSetRestriction"))
"""
function PCMGSetRestriction(petsclib::PetscLibType, pc::AbstractPC, l::Integer, mat::AbstractPetscMat)
    throw(MethodError(PCMGSetRestriction, (petsclib, pc, l, mat)))
end

@for_petsc function PCMGSetRestriction(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, mat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetRestriction", "pc")
	mat.ptr == C_NULL && throw_null_handle(mat, "PCMGSetRestriction", "mat")

    @chk ccall(
               (:PCMGSetRestriction, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CMat),
               pc, l, mat,
              )


	return nothing
end 

"""
	PCMGSetRhs(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, c::AbstractPetscVec) 
Sets the vector to be used to store the right-hand side on a particular level.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) this is to be used for
- `c`  - the Vec

Level: advanced

See also: `PCMG`, `PCMGSetX()`, `PCMGSetR()`

# External Links
$(_doc_external("PC/PCMGSetRhs"))
"""
function PCMGSetRhs(petsclib::PetscLibType, pc::AbstractPC, l::Integer, c::AbstractPetscVec)
    throw(MethodError(PCMGSetRhs, (petsclib, pc, l, c)))
end

@for_petsc function PCMGSetRhs(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, c::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetRhs", "pc")

    @chk ccall(
               (:PCMGSetRhs, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CVec),
               pc, l, c,
              )


	return nothing
end 

"""
	PCMGSetType(petsclib::PetscLibType, pc::AbstractPC, form::PCMGType) 
Determines the type of multigrid to use, either
multiplicative, additive, full, or the Kaskade algorithm.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `form` - multigrid form, one of `PC_MG_MULTIPLICATIVE`, `PC_MG_ADDITIVE`, `PC_MG_FULL`, `PC_MG_KASKADE`

Options Database Key:
- `-pc_mg_type (multiplicative|additive|full|kaskade)` - Sets the type

Level: advanced

See also: `PCMGType`, `PCMG`, `PCMGGetLevels()`, `PCMGSetLevels()`, `PCMGGetType()`, `PCMGCycleType`,
`PC_MG_MULTIPLICATIVE`, `PC_MG_ADDITIVE`, `PC_MG_FULL`, `PC_MG_KASKADE`

# External Links
$(_doc_external("PC/PCMGSetType"))
"""
function PCMGSetType(petsclib::PetscLibType, pc::AbstractPC, form::PCMGType)
    throw(MethodError(PCMGSetType, (petsclib, pc, form)))
end

@for_petsc function PCMGSetType(petsclib::$UnionPetscLib, pc::AbstractPC, form::PCMGType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetType", "pc")

    @chk ccall(
               (:PCMGSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCMGType),
               pc, form,
              )


	return nothing
end 

"""
	PCMGSetX(petsclib::PetscLibType, pc::AbstractPC, l::PetscInt, c::AbstractPetscVec) 
Sets the vector to be used to store the solution on a particular level.

Logically Collective

Input Parameters:
- `pc` - the multigrid context
- `l`  - the level (0 is coarsest) this is to be used for (do not supply the finest level)
- `c`  - the Vec

Level: advanced

See also: `PCMG`, `PCMGSetRhs()`, `PCMGSetR()`

# External Links
$(_doc_external("PC/PCMGSetX"))
"""
function PCMGSetX(petsclib::PetscLibType, pc::AbstractPC, l::Integer, c::AbstractPetscVec)
    throw(MethodError(PCMGSetX, (petsclib, pc, l, c)))
end

@for_petsc function PCMGSetX(petsclib::$UnionPetscLib, pc::AbstractPC, l::$PetscInt, c::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMGSetX", "pc")

    @chk ccall(
               (:PCMGSetX, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, CVec),
               pc, l, c,
              )


	return nothing
end 

"""
	innerksp::KSP = PCMPIGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` created by the `PCMPI`

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `innerksp` - the inner `KSP`

Level: advanced

See also: `KSP`, `PCMPI`, `PCREDISTRIBUTE`

# External Links
$(_doc_external("PC/PCMPIGetKSP"))
"""
function PCMPIGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMPIGetKSP, (petsclib, pc)))
end

@for_petsc function PCMPIGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMPIGetKSP", "pc")
	innerksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCMPIGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, innerksp_,
              )

	innerksp = KSP(innerksp_[], petsclib; own = false)

	return innerksp
end 

"""
	PCMPIServerAddressesDestroy(petsclib::PetscLibType, ctx::Ptr{Cvoid}) 
Destroys a `PCMPIServerAddresses` context, unmapping its shared-memory addresses

Logically Collective

Input Parameter:
- `ctx` - pointer to the `PCMPIServerAddresses` structure to free

Level: developer

See also: `PCMPI`, `PetscShmgetMapAddresses()`, `PetscShmgetUnmapAddresses()`, `PetscObjectContainerCompose()`

# External Links
$(_doc_external("Sys/PCMPIServerAddressesDestroy"))
"""
function PCMPIServerAddressesDestroy(petsclib::PetscLibType, ctx::Ptr{Cvoid})
    throw(MethodError(PCMPIServerAddressesDestroy, (petsclib, ctx)))
end

@for_petsc function PCMPIServerAddressesDestroy(petsclib::$UnionPetscLib, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCMPIServerAddressesDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{Cvoid},),
               ctx,
              )


	return nothing
end 

"""
	PCMPIServerBegin(petsclib::PetscLibType) 
starts a server that runs on the `rank != 0` MPI processes waiting to process requests for
parallel `KSP` solves and management of parallel `KSP` objects.

Logically Collective on all MPI processes except rank 0

Options Database Keys:
- `-mpi_linear_solver_server`                   - causes the PETSc program to start in MPI linear solver server mode where only the first MPI rank runs user code
- `-mpi_linear_solver_server_view`              - displays information about all the linear systems solved by the MPI linear solver server at the conclusion of the program
- `-mpi_linear_solver_server_use_shared_memory` - use shared memory when communicating matrices and vectors to server processes (default where supported)

Level: developer

See also: `PCMPIServerEnd()`, `PCMPI`, `KSPCheckPCMPI()`

# External Links
$(_doc_external("PC/PCMPIServerBegin"))
"""
function PCMPIServerBegin(petsclib::PetscLibType)
    throw(MethodError(PCMPIServerBegin, (petsclib, )))
end

@for_petsc function PCMPIServerBegin(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCMPIServerBegin, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCMPIServerEnd(petsclib::PetscLibType) 
ends a server that runs on the rank != 0 MPI processes waiting to process requests for
parallel KSP solves and management of parallel `KSP` objects.

Logically Collective on all MPI ranks except 0

Level: developer

See also: `PCMPIServerBegin()`, `PCMPI`, `KSPCheckPCMPI()`

# External Links
$(_doc_external("PC/PCMPIServerEnd"))
"""
function PCMPIServerEnd(petsclib::PetscLibType)
    throw(MethodError(PCMPIServerEnd, (petsclib, )))
end

@for_petsc function PCMPIServerEnd(petsclib::$UnionPetscLib)

    @chk ccall(
               (:PCMPIServerEnd, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	PCMatApply(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat) 
Applies the preconditioner to multiple vectors stored as a `MATDENSE`. Like `PCApply()`, `Y` and `X` must be different matrices.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `X`  - block of input vectors

Output Parameter:
- `Y` - block of output vectors

Level: developer

See also: `PC`, `PCApply()`, `KSPMatSolve()`

# External Links
$(_doc_external("PC/PCMatApply"))
"""
function PCMatApply(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat)
    throw(MethodError(PCMatApply, (petsclib, pc, X, Y)))
end

@for_petsc function PCMatApply(petsclib::$UnionPetscLib, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat )

    @chk ccall(
               (:PCMatApply, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, CMat),
               pc, X, Y,
              )


	return nothing
end 

"""
	PCMatApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat) 
Applies the transpose of preconditioner to multiple vectors stored as a `MATDENSE`. Like `PCApplyTranspose()`, `Y` and `X` must be different matrices.

Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `X`  - block of input vectors

Output Parameter:
- `Y` - block of output vectors

Level: developer

See also: `PC`, `PCApplyTranspose()`, `KSPMatSolveTranspose()`

# External Links
$(_doc_external("PC/PCMatApplyTranspose"))
"""
function PCMatApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat)
    throw(MethodError(PCMatApplyTranspose, (petsclib, pc, X, Y)))
end

@for_petsc function PCMatApplyTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, X::AbstractPetscMat, Y::AbstractPetscMat )

    @chk ccall(
               (:PCMatApplyTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, CMat),
               pc, X, Y,
              )


	return nothing
end 

"""
	matop::MatOperation = PCMatGetApplyOperation(petsclib::PetscLibType, pc::AbstractPC) 
Get which matrix operation of the matrix implements `PCApply()` for `PCMAT`.

Logically collective

Input Parameter:
- `pc` - An instance of `PCMAT`

Output Parameter:
- `matop` - The `MatOperation`

Level: intermediate

See also: `PCMAT`, `PCMatSetApplyOperation()`, `PCApply()`, `MatOperation`

# External Links
$(_doc_external("PC/PCMatGetApplyOperation"))
"""
function PCMatGetApplyOperation(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCMatGetApplyOperation, (petsclib, pc)))
end

@for_petsc function PCMatGetApplyOperation(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMatGetApplyOperation", "pc")
	matop_ = Ref{MatOperation}()

    @chk ccall(
               (:PCMatGetApplyOperation, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatOperation}),
               pc, matop_,
              )

	matop = matop_[]

	return matop
end 

"""
	PCMatSetApplyOperation(petsclib::PetscLibType, pc::AbstractPC, matop::MatOperation) 
Set which matrix operation of the matrix implements `PCApply()` for `PCMAT`.

Logically collective

Input Parameters:
- `pc`    - An instance of `PCMAT`
- `matop` - The selected `MatOperation`

Level: intermediate

See also: `PCMAT`, `PCMatGetApplyOperation()`, `PCApply()`, `MatOperation`

# External Links
$(_doc_external("PC/PCMatSetApplyOperation"))
"""
function PCMatSetApplyOperation(petsclib::PetscLibType, pc::AbstractPC, matop::MatOperation)
    throw(MethodError(PCMatSetApplyOperation, (petsclib, pc, matop)))
end

@for_petsc function PCMatSetApplyOperation(petsclib::$UnionPetscLib, pc::AbstractPC, matop::MatOperation )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCMatSetApplyOperation", "pc")

    @chk ccall(
               (:PCMatSetApplyOperation, $petsc_library),
               PetscErrorCode,
               (CPC, MatOperation),
               pc, matop,
              )


	return nothing
end 

"""
	PCModifySubMatrices(petsclib::PetscLibType, pc::AbstractPC, nsub::PetscInt, row::Vector{<:AbstractIS}, col::Vector{<:AbstractIS}, submat::Vector{<:AbstractPetscMat}, ctx::Ptr{Cvoid}) 
Calls an optional user-defined routine within
certain preconditioners if one has been set with `PCSetModifySubMatrices()`.

Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `nsub`   - the number of local submatrices
- `row`    - an array of index sets that contain the global row numbers
that comprise each local submatrix
- `col`    - an array of index sets that contain the global column numbers
that comprise each local submatrix
- `submat` - array of local submatrices
- `ctx`    - optional user-defined context for private data for the
user-defined routine (may be `NULL`)

Output Parameter:
- `submat` - array of local submatrices (the entries of which may
have been modified)

Level: developer

See also: `PC`, `PCModifySubMatricesFn`, `PCSetModifySubMatrices()`

# External Links
$(_doc_external("PC/PCModifySubMatrices"))
"""
function PCModifySubMatrices(petsclib::PetscLibType, pc::AbstractPC, nsub::Integer, row::Vector{<:AbstractIS}, col::Vector{<:AbstractIS}, submat::Vector{<:AbstractPetscMat}, ctx::Ptr{Cvoid})
    throw(MethodError(PCModifySubMatrices, (petsclib, pc, nsub, row, col, submat, ctx)))
end

@for_petsc function PCModifySubMatrices(petsclib::$UnionPetscLib, pc::AbstractPC, nsub::$PetscInt, row::Vector{<:AbstractIS}, col::Vector{<:AbstractIS}, submat::Vector{<:AbstractPetscMat}, ctx::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCModifySubMatrices", "pc")

    @chk ccall(
               (:PCModifySubMatrices, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CIS}, Ptr{CIS}, Ptr{CMat}, Ptr{Cvoid}),
               pc, nsub, row, col, submat, ctx,
              )


	return nothing
end 

"""
	PCPARMSSetFill(petsclib::PetscLibType, pc::AbstractPC, lfil0::PetscInt, lfil1::PetscInt, lfil2::PetscInt) 
Sets the fill-in parameters for ILUT, ILUK and ARMS preconditioners.
Consider the original matrix A = [B F; E C] and the approximate version
M = [LB 0; E/UB I]*[UB LB\\F; 0 S].

Collective

Input Parameters:
- `pc`    - the preconditioner context
- `lfil0` - the level of fill-in kept in LB, UB, E/UB and LB\\F
- `lfil1` - the level of fill-in kept in S
- `lfil2` - the level of fill-in kept in the L and U parts of the LU factorization of S

Options Database Keys:
- `-pc_parms_lfil_ilu_arms` - set the amount of fill-in for ilut, iluk and arms
- `-pc_parms_lfil_schur`    - set the amount of fill-in for schur
- `-pc_parms_lfil_ilut_L_U` - set the amount of fill-in for ILUT L and U

Level: intermediate

See also: `PCPARMS`

# External Links
$(_doc_external("PC/PCPARMSSetFill"))
"""
function PCPARMSSetFill(petsclib::PetscLibType, pc::AbstractPC, lfil0::Integer, lfil1::Integer, lfil2::Integer)
    throw(MethodError(PCPARMSSetFill, (petsclib, pc, lfil0, lfil1, lfil2)))
end

@for_petsc function PCPARMSSetFill(petsclib::$UnionPetscLib, pc::AbstractPC, lfil0::$PetscInt, lfil1::$PetscInt, lfil2::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetFill", "pc")

    @chk ccall(
               (:PCPARMSSetFill, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, $PetscInt, $PetscInt),
               pc, lfil0, lfil1, lfil2,
              )


	return nothing
end 

"""
	PCPARMSSetGlobal(petsclib::PetscLibType, pc::AbstractPC, type::PCPARMSGlobalType) 
Sets the global preconditioner to be used in `PCPARMS`.

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - the global preconditioner type, one of
``
PC_PARMS_GLOBAL_RAS   - Restricted additive Schwarz
PC_PARMS_GLOBAL_SCHUR - Schur complement
PC_PARMS_GLOBAL_BJ    - Block Jacobi
``

Options Database Key:
- `-pc_parms_global [ras,schur,bj]` - Sets global preconditioner

Level: intermediate

See also: `PCPARMS`, `PCPARMSSetLocal()`

# External Links
$(_doc_external("PC/PCPARMSSetGlobal"))
"""
function PCPARMSSetGlobal(petsclib::PetscLibType, pc::AbstractPC, type::PCPARMSGlobalType)
    throw(MethodError(PCPARMSSetGlobal, (petsclib, pc, type)))
end

@for_petsc function PCPARMSSetGlobal(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCPARMSGlobalType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetGlobal", "pc")

    @chk ccall(
               (:PCPARMSSetGlobal, $petsc_library),
               PetscErrorCode,
               (CPC, PCPARMSGlobalType),
               pc, type,
              )


	return nothing
end 

"""
	PCPARMSSetLocal(petsclib::PetscLibType, pc::AbstractPC, type::PCPARMSLocalType) 
Sets the local preconditioner to be used in `PCPARMS`.

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - the local preconditioner type, one of
``
PC_PARMS_LOCAL_ILU0   - ILU0 preconditioner
PC_PARMS_LOCAL_ILUK   - ILU(k) preconditioner
PC_PARMS_LOCAL_ILUT   - ILUT preconditioner
PC_PARMS_LOCAL_ARMS   - ARMS preconditioner
``

Options Database Keys:
- `pc_parms_local [ilu0,iluk,ilut,arms]` - Sets local preconditioner

Level: intermediate

See also: `PCPARMS`, `PCPARMSSetGlobal()`, `PCPARMSSetNonsymPerm()`

# External Links
$(_doc_external("PC/PCPARMSSetLocal"))
"""
function PCPARMSSetLocal(petsclib::PetscLibType, pc::AbstractPC, type::PCPARMSLocalType)
    throw(MethodError(PCPARMSSetLocal, (petsclib, pc, type)))
end

@for_petsc function PCPARMSSetLocal(petsclib::$UnionPetscLib, pc::AbstractPC, type::PCPARMSLocalType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetLocal", "pc")

    @chk ccall(
               (:PCPARMSSetLocal, $petsc_library),
               PetscErrorCode,
               (CPC, PCPARMSLocalType),
               pc, type,
              )


	return nothing
end 

"""
	PCPARMSSetNonsymPerm(petsclib::PetscLibType, pc::AbstractPC, nonsym::PetscBool) 
Sets the type of permutation for the ARMS preconditioner: the standard
symmetric ARMS or the non-symmetric ARMS (ARMS-ddPQ).

Collective

Input Parameters:
- `pc`     - the preconditioner context
- `nonsym` - `PETSC_TRUE` indicates the non-symmetric ARMS is used;
`PETSC_FALSE` indicates the symmetric ARMS is used

Options Database Key:
- `-pc_parms_nonsymmetric_perm` - sets the use of nonsymmetric permutation

Level: intermediate

See also: `PCPARMS`

# External Links
$(_doc_external("PC/PCPARMSSetNonsymPerm"))
"""
function PCPARMSSetNonsymPerm(petsclib::PetscLibType, pc::AbstractPC, nonsym::PetscBool)
    throw(MethodError(PCPARMSSetNonsymPerm, (petsclib, pc, nonsym)))
end

@for_petsc function PCPARMSSetNonsymPerm(petsclib::$UnionPetscLib, pc::AbstractPC, nonsym::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetNonsymPerm", "pc")

    @chk ccall(
               (:PCPARMSSetNonsymPerm, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, nonsym,
              )


	return nothing
end 

"""
	PCPARMSSetSolveRestart(petsclib::PetscLibType, pc::AbstractPC, restart::PetscInt) 
Sets the number of iterations at which the
inner GMRES solver restarts.

Collective

Input Parameters:
- `pc`      - the preconditioner context
- `restart` - maximum dimension of the Krylov subspace

Options Database Key:
- `-pc_parms_max_dim` - sets the inner Krylov dimension

Level: intermediate

See also: `PCPARMS`, `PCPARMSSetSolveTolerances()`

# External Links
$(_doc_external("PC/PCPARMSSetSolveRestart"))
"""
function PCPARMSSetSolveRestart(petsclib::PetscLibType, pc::AbstractPC, restart::Integer)
    throw(MethodError(PCPARMSSetSolveRestart, (petsclib, pc, restart)))
end

@for_petsc function PCPARMSSetSolveRestart(petsclib::$UnionPetscLib, pc::AbstractPC, restart::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetSolveRestart", "pc")

    @chk ccall(
               (:PCPARMSSetSolveRestart, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, restart,
              )


	return nothing
end 

"""
	PCPARMSSetSolveTolerances(petsclib::PetscLibType, pc::AbstractPC, tol::PetscReal, maxits::PetscInt) 
Sets the convergence tolerance and the maximum iterations for the
inner GMRES solver, when the Schur global preconditioner is used.

Collective

Input Parameters:
- `pc`     - the preconditioner context
- `tol`    - the convergence tolerance
- `maxits` - the maximum number of iterations to use

Options Database Keys:
- `-pc_parms_solve_tol` - set the tolerance for local solve
- `-pc_parms_max_it`    - set the maximum number of inner iterations

Level: intermediate

See also: `PCPARMS`, `PCPARMSSetSolveRestart()`

# External Links
$(_doc_external("PC/PCPARMSSetSolveTolerances"))
"""
function PCPARMSSetSolveTolerances(petsclib::PetscLibType, pc::AbstractPC, tol::Real, maxits::Integer)
    throw(MethodError(PCPARMSSetSolveTolerances, (petsclib, pc, tol, maxits)))
end

@for_petsc function PCPARMSSetSolveTolerances(petsclib::$UnionPetscLib, pc::AbstractPC, tol::$PetscReal, maxits::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPARMSSetSolveTolerances", "pc")

    @chk ccall(
               (:PCPARMSSetSolveTolerances, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal, $PetscInt),
               pc, tol, maxits,
              )


	return nothing
end 

"""
	cellNumbering::PetscSection = PCPatchGetCellNumbering(petsclib::PetscLibType, pc::AbstractPC) 
Get the `PetscSection` that provides the numbering of the cells used to define patches in a `PCPATCH` preconditioner

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameter:
- `cellNumbering` - the `PetscSection` giving the cell numbering

Level: advanced

See also: `PCPATCH`, `PCPatchSetCellNumbering()`, `PetscSection`

# External Links
$(_doc_external("PC/PCPatchGetCellNumbering"))
"""
function PCPatchGetCellNumbering(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetCellNumbering, (petsclib, pc)))
end

@for_petsc function PCPatchGetCellNumbering(petsclib::$UnionPetscLib, pc::AbstractPC )
	cellNumbering_ = Ref{PetscSection}()

    @chk ccall(
               (:PCPatchGetCellNumbering, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscSection}),
               pc, cellNumbering_,
              )

	cellNumbering = cellNumbering_[]

	return cellNumbering
end 

"""
	ctype::PCPatchConstructType = PCPatchGetConstructType(petsclib::PetscLibType, pc::AbstractPC, noname::Ptr{Cvoid}) 
Get the strategy currently used to construct patches for a `PCPATCH` preconditioner

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameters:
- `ctype` - the `PCPatchConstructType`
- `func`  - the callback that builds the patches when `ctype` is `PC_PATCH_USER` or `PC_PATCH_PYTHON`; otherwise unchanged
- `ctx`   - the application context associated with `func`; otherwise unchanged

Calling sequence of `func`:
- `pc`                - the `PCPATCH` preconditioner
- `npatch`            - number of patches
- `patches`           - the `IS` that define each patch
- `patchIterationSet` - how the patches are iterated over
- `ctx`               - optional application context

Level: advanced

See also: `PCPATCH`, `PCPatchSetConstructType()`, `PCPatchConstructType`

# External Links
$(_doc_external("PC/PCPatchGetConstructType"))
"""
function PCPatchGetConstructType(petsclib::PetscLibType, pc::AbstractPC, noname::Ptr{Cvoid})
    throw(MethodError(PCPatchGetConstructType, (petsclib, pc, noname)))
end

@for_petsc function PCPatchGetConstructType(petsclib::$UnionPetscLib, pc::AbstractPC, noname::Ptr{Cvoid} )
	ctype_ = Ref{PCPatchConstructType}()

    @chk ccall(
               (:PCPatchGetConstructType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PCPatchConstructType}, Ptr{Cvoid}),
               pc, ctype_, noname,
              )

	ctype = ctype_[]

	return ctype
end 

"""
	flg::PetscBool = PCPatchGetPartitionOfUnity(petsclib::PetscLibType, pc::AbstractPC) 
Get whether the patch contributions are weighted by a partition of unity when combining local solves

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameter:
- `flg` - `PETSC_TRUE` if local patch updates are weighted by a partition of unity, `PETSC_FALSE` if they are summed directly

Level: intermediate

See also: `PCPATCH`, `PCPatchSetPartitionOfUnity()`

# External Links
$(_doc_external("PC/PCPatchGetPartitionOfUnity"))
"""
function PCPatchGetPartitionOfUnity(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetPartitionOfUnity, (petsclib, pc)))
end

@for_petsc function PCPatchGetPartitionOfUnity(petsclib::$UnionPetscLib, pc::AbstractPC )
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCPatchGetPartitionOfUnity, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = PCPatchGetPrecomputeElementTensors(petsclib::PetscLibType, pc::AbstractPC) 
Get whether element tensors are precomputed once and reused when assembling each patch matrix

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameter:
- `flg` - `PETSC_TRUE` if the element tensors are precomputed, `PETSC_FALSE` if they are recomputed for each patch

Level: intermediate

See also: `PCPATCH`, `PCPatchSetPrecomputeElementTensors()`, `PCPatchSetSaveOperators()`

# External Links
$(_doc_external("PC/PCPatchGetPrecomputeElementTensors"))
"""
function PCPatchGetPrecomputeElementTensors(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetPrecomputeElementTensors, (petsclib, pc)))
end

@for_petsc function PCPatchGetPrecomputeElementTensors(petsclib::$UnionPetscLib, pc::AbstractPC )
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCPatchGetPrecomputeElementTensors, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = PCPatchGetSaveOperators(petsclib::PetscLibType, pc::AbstractPC) 
Get whether the per-patch sub-matrices are built and kept between applications of the `PCPATCH` preconditioner

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameter:
- `flg` - `PETSC_TRUE` if the assembled sub-matrices are stored, `PETSC_FALSE` if they are rebuilt on demand

Level: intermediate

See also: `PCPATCH`, `PCPatchSetSaveOperators()`, `PCPatchSetPrecomputeElementTensors()`

# External Links
$(_doc_external("PC/PCPatchGetSaveOperators"))
"""
function PCPatchGetSaveOperators(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetSaveOperators, (petsclib, pc)))
end

@for_petsc function PCPatchGetSaveOperators(petsclib::$UnionPetscLib, pc::AbstractPC )
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:PCPatchGetSaveOperators, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	npatch::PetscInt,ksp::Vector{KSP} = PCPatchGetSubKSP(petsclib::PetscLibType, pc::AbstractPC) 
Get the per-patch `KSP` objects used to solve each local patch problem in a `PCPATCH` preconditioner

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameters:
- `npatch` - number of local patches (may be `NULL`)
- `ksp`    - newly allocated array of length `npatch` holding the per-patch `KSP` objects; the caller must free the array with `PetscFree()`

Level: advanced

See also: `PCPATCH`, `KSP`, `PCASMGetSubKSP()`

# External Links
$(_doc_external("PC/PCPatchGetSubKSP"))
"""
function PCPatchGetSubKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetSubKSP, (petsclib, pc)))
end

@for_petsc function PCPatchGetSubKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	npatch_ = Ref{$PetscInt}()
	ksp_ = Ref{Ptr{CKSP}}()

    @chk ccall(
               (:PCPatchGetSubKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{Ptr{CKSP}}),
               pc, npatch_, ksp_,
              )

	npatch = npatch_[]
	ksp = ksp_[] == C_NULL ? KSP{$PetscLib}[] : [KSP(p, petsclib; own = false) for p in unsafe_wrap(Array, ksp_[], npatch; own = false)]

	return npatch,ksp
end 

"""
	sub_mat_type::String = PCPatchGetSubMatType(petsclib::PetscLibType, pc::AbstractPC) 
Get the `MatType` used to store the per-patch sub-matrices in a `PCPATCH` preconditioner

Not Collective

Input Parameter:
- `pc` - the `PCPATCH` preconditioner

Output Parameter:
- `sub_mat_type` - the `MatType` used for the per-patch sub-matrices

Level: advanced

See also: `PCPATCH`, `PCPatchSetSubMatType()`, `MatType`

# External Links
$(_doc_external("PC/PCPatchGetSubMatType"))
"""
function PCPatchGetSubMatType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPatchGetSubMatType, (petsclib, pc)))
end

@for_petsc function PCPatchGetSubMatType(petsclib::$UnionPetscLib, pc::AbstractPC )
	sub_mat_type_ = Ref{MatType}()

    @chk ccall(
               (:PCPatchGetSubMatType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatType}),
               pc, sub_mat_type_,
              )

	sub_mat_type = sub_mat_type_[] == C_NULL ? "" : unsafe_string(sub_mat_type_[])

	return sub_mat_type
end 

"""
	PCPatchSetCellNumbering(petsclib::PetscLibType, pc::AbstractPC, cellNumbering::PetscSection) 
Set the `PetscSection` that provides a numbering of the cells used to define patches in a `PCPATCH` preconditioner

Logically Collective

Input Parameters:
- `pc`            - the `PCPATCH` preconditioner
- `cellNumbering` - the `PetscSection` giving the cell numbering; its reference count is incremented

Level: advanced

See also: `PCPATCH`, `PCPatchGetCellNumbering()`, `PetscSection`

# External Links
$(_doc_external("PC/PCPatchSetCellNumbering"))
"""
function PCPatchSetCellNumbering(petsclib::PetscLibType, pc::AbstractPC, cellNumbering::PetscSection)
    throw(MethodError(PCPatchSetCellNumbering, (petsclib, pc, cellNumbering)))
end

@for_petsc function PCPatchSetCellNumbering(petsclib::$UnionPetscLib, pc::AbstractPC, cellNumbering::PetscSection )

    @chk ccall(
               (:PCPatchSetCellNumbering, $petsc_library),
               PetscErrorCode,
               (CPC, PetscSection),
               pc, cellNumbering,
              )


	return nothing
end 

"""
	PCPatchSetComputeFunction(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute patch residuals

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `f`                - The patch residual vector
- `cellIS`           - An array of the cell numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchSetComputeOperator()`, `PCPatchGetComputeOperator()`, `PCPatchSetDiscretisationInfo()`, `PCPatchSetComputeFunctionInteriorFacets()`

# External Links
$(_doc_external("PC/PCPatchSetComputeFunction"))
"""
function PCPatchSetComputeFunction(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeFunction, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeFunction(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeFunction, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetComputeFunctionExteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute exterior facet integrals for patch residuals

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `f`                - The patch residual vector
- `facetIS`          - An array of the facet numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchSetComputeFunction()`, `PCPatchSetComputeFunctionInteriorFacets()`, `PCPatchSetComputeOperatorExteriorFacets()`, `PCPatchSetDiscretisationInfo()`

# External Links
$(_doc_external("PC/PCPatchSetComputeFunctionExteriorFacets"))
"""
function PCPatchSetComputeFunctionExteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeFunctionExteriorFacets, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeFunctionExteriorFacets(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeFunctionExteriorFacets, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetComputeFunctionInteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute facet integrals for patch residuals

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `f`                - The patch residual vector
- `facetIS`          - An array of the facet numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchSetComputeOperator()`, `PCPatchGetComputeOperator()`, `PCPatchSetDiscretisationInfo()`, `PCPatchSetComputeFunction()`

# External Links
$(_doc_external("PC/PCPatchSetComputeFunctionInteriorFacets"))
"""
function PCPatchSetComputeFunctionInteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeFunctionInteriorFacets, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeFunctionInteriorFacets(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeFunctionInteriorFacets, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetComputeOperator(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute patch matrices

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `mat`              - The patch matrix
- `facetIS`          - An array of the cell numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchGetComputeOperator()`, `PCPatchSetComputeFunction()`, `PCPatchSetDiscretisationInfo()`

# External Links
$(_doc_external("PC/PCPatchSetComputeOperator"))
"""
function PCPatchSetComputeOperator(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeOperator, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeOperator(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeOperator, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetComputeOperatorExteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute exterior facet integrals for patch matrices

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `mat`              - The patch matrix
- `facetIS`          - An array of the facet numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchSetComputeOperator()`, `PCPatchSetComputeOperatorInteriorFacets()`, `PCPatchSetComputeFunctionExteriorFacets()`, `PCPatchSetDiscretisationInfo()`

# External Links
$(_doc_external("PC/PCPatchSetComputeOperatorExteriorFacets"))
"""
function PCPatchSetComputeOperatorExteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeOperatorExteriorFacets, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeOperatorExteriorFacets(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeOperatorExteriorFacets, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetComputeOperatorInteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid}) 
Set the callback function used to compute facet integrals for patch matrices

Logically Collective

Input Parameters:
- `pc`   - The `PC`
- `func` - The callback function
- `ctx`  - The application context

Calling sequence of `func`:
- `pc`               - The `PC`
- `point`            - The point
- `x`                - The input solution (not used in linear problems)
- `mat`              - The patch matrix
- `facetIS`          - An array of the facet numbers
- `n`                - The size of `dofsArray`
- `dofsArray`        - The dofmap for the dofs to be solved for
- `dofsArrayWithAll` - The dofmap for all dofs on the patch
- `ctx`              - The application context

Level: advanced

See also: `PCPatchGetComputeOperator()`, `PCPatchSetComputeFunction()`, `PCPatchSetDiscretisationInfo()`

# External Links
$(_doc_external("PC/PCPatchSetComputeOperatorInteriorFacets"))
"""
function PCPatchSetComputeOperatorInteriorFacets(petsclib::PetscLibType, pc::AbstractPC, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetComputeOperatorInteriorFacets, (petsclib, pc, func, ctx)))
end

@for_petsc function PCPatchSetComputeOperatorInteriorFacets(petsclib::$UnionPetscLib, pc::AbstractPC, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetComputeOperatorInteriorFacets, $petsc_library),
               PetscErrorCode,
               (CPC, external, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetConstructType(petsclib::PetscLibType, pc::AbstractPC, ctype::PCPatchConstructType, func::external, ctx::Ptr{Cvoid}) 
Set the way patches are constructed for a `PCPATCH` preconditioner

Logically Collective

Input Parameters:
- `pc`    - the `PCPATCH` preconditioner
- `ctype` - the `PCPatchConstructType` selecting the patch construction strategy (e.g. `PC_PATCH_STAR`, `PC_PATCH_VANKA`, `PC_PATCH_PARDECOMP`, `PC_PATCH_USER`, `PC_PATCH_PYTHON`)
- `func`  - user callback that builds the patches, used only when `ctype` is `PC_PATCH_USER` or `PC_PATCH_PYTHON`; may be `NULL` otherwise
- `ctx`   - optional application context passed to `func`

Calling sequence of `func`:
- `pc`                - the `PCPATCH` preconditioner
- `npatch`            - number of patches
- `patches`           - the `IS` that define each patch
- `patchIterationSet` - how the patches are iterated over
- `ctx`               - optional application context

Level: advanced

See also: `PCPATCH`, `PCPatchGetConstructType()`, `PCPatchConstructType`

# External Links
$(_doc_external("PC/PCPatchSetConstructType"))
"""
function PCPatchSetConstructType(petsclib::PetscLibType, pc::AbstractPC, ctype::PCPatchConstructType, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(PCPatchSetConstructType, (petsclib, pc, ctype, func, ctx)))
end

@for_petsc function PCPatchSetConstructType(petsclib::$UnionPetscLib, pc::AbstractPC, ctype::PCPatchConstructType, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:PCPatchSetConstructType, $petsc_library),
               PetscErrorCode,
               (CPC, PCPatchConstructType, external, Ptr{Cvoid}),
               pc, ctype, func, ctx,
              )


	return nothing
end 

"""
	PCPatchSetDiscretisationInfo(petsclib::PetscLibType, pc::AbstractPC, nsubspaces::PetscInt, dms::Vector{<:AbstractPetscDM}, bs::Vector{PetscInt}, nodesPerCell::Vector{PetscInt}, cellNodeMap::PetscInt, subspaceOffsets::Vector{PetscInt}, numGhostBcs::PetscInt, ghostBcNodes::Vector{PetscInt}, numGlobalBcs::PetscInt, globalBcNodes::Vector{PetscInt}) 
Provide the per-subspace discretisation information required by a `PCPATCH` preconditioner to build patch problems

Logically Collective

Input Parameters:
- `pc`              - the `PCPATCH` preconditioner
- `nsubspaces`      - the number of discretisation subspaces (e.g. fields)
- `dms`             - array of length `nsubspaces` of `DM`s, one per subspace, from which the local sections and section `PetscSF`s are obtained
- `bs`              - array of length `nsubspaces` giving the block size of each subspace
- `nodesPerCell`    - array of length `nsubspaces` giving the number of nodes per cell for each subspace
- `cellNodeMap`     - array of length `nsubspaces`; entry `i` is a cell-to-node map (array) of length `(cEnd - cStart) * nodesPerCell[i]`
- `subspaceOffsets` - array of length `nsubspaces + 1` giving the starting global dof offset of each subspace
- `numGhostBcs`     - number of ghost (off-process) boundary-condition dofs
- `ghostBcNodes`    - array of length `numGhostBcs` of the ghost boundary-condition dof indices
- `numGlobalBcs`    - number of global boundary-condition dofs
- `globalBcNodes`   - array of length `numGlobalBcs` of the global boundary-condition dof indices

Level: advanced

See also: `PCPATCH`, `PCPatchSetComputeOperator()`, `PCPatchSetComputeFunction()`

# External Links
$(_doc_external("PC/PCPatchSetDiscretisationInfo"))
"""
function PCPatchSetDiscretisationInfo(petsclib::PetscLibType, pc::AbstractPC, nsubspaces::Integer, dms::Vector{<:AbstractPetscDM}, bs::AbstractVector{<:Number}, nodesPerCell::AbstractVector{<:Number}, cellNodeMap::Integer, subspaceOffsets::AbstractVector{<:Number}, numGhostBcs::Integer, ghostBcNodes::AbstractVector{<:Number}, numGlobalBcs::Integer, globalBcNodes::AbstractVector{<:Number})
    throw(MethodError(PCPatchSetDiscretisationInfo, (petsclib, pc, nsubspaces, dms, bs, nodesPerCell, cellNodeMap, subspaceOffsets, numGhostBcs, ghostBcNodes, numGlobalBcs, globalBcNodes)))
end

@for_petsc function PCPatchSetDiscretisationInfo(petsclib::$UnionPetscLib, pc::AbstractPC, nsubspaces::$PetscInt, dms::Vector{<:AbstractPetscDM}, bs::Vector{$PetscInt}, nodesPerCell::Vector{$PetscInt}, cellNodeMap::$PetscInt, subspaceOffsets::Vector{$PetscInt}, numGhostBcs::$PetscInt, ghostBcNodes::Vector{$PetscInt}, numGlobalBcs::$PetscInt, globalBcNodes::Vector{$PetscInt} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPatchSetDiscretisationInfo", "pc")

    @chk ccall(
               (:PCPatchSetDiscretisationInfo, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, Ptr{CDM}, Ptr{$PetscInt}, Ptr{$PetscInt}, Ptr{Ptr{$PetscInt}}, Ptr{$PetscInt}, $PetscInt, Ptr{$PetscInt}, $PetscInt, Ptr{$PetscInt}),
               pc, nsubspaces, dms, bs, nodesPerCell, cellNodeMap, subspaceOffsets, numGhostBcs, ghostBcNodes, numGlobalBcs, globalBcNodes,
              )


	return nothing
end 

"""
	PCPatchSetPartitionOfUnity(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Set whether the patch contributions should be weighted by a partition of unity when combining local solves

Logically Collective

Input Parameters:
- `pc`  - the `PCPATCH` preconditioner
- `flg` - `PETSC_TRUE` to weight local patch updates by a partition of unity, `PETSC_FALSE` to sum them directly

Level: intermediate

See also: `PCPATCH`, `PCPatchGetPartitionOfUnity()`

# External Links
$(_doc_external("PC/PCPatchSetPartitionOfUnity"))
"""
function PCPatchSetPartitionOfUnity(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCPatchSetPartitionOfUnity, (petsclib, pc, flg)))
end

@for_petsc function PCPatchSetPartitionOfUnity(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )

    @chk ccall(
               (:PCPatchSetPartitionOfUnity, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCPatchSetPrecomputeElementTensors(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Set whether element tensors should be precomputed once and reused when assembling each patch matrix

Logically Collective

Input Parameters:
- `pc`  - the `PCPATCH` preconditioner
- `flg` - `PETSC_TRUE` to precompute the element tensors, `PETSC_FALSE` to recompute them for each patch

Level: intermediate

See also: `PCPATCH`, `PCPatchGetPrecomputeElementTensors()`, `PCPatchSetSaveOperators()`

# External Links
$(_doc_external("PC/PCPatchSetPrecomputeElementTensors"))
"""
function PCPatchSetPrecomputeElementTensors(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCPatchSetPrecomputeElementTensors, (petsclib, pc, flg)))
end

@for_petsc function PCPatchSetPrecomputeElementTensors(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )

    @chk ccall(
               (:PCPatchSetPrecomputeElementTensors, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCPatchSetSaveOperators(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Set whether the per-patch sub-matrices should be built and kept, instead of being reassembled at each application

Logically Collective

Input Parameters:
- `pc`  - the `PCPATCH` preconditioner
- `flg` - `PETSC_TRUE` to store the assembled sub-matrices for each patch, `PETSC_FALSE` to rebuild them on demand

Level: intermediate

See also: `PCPATCH`, `PCPatchGetSaveOperators()`, `PCPatchSetPrecomputeElementTensors()`

# External Links
$(_doc_external("PC/PCPatchSetSaveOperators"))
"""
function PCPatchSetSaveOperators(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCPatchSetSaveOperators, (petsclib, pc, flg)))
end

@for_petsc function PCPatchSetSaveOperators(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )

    @chk ccall(
               (:PCPatchSetSaveOperators, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCPatchSetSubMatType(petsclib::PetscLibType, pc::AbstractPC, sub_mat_type::String) 
Set the `MatType` used to store the per-patch sub-matrices in a `PCPATCH` preconditioner

Logically Collective

Input Parameters:
- `pc`           - the `PCPATCH` preconditioner
- `sub_mat_type` - the `MatType` to use for the per-patch sub-matrices (e.g. `MATDENSE`, `MATSEQAIJ`)

Level: advanced

See also: `PCPATCH`, `PCPatchGetSubMatType()`, `MatType`

# External Links
$(_doc_external("PC/PCPatchSetSubMatType"))
"""
function PCPatchSetSubMatType(petsclib::PetscLibType, pc::AbstractPC, sub_mat_type::String)
    throw(MethodError(PCPatchSetSubMatType, (petsclib, pc, sub_mat_type)))
end

@for_petsc function PCPatchSetSubMatType(petsclib::$UnionPetscLib, pc::AbstractPC, sub_mat_type::String )

    @chk ccall(
               (:PCPatchSetSubMatType, $petsc_library),
               PetscErrorCode,
               (CPC, MatType),
               pc, sub_mat_type,
              )


	return nothing
end 

"""
	PCPostSolve(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP) 
Optional post-solve phase, intended for any
preconditioner-specific actions that must be performed after
the iterative solve itself.

Collective

Input Parameters:
- `pc`  - the `PC` preconditioner context
- `ksp` - the `KSP` Krylov subspace context

See also: `PC`, `KSPSetPostSolve()`, `KSPSetPreSolve()`, `PCPreSolve()`, `KSPSolve()`

# External Links
$(_doc_external("PC/PCPostSolve"))
"""
function PCPostSolve(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP)
    throw(MethodError(PCPostSolve, (petsclib, pc, ksp)))
end

@for_petsc function PCPostSolve(petsclib::$UnionPetscLib, pc::AbstractPC, ksp::AbstractKSP )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPostSolve", "pc")
	ksp.ptr == C_NULL && throw_null_handle(ksp, "PCPostSolve", "ksp")

    @chk ccall(
               (:PCPostSolve, $petsc_library),
               PetscErrorCode,
               (CPC, CKSP),
               pc, ksp,
              )


	return nothing
end 

"""
	PCPreSolve(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP) 
Optional pre-solve phase, intended for any preconditioner-specific actions that must be performed before
the iterative solve itself. Used in conjunction with `PCPostSolve()`

Collective

Input Parameters:
- `pc`  - the `PC` preconditioner context
- `ksp` - the Krylov subspace context

Level: developer

See also: `PC`, `PCPostSolve()`, `KSP`, `PCSetPostSetUp()`, `KSPSetPreSolve()`, `KSPSetPostSolve()`

# External Links
$(_doc_external("PC/PCPreSolve"))
"""
function PCPreSolve(petsclib::PetscLibType, pc::AbstractPC, ksp::AbstractKSP)
    throw(MethodError(PCPreSolve, (petsclib, pc, ksp)))
end

@for_petsc function PCPreSolve(petsclib::$UnionPetscLib, pc::AbstractPC, ksp::AbstractKSP )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPreSolve", "pc")
	ksp.ptr == C_NULL && throw_null_handle(ksp, "PCPreSolve", "ksp")

    @chk ccall(
               (:PCPreSolve, $petsc_library),
               PetscErrorCode,
               (CPC, CKSP),
               pc, ksp,
              )


	return nothing
end 

"""
	pyname::String = PCPythonGetType(petsclib::PetscLibType, pc::AbstractPC) 
Get the type of a `PC` object implemented in Python, a `PCPYTHON`.

Not Collective

Input Parameter:
- `pc`  - the preconditioner (`PC`) context.

Output Parameter:
- `pyname`  - full dotted Python name [package].module[.{class|function}]

Level: intermediate

See also: `PC`, `PCSHELL`, `PCCreate()`, `PCSetType()`, `PCPYTHON`, `PetscPythonInitialize()`, `PCPythonSetType()`

# External Links
$(_doc_external("PC/PCPythonGetType"))
"""
function PCPythonGetType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCPythonGetType, (petsclib, pc)))
end

@for_petsc function PCPythonGetType(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPythonGetType", "pc")
	pyname_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:PCPythonGetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{Cchar}}),
               pc, pyname_,
              )

	pyname = pyname_[] == C_NULL ? "" : unsafe_string(pyname_[])

	return pyname
end 

"""
	PCPythonSetType(petsclib::PetscLibType, pc::AbstractPC, pyname::String) 
Initialize a `PC` object implemented in Python, a `PCPYTHON`.

Collective

Input Parameters:
- `pc`  - the preconditioner (`PC`) context.
- `pyname`  - full dotted Python name [package].module[.{class|function}]

Options Database Key:
- `-pc_python_type pyname`  - python class

Level: intermediate

See also: `PC`, `PCSHELL`, `PCCreate()`, `PCSetType()`, `PCPYTHON`, `PetscPythonInitialize()`

# External Links
$(_doc_external("PC/PCPythonSetType"))
"""
function PCPythonSetType(petsclib::PetscLibType, pc::AbstractPC, pyname::String)
    throw(MethodError(PCPythonSetType, (petsclib, pc, pyname)))
end

@for_petsc function PCPythonSetType(petsclib::$UnionPetscLib, pc::AbstractPC, pyname::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCPythonSetType", "pc")

    @chk ccall(
               (:PCPythonSetType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, pyname,
              )


	return nothing
end 

"""
	innerksp::KSP = PCRedistributeGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` created by the `PCREDISTRIBUTE`

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `innerksp` - the inner `KSP`

Level: advanced

See also: `KSP`, `PCREDISTRIBUTE`

# External Links
$(_doc_external("PC/PCRedistributeGetKSP"))
"""
function PCRedistributeGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCRedistributeGetKSP, (petsclib, pc)))
end

@for_petsc function PCRedistributeGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCRedistributeGetKSP", "pc")
	innerksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCRedistributeGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, innerksp_,
              )

	innerksp = KSP(innerksp_[], petsclib; own = false)

	return innerksp
end 

"""
	PCReduceFailedReason(petsclib::PetscLibType, pc::AbstractPC) 
Reduce the failed reason among the MPI processes that share the `PC`

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Level: advanced

See also: `PC`, `PCCreate()`, `PCApply()`, `PCDestroy()`, `PCGetFailedReason()`, `PCSetFailedReason()`, `PCFailedReason`

# External Links
$(_doc_external("PC/PCReduceFailedReason"))
"""
function PCReduceFailedReason(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCReduceFailedReason, (petsclib, pc)))
end

@for_petsc function PCReduceFailedReason(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCReduceFailedReason", "pc")

    @chk ccall(
               (:PCReduceFailedReason, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	innerksp::KSP = PCRedundantGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the less parallel `KSP` created by the redundant `PC`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `innerksp` - the `KSP` on the smaller set of processes

Level: advanced

See also: `PCREDUNDANT`

# External Links
$(_doc_external("PC/PCRedundantGetKSP"))
"""
function PCRedundantGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCRedundantGetKSP, (petsclib, pc)))
end

@for_petsc function PCRedundantGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCRedundantGetKSP", "pc")
	innerksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCRedundantGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, innerksp_,
              )

	innerksp = KSP(innerksp_[], petsclib; own = false)

	return innerksp
end 

"""
	mat::PetscMat,pmat::PetscMat = PCRedundantGetOperators(petsclib::PetscLibType, pc::AbstractPC) 
gets the sequential linear system matrix and matrix used to construct the preconditioner

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `mat`  - the matrix
- `pmat` - the (possibly different) matrix used to construct the preconditioner

Level: advanced

See also: `PCREDUNDANT`

# External Links
$(_doc_external("PC/PCRedundantGetOperators"))
"""
function PCRedundantGetOperators(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCRedundantGetOperators, (petsclib, pc)))
end

@for_petsc function PCRedundantGetOperators(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCRedundantGetOperators", "pc")
	mat_ = Ref{CMat}()
	pmat_ = Ref{CMat}()

    @chk ccall(
               (:PCRedundantGetOperators, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CMat}, Ptr{CMat}),
               pc, mat_, pmat_,
              )

	mat = PetscMat(mat_[], petsclib; own = false)
	pmat = PetscMat(pmat_[], petsclib; own = false)

	return mat,pmat
end 

"""
	PCRedundantSetNumber(petsclib::PetscLibType, pc::AbstractPC, nredundant::PetscInt) 
Sets the number of redundant preconditioner contexts.

Logically Collective

Input Parameters:
- `pc`         - the preconditioner context
- `nredundant` - number of redundant preconditioner contexts; for example if you are using 64 MPI processes and
use an nredundant of 4 there will be 4 parallel solves each on 16 = 64/4 processes.

Level: advanced

See also: `PCREDUNDANT`

# External Links
$(_doc_external("PC/PCRedundantSetNumber"))
"""
function PCRedundantSetNumber(petsclib::PetscLibType, pc::AbstractPC, nredundant::Integer)
    throw(MethodError(PCRedundantSetNumber, (petsclib, pc, nredundant)))
end

@for_petsc function PCRedundantSetNumber(petsclib::$UnionPetscLib, pc::AbstractPC, nredundant::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCRedundantSetNumber", "pc")

    @chk ccall(
               (:PCRedundantSetNumber, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, nredundant,
              )


	return nothing
end 

"""
	PCRedundantSetScatter(petsclib::PetscLibType, pc::AbstractPC, in::VecScatter, out::VecScatter) 
Sets the scatter used to copy values into the
redundant local solve and the scatter to move them back into the global
vector.

Logically Collective

Input Parameters:
- `pc`  - the preconditioner context
- `in`  - the scatter to move the values in
- `out` - the scatter to move them out

Level: advanced

See also: `PCREDUNDANT`

# External Links
$(_doc_external("PC/PCRedundantSetScatter"))
"""
function PCRedundantSetScatter(petsclib::PetscLibType, pc::AbstractPC, in::VecScatter, out::VecScatter)
    throw(MethodError(PCRedundantSetScatter, (petsclib, pc, in, out)))
end

@for_petsc function PCRedundantSetScatter(petsclib::$UnionPetscLib, pc::AbstractPC, in::VecScatter, out::VecScatter )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCRedundantSetScatter", "pc")

    @chk ccall(
               (:PCRedundantSetScatter, $petsc_library),
               PetscErrorCode,
               (CPC, VecScatter, VecScatter),
               pc, in, out,
              )


	return nothing
end 

"""
	PCRegister(petsclib::PetscLibType, sname::String, fnc::external) 
Adds a method (`PCType`) to the PETSc preconditioner package.

Not collective. No Fortran Support

Input Parameters:
- `sname`    - name of a new user-defined solver
- `function` - routine to create the method context which will be stored in a `PC` when `PCSetType()` is called

See also: `PC`, `PCType`, `PCRegisterAll()`, `PCSetType()`, `PCShellSetContext()`, `PCShellSetApply()`, `PCSHELL`

# External Links
$(_doc_external("PC/PCRegister"))
"""
function PCRegister(petsclib::PetscLibType, sname::String, fnc::external)
    throw(MethodError(PCRegister, (petsclib, sname, fnc)))
end

@for_petsc function PCRegister(petsclib::$UnionPetscLib, sname::String, fnc::external )

    @chk ccall(
               (:PCRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, fnc,
              )


	return nothing
end 

"""
	PCReset(petsclib::PetscLibType, pc::AbstractPC) 
Resets a `PC` context to the state it was in before `PCSetUp()` was called, and removes any allocated `Vec` and `Mat` from its data structure

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Level: developer

See also: `PC`, `PCCreate()`, `PCSetUp()`

# External Links
$(_doc_external("PC/PCReset"))
"""
function PCReset(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCReset, (petsclib, pc)))
end

@for_petsc function PCReset(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCReset", "pc")

    @chk ccall(
               (:PCReset, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	its::PetscInt,lits::PetscInt = PCSORGetIterations(petsclib::PetscLibType, pc::AbstractPC) 
Gets the number of inner iterations to
be used by the SOR preconditioner. The default is 1.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameters:
- `lits` - number of local iterations, smoothings over just variables on processor
- `its`  - number of parallel iterations to use; each parallel iteration has lits local iterations

Options Database Keys:
- `-pc_sor_its its`   - Sets number of iterations
- `-pc_sor_lits lits` - Sets number of local iterations

Level: intermediate

See also: `PCSOR`, `PCSORSetOmega()`, `PCSORSetSymmetric()`, `PCSORSetIterations()`

# External Links
$(_doc_external("PC/PCSORGetIterations"))
"""
function PCSORGetIterations(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSORGetIterations, (petsclib, pc)))
end

@for_petsc function PCSORGetIterations(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORGetIterations", "pc")
	its_ = Ref{$PetscInt}()
	lits_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCSORGetIterations, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}, Ptr{$PetscInt}),
               pc, its_, lits_,
              )

	its = its_[]
	lits = lits_[]

	return its,lits
end 

"""
	omega::PetscReal = PCSORGetOmega(petsclib::PetscLibType, pc::AbstractPC) 
Gets the SOR relaxation coefficient, omega
(where omega = 1.0 by default).

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `omega` - relaxation coefficient (0 < omega < 2).

Options Database Key:
- `-pc_sor_omega omega` - Sets omega

Level: intermediate

See also: `PCSOR`, `PCSORSetSymmetric()`, `PCSORSetIterations()`, `PCEisenstatSetOmega()`, `PCSORSetOmega()`

# External Links
$(_doc_external("PC/PCSORGetOmega"))
"""
function PCSORGetOmega(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSORGetOmega, (petsclib, pc)))
end

@for_petsc function PCSORGetOmega(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORGetOmega", "pc")
	omega_ = Ref{$PetscReal}()

    @chk ccall(
               (:PCSORGetOmega, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscReal}),
               pc, omega_,
              )

	omega = omega_[]

	return omega
end 

"""
	flag::MatSORType = PCSORGetSymmetric(petsclib::PetscLibType, pc::AbstractPC) 
Gets the form the SOR preconditioner is using;   backward, or forward relaxation.  The local variants perform SOR on
each processor.  By default forward relaxation is used.

Logically Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `flag` - one of the following
``
SOR_FORWARD_SWEEP
SOR_BACKWARD_SWEEP
SOR_SYMMETRIC_SWEEP
SOR_LOCAL_FORWARD_SWEEP
SOR_LOCAL_BACKWARD_SWEEP
SOR_LOCAL_SYMMETRIC_SWEEP
``

Options Database Keys:
- `-pc_sor_symmetric`       - Activates symmetric version
- `-pc_sor_backward`        - Activates backward version
- `-pc_sor_local_forward`   - Activates local forward version
- `-pc_sor_local_symmetric` - Activates local symmetric version
- `-pc_sor_local_backward`  - Activates local backward version

See also: `PCSOR`, `PCEisenstatSetOmega()`, `PCSORSetIterations()`, `PCSORSetOmega()`, `PCSORSetSymmetric()`

# External Links
$(_doc_external("PC/PCSORGetSymmetric"))
"""
function PCSORGetSymmetric(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSORGetSymmetric, (petsclib, pc)))
end

@for_petsc function PCSORGetSymmetric(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORGetSymmetric", "pc")
	flag_ = Ref{MatSORType}()

    @chk ccall(
               (:PCSORGetSymmetric, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{MatSORType}),
               pc, flag_,
              )

	flag = flag_[]

	return flag
end 

"""
	PCSORSetIterations(petsclib::PetscLibType, pc::AbstractPC, its::PetscInt, lits::PetscInt) 
Sets the number of inner iterations to
be used by the SOR preconditioner. The default is 1.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `lits` - number of local iterations, smoothings over just variables on processor
- `its`  - number of parallel iterations to use; each parallel iteration has lits local iterations

Options Database Keys:
- `-pc_sor_its its`   - Sets number of iterations
- `-pc_sor_lits lits` - Sets number of local iterations

Level: intermediate

See also: `PCSOR`, `PCSORSetOmega()`, `PCSORSetSymmetric()`

# External Links
$(_doc_external("PC/PCSORSetIterations"))
"""
function PCSORSetIterations(petsclib::PetscLibType, pc::AbstractPC, its::Integer, lits::Integer)
    throw(MethodError(PCSORSetIterations, (petsclib, pc, its, lits)))
end

@for_petsc function PCSORSetIterations(petsclib::$UnionPetscLib, pc::AbstractPC, its::$PetscInt, lits::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORSetIterations", "pc")

    @chk ccall(
               (:PCSORSetIterations, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, $PetscInt),
               pc, its, lits,
              )


	return nothing
end 

"""
	PCSORSetOmega(petsclib::PetscLibType, pc::AbstractPC, omega::PetscReal) 
Sets the SOR relaxation coefficient, omega
(where omega = 1.0 by default).

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `omega` - relaxation coefficient (0 < omega < 2).

Options Database Key:
- `-pc_sor_omega omega` - Sets omega

Level: intermediate

See also: `PCSOR`, `PCSORSetSymmetric()`, `PCSORSetIterations()`, `PCEisenstatSetOmega()`, `MatSetOption()`

# External Links
$(_doc_external("PC/PCSORSetOmega"))
"""
function PCSORSetOmega(petsclib::PetscLibType, pc::AbstractPC, omega::Real)
    throw(MethodError(PCSORSetOmega, (petsclib, pc, omega)))
end

@for_petsc function PCSORSetOmega(petsclib::$UnionPetscLib, pc::AbstractPC, omega::$PetscReal )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORSetOmega", "pc")

    @chk ccall(
               (:PCSORSetOmega, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, omega,
              )


	return nothing
end 

"""
	PCSORSetSymmetric(petsclib::PetscLibType, pc::AbstractPC, flag::MatSORType) 
Sets the SOR preconditioner to use symmetric (SSOR),
backward, or forward relaxation.  The local variants perform SOR on
each processor.  By default forward relaxation is used.

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `flag` - one of the following
``
SOR_FORWARD_SWEEP
SOR_BACKWARD_SWEEP
SOR_SYMMETRIC_SWEEP
SOR_LOCAL_FORWARD_SWEEP
SOR_LOCAL_BACKWARD_SWEEP
SOR_LOCAL_SYMMETRIC_SWEEP
``

Options Database Keys:
- `-pc_sor_symmetric`       - Activates symmetric version
- `-pc_sor_backward`        - Activates backward version
- `-pc_sor_local_forward`   - Activates local forward version
- `-pc_sor_local_symmetric` - Activates local symmetric version
- `-pc_sor_local_backward`  - Activates local backward version

See also: `PCSOR`, `PCEisenstatSetOmega()`, `PCSORSetIterations()`, `PCSORSetOmega()`

# External Links
$(_doc_external("PC/PCSORSetSymmetric"))
"""
function PCSORSetSymmetric(petsclib::PetscLibType, pc::AbstractPC, flag::MatSORType)
    throw(MethodError(PCSORSetSymmetric, (petsclib, pc, flag)))
end

@for_petsc function PCSORSetSymmetric(petsclib::$UnionPetscLib, pc::AbstractPC, flag::MatSORType )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSORSetSymmetric", "pc")

    @chk ccall(
               (:PCSORSetSymmetric, $petsc_library),
               PetscErrorCode,
               (CPC, MatSORType),
               pc, flag,
              )


	return nothing
end 

"""
	PCSPAISetBlockSize(petsclib::PetscLibType, pc::AbstractPC, block_size1::PetscInt) 
set the block size for the `PCSPAI` preconditioner

Input Parameters:
- `pc`          - the preconditioner
- `block_size1` - block size (default 1)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetBlockSize"))
"""
function PCSPAISetBlockSize(petsclib::PetscLibType, pc::AbstractPC, block_size1::Integer)
    throw(MethodError(PCSPAISetBlockSize, (petsclib, pc, block_size1)))
end

@for_petsc function PCSPAISetBlockSize(petsclib::$UnionPetscLib, pc::AbstractPC, block_size1::$PetscInt )

    @chk ccall(
               (:PCSPAISetBlockSize, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, block_size1,
              )


	return nothing
end 

"""
	PCSPAISetCacheSize(petsclib::PetscLibType, pc::AbstractPC, cache_size::PetscInt) 
specify cache size in the `PCSPAI` preconditioner

Input Parameters:
- `pc`         - the preconditioner
- `cache_size` - cache size {0,1,2,3,4,5} (default 5)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetCacheSize"))
"""
function PCSPAISetCacheSize(petsclib::PetscLibType, pc::AbstractPC, cache_size::Integer)
    throw(MethodError(PCSPAISetCacheSize, (petsclib, pc, cache_size)))
end

@for_petsc function PCSPAISetCacheSize(petsclib::$UnionPetscLib, pc::AbstractPC, cache_size::$PetscInt )

    @chk ccall(
               (:PCSPAISetCacheSize, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, cache_size,
              )


	return nothing
end 

"""
	PCSPAISetEpsilon(petsclib::PetscLibType, pc::AbstractPC, epsilon1::PetscReal) 
- Set the tolerance for the `PCSPAI` preconditioner

Input Parameters:
- `pc`       - the preconditioner
- `epsilon1` - the tolerance (default .4)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetEpsilon"))
"""
function PCSPAISetEpsilon(petsclib::PetscLibType, pc::AbstractPC, epsilon1::Real)
    throw(MethodError(PCSPAISetEpsilon, (petsclib, pc, epsilon1)))
end

@for_petsc function PCSPAISetEpsilon(petsclib::$UnionPetscLib, pc::AbstractPC, epsilon1::$PetscReal )

    @chk ccall(
               (:PCSPAISetEpsilon, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscReal),
               pc, epsilon1,
              )


	return nothing
end 

"""
	PCSPAISetMax(petsclib::PetscLibType, pc::AbstractPC, max1::PetscInt) 
set the size of various working buffers in the `PCSPAI` preconditioner

Input Parameters:
- `pc`   - the preconditioner
- `max1` - size (default is 5000)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetMax"))
"""
function PCSPAISetMax(petsclib::PetscLibType, pc::AbstractPC, max1::Integer)
    throw(MethodError(PCSPAISetMax, (petsclib, pc, max1)))
end

@for_petsc function PCSPAISetMax(petsclib::$UnionPetscLib, pc::AbstractPC, max1::$PetscInt )

    @chk ccall(
               (:PCSPAISetMax, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, max1,
              )


	return nothing
end 

"""
	PCSPAISetMaxNew(petsclib::PetscLibType, pc::AbstractPC, maxnew1::PetscInt) 
set maximum number of new nonzero candidates per step in the `PCSPAI` preconditioner

Input Parameters:
- `pc`      - the preconditioner
- `maxnew1` - maximum number (default 5)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`, `PCSPAISetNBSteps()`

# External Links
$(_doc_external("PC/PCSPAISetMaxNew"))
"""
function PCSPAISetMaxNew(petsclib::PetscLibType, pc::AbstractPC, maxnew1::Integer)
    throw(MethodError(PCSPAISetMaxNew, (petsclib, pc, maxnew1)))
end

@for_petsc function PCSPAISetMaxNew(petsclib::$UnionPetscLib, pc::AbstractPC, maxnew1::$PetscInt )

    @chk ccall(
               (:PCSPAISetMaxNew, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, maxnew1,
              )


	return nothing
end 

"""
	PCSPAISetNBSteps(petsclib::PetscLibType, pc::AbstractPC, nbsteps1::PetscInt) 
set maximum number of improvement steps per row in
the `PCSPAI` preconditioner

Input Parameters:
- `pc`       - the preconditioner
- `nbsteps1` - number of steps (default 5)

See also: `PCSPAI`, `PCSetType()`, `PCSPAISetMaxNew()`

# External Links
$(_doc_external("PC/PCSPAISetNBSteps"))
"""
function PCSPAISetNBSteps(petsclib::PetscLibType, pc::AbstractPC, nbsteps1::Integer)
    throw(MethodError(PCSPAISetNBSteps, (petsclib, pc, nbsteps1)))
end

@for_petsc function PCSPAISetNBSteps(petsclib::$UnionPetscLib, pc::AbstractPC, nbsteps1::$PetscInt )

    @chk ccall(
               (:PCSPAISetNBSteps, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, nbsteps1,
              )


	return nothing
end 

"""
	PCSPAISetSp(petsclib::PetscLibType, pc::AbstractPC, sp::PetscInt) 
specify a symmetric matrix sparsity pattern in the `PCSPAI` preconditioner

Input Parameters:
- `pc` - the preconditioner
- `sp` - 0 or 1

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetSp"))
"""
function PCSPAISetSp(petsclib::PetscLibType, pc::AbstractPC, sp::Integer)
    throw(MethodError(PCSPAISetSp, (petsclib, pc, sp)))
end

@for_petsc function PCSPAISetSp(petsclib::$UnionPetscLib, pc::AbstractPC, sp::$PetscInt )

    @chk ccall(
               (:PCSPAISetSp, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, sp,
              )


	return nothing
end 

"""
	PCSPAISetVerbose(petsclib::PetscLibType, pc::AbstractPC, verbose::PetscInt) 
verbosity level for the `PCSPAI` preconditioner

Input Parameters:
- `pc`      - the preconditioner
- `verbose` - level (default 1)

Level: intermediate

See also: `PCSPAI`, `PCSetType()`

# External Links
$(_doc_external("PC/PCSPAISetVerbose"))
"""
function PCSPAISetVerbose(petsclib::PetscLibType, pc::AbstractPC, verbose::Integer)
    throw(MethodError(PCSPAISetVerbose, (petsclib, pc, verbose)))
end

@for_petsc function PCSPAISetVerbose(petsclib::$UnionPetscLib, pc::AbstractPC, verbose::$PetscInt )

    @chk ccall(
               (:PCSPAISetVerbose, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, verbose,
              )


	return nothing
end 

"""
	PCSetApplicationContext(petsclib::PetscLibType, pc::AbstractPC, ctx::Ptr{Cvoid}) 
Sets the optional user-defined context for the preconditioner

Logically Collective

Input Parameters:
- `pc`  - the `PC` context
- `ctx` - optional application context

Level: advanced

See also: `PC`, `PCGetApplicationContext()`, `KSPSetApplicationContext()`, `KSPGetApplicationContext()`, `PetscObjectCompose()`

# External Links
$(_doc_external("PC/PCSetApplicationContext"))
"""
function PCSetApplicationContext(petsclib::PetscLibType, pc::AbstractPC, ctx::Ptr{Cvoid})
    throw(MethodError(PCSetApplicationContext, (petsclib, pc, ctx)))
end

@for_petsc function PCSetApplicationContext(petsclib::$UnionPetscLib, pc::AbstractPC, ctx::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetApplicationContext", "pc")

    @chk ccall(
               (:PCSetApplicationContext, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, ctx,
              )


	return nothing
end 

"""
	PCSetCoordinates(petsclib::PetscLibType, pc::AbstractPC, dim::PetscInt, nloc::PetscInt, coords::Vector{PetscReal}) 
sets the coordinates of all the nodes (degrees of freedom in the vector) on the local process

Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `dim`    - the dimension of the coordinates 1, 2, or 3
- `nloc`   - the blocked size of the coordinates array
- `coords` - the coordinates array

Level: intermediate

See also: `PC`, `MatSetNearNullSpace()`

# External Links
$(_doc_external("PC/PCSetCoordinates"))
"""
function PCSetCoordinates(petsclib::PetscLibType, pc::AbstractPC, dim::Integer, nloc::Integer, coords::AbstractVector{<:Number})
    throw(MethodError(PCSetCoordinates, (petsclib, pc, dim, nloc, coords)))
end

@for_petsc function PCSetCoordinates(petsclib::$UnionPetscLib, pc::AbstractPC, dim::$PetscInt, nloc::$PetscInt, coords::Vector{$PetscReal} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetCoordinates", "pc")

    @chk ccall(
               (:PCSetCoordinates, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt, $PetscInt, Ptr{$PetscReal}),
               pc, dim, nloc, coords,
              )


	return nothing
end 

"""
	PCSetDM(petsclib::PetscLibType, pc::AbstractPC, dm::AbstractPetscDM) 
Sets the `DM` that may be used by some preconditioners

Logically Collective

Input Parameters:
- `pc` - the preconditioner context
- `dm` - the `DM`, can be `NULL` to remove any current `DM`

Level: intermediate

See also: `PC`, `DM`, `PCGetDM()`, `KSPSetDM()`, `KSPGetDM()`, `SNESSetDM()`, `TSSetDM()`

# External Links
$(_doc_external("PC/PCSetDM"))
"""
function PCSetDM(petsclib::PetscLibType, pc::AbstractPC, dm::AbstractPetscDM)
    throw(MethodError(PCSetDM, (petsclib, pc, dm)))
end

@for_petsc function PCSetDM(petsclib::$UnionPetscLib, pc::AbstractPC, dm::AbstractPetscDM )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetDM", "pc")

    @chk ccall(
               (:PCSetDM, $petsc_library),
               PetscErrorCode,
               (CPC, CDM),
               pc, dm,
              )


	return nothing
end 

"""
	PCSetDiagonalScale(petsclib::PetscLibType, pc::AbstractPC, s::AbstractPetscVec) 
Indicates the left scaling to use to apply an additional left and right
scaling as needed by certain time-stepping codes.

Logically Collective

Input Parameters:
- `pc` - the `PC` preconditioner context
- `s`  - scaling vector

Level: intermediate

See also: `PCCreate()`, `PCSetUp()`, `PCDiagonalScaleLeft()`, `PCDiagonalScaleRight()`, `PCGetDiagonalScale()`

# External Links
$(_doc_external("PC/PCSetDiagonalScale"))
"""
function PCSetDiagonalScale(petsclib::PetscLibType, pc::AbstractPC, s::AbstractPetscVec)
    throw(MethodError(PCSetDiagonalScale, (petsclib, pc, s)))
end

@for_petsc function PCSetDiagonalScale(petsclib::$UnionPetscLib, pc::AbstractPC, s::AbstractPetscVec )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetDiagonalScale", "pc")
	s.ptr == C_NULL && throw_null_handle(s, "PCSetDiagonalScale", "s")

    @chk ccall(
               (:PCSetDiagonalScale, $petsc_library),
               PetscErrorCode,
               (CPC, CVec),
               pc, s,
              )


	return nothing
end 

"""
	PCSetErrorIfFailure(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Causes `PC` to generate an error if a floating point exception, for example a zero pivot, is detected.

Logically Collective

Input Parameters:
- `pc`  - iterative context obtained from `PCCreate()`
- `flg` - `PETSC_TRUE` indicates you want the error generated

Level: advanced

See also: `PC`, `KSPSetErrorIfNotConverged()`, `PCGetInitialGuessNonzero()`, `PCSetInitialGuessKnoll()`, `PCGetInitialGuessKnoll()`

# External Links
$(_doc_external("PC/PCSetErrorIfFailure"))
"""
function PCSetErrorIfFailure(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCSetErrorIfFailure, (petsclib, pc, flg)))
end

@for_petsc function PCSetErrorIfFailure(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetErrorIfFailure", "pc")

    @chk ccall(
               (:PCSetErrorIfFailure, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	PCSetFailedReason(petsclib::PetscLibType, pc::AbstractPC, reason::PCFailedReason) 
Sets the reason a `PCSetUp()` failed or `PC_NOERROR` if it did not fail

Logically Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `reason` - the reason it failed

Level: advanced

See also: `PC`, `PCCreate()`, `PCApply()`, `PCDestroy()`, `PCFailedReason`

# External Links
$(_doc_external("PC/PCSetFailedReason"))
"""
function PCSetFailedReason(petsclib::PetscLibType, pc::AbstractPC, reason::PCFailedReason)
    throw(MethodError(PCSetFailedReason, (petsclib, pc, reason)))
end

@for_petsc function PCSetFailedReason(petsclib::$UnionPetscLib, pc::AbstractPC, reason::PCFailedReason )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetFailedReason", "pc")

    @chk ccall(
               (:PCSetFailedReason, $petsc_library),
               PetscErrorCode,
               (CPC, PCFailedReason),
               pc, reason,
              )


	return nothing
end 

"""
	PCSetFromOptions(petsclib::PetscLibType, pc::AbstractPC) 
Sets `PC` options from the options database.

Collective

Input Parameter:
- `pc` - the preconditioner context

Options Database Key:
- `-pc_type` - name of type, for example `bjacobi`

Level: advanced

See also: `PC`, `PCSetType()`, `PCType`, `KSPSetFromOptions()`

# External Links
$(_doc_external("PC/PCSetFromOptions"))
"""
function PCSetFromOptions(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSetFromOptions, (petsclib, pc)))
end

@for_petsc function PCSetFromOptions(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetFromOptions", "pc")

    @chk ccall(
               (:PCSetFromOptions, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCSetKSPNestLevel(petsclib::PetscLibType, pc::AbstractPC, level::PetscInt) 
sets the amount of nesting the `KSP` that contains this `PC` has

Collective

Input Parameters:
- `pc`    - the `PC`
- `level` - the nest level

Level: developer

See also: `KSPSetUp()`, `KSPSolve()`, `KSPDestroy()`, `KSP`, `KSPGMRES`, `KSPType`, `KSPGetNestLevel()`, `PCGetKSPNestLevel()`, `KSPSetNestLevel()`

# External Links
$(_doc_external("PC/PCSetKSPNestLevel"))
"""
function PCSetKSPNestLevel(petsclib::PetscLibType, pc::AbstractPC, level::Integer)
    throw(MethodError(PCSetKSPNestLevel, (petsclib, pc, level)))
end

@for_petsc function PCSetKSPNestLevel(petsclib::$UnionPetscLib, pc::AbstractPC, level::$PetscInt )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetKSPNestLevel", "pc")

    @chk ccall(
               (:PCSetKSPNestLevel, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, level,
              )


	return nothing
end 

"""
	PCSetModifySubMatrices(petsclib::PetscLibType, pc::AbstractPC, func::Ptr{Cvoid}, ctx::Ptr{Cvoid}) 
Sets a user-defined routine for modifying the
submatrices that arise within certain subdomain-based preconditioners such as `PCASM`

Logically Collective

Input Parameters:
- `pc`   - the `PC` preconditioner context
- `func` - routine for modifying the submatrices, see `PCModifySubMatricesFn`
- `ctx`  - optional user-defined context (may be `NULL`)

Level: advanced

See also: `PC`, `PCModifySubMatricesFn`, `PCBJACOBI`, `PCASM`, `PCModifySubMatrices()`

# External Links
$(_doc_external("PC/PCSetModifySubMatrices"))
"""
function PCSetModifySubMatrices(petsclib::PetscLibType, pc::AbstractPC, func::Ptr{Cvoid}, ctx::Ptr{Cvoid})
    throw(MethodError(PCSetModifySubMatrices, (petsclib, pc, func, ctx)))
end

@for_petsc function PCSetModifySubMatrices(petsclib::$UnionPetscLib, pc::AbstractPC, func::Ptr{Cvoid}, ctx::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetModifySubMatrices", "pc")

    @chk ccall(
               (:PCSetModifySubMatrices, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}, Ptr{Cvoid}),
               pc, func, ctx,
              )


	return nothing
end 

"""
	PCSetOperators(petsclib::PetscLibType, pc::AbstractPC, Amat::AbstractPetscMat, Pmat::AbstractPetscMat) 
Sets the matrix associated with the linear system and
a (possibly) different one from which the preconditioner will be constructed.

Logically Collective

Input Parameters:
- `pc`   - the `PC` preconditioner context
- `Amat` - the matrix that defines the linear system
- `Pmat` - the matrix to be used in constructing the preconditioner, usually the same as Amat.

Level: advanced

See also: `PC`, `PCGetOperators()`, `MatZeroEntries()`

# External Links
$(_doc_external("PC/PCSetOperators"))
"""
function PCSetOperators(petsclib::PetscLibType, pc::AbstractPC, Amat::AbstractPetscMat, Pmat::AbstractPetscMat)
    throw(MethodError(PCSetOperators, (petsclib, pc, Amat, Pmat)))
end

@for_petsc function PCSetOperators(petsclib::$UnionPetscLib, pc::AbstractPC, Amat::AbstractPetscMat, Pmat::AbstractPetscMat )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetOperators", "pc")

    @chk ccall(
               (:PCSetOperators, $petsc_library),
               PetscErrorCode,
               (CPC, CMat, CMat),
               pc, Amat, Pmat,
              )


	return nothing
end 

"""
	PCSetOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC, prefix::String) 
Sets the prefix used for searching for all
`PC` options in the database.

Logically Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `prefix` - the prefix string to prepend to all `PC` option requests

Level: advanced

See also: `PC`, `PCSetFromOptions()`, `PCAppendOptionsPrefix()`, `PCGetOptionsPrefix()`

# External Links
$(_doc_external("PC/PCSetOptionsPrefix"))
"""
function PCSetOptionsPrefix(petsclib::PetscLibType, pc::AbstractPC, prefix::String)
    throw(MethodError(PCSetOptionsPrefix, (petsclib, pc, prefix)))
end

@for_petsc function PCSetOptionsPrefix(petsclib::$UnionPetscLib, pc::AbstractPC, prefix::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetOptionsPrefix", "pc")

    @chk ccall(
               (:PCSetOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, prefix,
              )


	return nothing
end 

"""
	PCSetPostSetUp(petsclib::PetscLibType, pc::AbstractPC, postsetup::external) 
Sets function called at the end of `PCSetUp()` to adjust the computed preconditioner

Logically Collective

Input Parameters:
- `pc`        - the preconditioner object
- `postsetup` - the function to call after `PCSetUp()`

Calling sequence of `postsetup`:
- `pc` - the `PC` context

Level: developer

See also: `PC`, `PCSetUp()`

# External Links
$(_doc_external("PC/PCSetPostSetUp"))
"""
function PCSetPostSetUp(petsclib::PetscLibType, pc::AbstractPC, postsetup::external)
    throw(MethodError(PCSetPostSetUp, (petsclib, pc, postsetup)))
end

@for_petsc function PCSetPostSetUp(petsclib::$UnionPetscLib, pc::AbstractPC, postsetup::external )

    @chk ccall(
               (:PCSetPostSetUp, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, postsetup,
              )


	return nothing
end 

"""
	PCSetReusePreconditioner(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool) 
reuse the current preconditioner even if the operator in the preconditioner `PC` has changed.

Logically Collective

Input Parameters:
- `pc`   - the `PC` preconditioner context
- `flag` - `PETSC_TRUE` do not compute a new preconditioner, `PETSC_FALSE` do compute a new preconditioner

Level: intermediate

See also: `PC`, `PCGetOperators()`, `MatZeroEntries()`, `PCGetReusePreconditioner()`, `KSPSetReusePreconditioner()`

# External Links
$(_doc_external("PC/PCSetReusePreconditioner"))
"""
function PCSetReusePreconditioner(petsclib::PetscLibType, pc::AbstractPC, flag::PetscBool)
    throw(MethodError(PCSetReusePreconditioner, (petsclib, pc, flag)))
end

@for_petsc function PCSetReusePreconditioner(petsclib::$UnionPetscLib, pc::AbstractPC, flag::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetReusePreconditioner", "pc")

    @chk ccall(
               (:PCSetReusePreconditioner, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flag,
              )


	return nothing
end 

"""
	PCSetType(petsclib::PetscLibType, pc::AbstractPC, type::String) 
Builds `PC` for a particular preconditioner type

Collective

Input Parameters:
- `pc`   - the preconditioner context
- `type` - a known method, see `PCType` for possible values

Options Database Key:
- `-pc_type type` - Sets `PC` type

See also: `KSPSetType()`, `PCType`, `PCRegister()`, `PCCreate()`, `KSPGetPC()`

# External Links
$(_doc_external("PC/PCSetType"))
"""
function PCSetType(petsclib::PetscLibType, pc::AbstractPC, type::String)
    throw(MethodError(PCSetType, (petsclib, pc, type)))
end

@for_petsc function PCSetType(petsclib::$UnionPetscLib, pc::AbstractPC, type::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetType", "pc")

    @chk ccall(
               (:PCSetType, $petsc_library),
               PetscErrorCode,
               (CPC, PCType),
               pc, type,
              )


	return nothing
end 

"""
	PCSetUp(petsclib::PetscLibType, pc::AbstractPC) 
Prepares for the use of a preconditioner. Performs all the one-time operations needed before the preconditioner
can be used with `PCApply()`

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Level: developer

See also: `PC`, `PCCreate()`, `PCApply()`, `PCDestroy()`, `KSPSetUp()`, `PCSetUpOnBlocks()`

# External Links
$(_doc_external("PC/PCSetUp"))
"""
function PCSetUp(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSetUp, (petsclib, pc)))
end

@for_petsc function PCSetUp(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetUp", "pc")

    @chk ccall(
               (:PCSetUp, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCSetUpOnBlocks(petsclib::PetscLibType, pc::AbstractPC) 
Sets up the preconditioner for each block in
the block Jacobi, overlapping Schwarz, and fieldsplit methods.

Collective

Input Parameter:
- `pc` - the `PC` preconditioner context

Level: developer

See also: `PC`, `PCSetUp()`, `PCCreate()`, `PCApply()`, `PCDestroy()`

# External Links
$(_doc_external("PC/PCSetUpOnBlocks"))
"""
function PCSetUpOnBlocks(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCSetUpOnBlocks, (petsclib, pc)))
end

@for_petsc function PCSetUpOnBlocks(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetUpOnBlocks", "pc")

    @chk ccall(
               (:PCSetUpOnBlocks, $petsc_library),
               PetscErrorCode,
               (CPC,),
               pc,
              )


	return nothing
end 

"""
	PCSetUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool) 
Sets a flag to indicate that when the preconditioner needs to apply (part of) the
operator during the preconditioning process it applies the `Amat` provided to `TSSetRHSJacobian()`,
`TSSetIJacobian()`, `SNESSetJacobian()`, `KSPSetOperators()` or `PCSetOperators()` not the `Pmat`.

Logically Collective

Input Parameters:
- `pc`  - the `PC` preconditioner context
- `flg` - `PETSC_TRUE` to use the `Amat`, `PETSC_FALSE` to use the `Pmat` (default is `PETSC_FALSE`)

Options Database Key:
- `-pc_use_amat (true|false)` - use the `Amat` argument to `KSPSetOperators()` or `PCSetOperators()` to apply the operator

Level: intermediate

See also: `PC`, `PCGetUseAmat()`, `PCBJACOBI`, `PCMG`, `PCFIELDSPLIT`, `PCCOMPOSITE`,
`KSPSetOperators()`, `PCSetOperators()`

# External Links
$(_doc_external("PC/PCSetUseAmat"))
"""
function PCSetUseAmat(petsclib::PetscLibType, pc::AbstractPC, flg::PetscBool)
    throw(MethodError(PCSetUseAmat, (petsclib, pc, flg)))
end

@for_petsc function PCSetUseAmat(petsclib::$UnionPetscLib, pc::AbstractPC, flg::PetscBool )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCSetUseAmat", "pc")

    @chk ccall(
               (:PCSetUseAmat, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, flg,
              )


	return nothing
end 

"""
	ctx::Ptr{Cvoid} = PCShellGetContext(petsclib::PetscLibType, pc::AbstractPC) 
Returns the user-provided context associated with a shell `PC` that was provided with `PCShellSetContext()`

Not Collective

Input Parameter:
- `pc` - of type `PCSHELL`

Output Parameter:
- `ctx` - the user provided context

Level: advanced

See also: `PC`, `PCSHELL`, `PCShellSetContext()`, `PCShellSetApply()`, `PCShellSetDestroy()`

# External Links
$(_doc_external("PC/PCShellGetContext"))
"""
function PCShellGetContext(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCShellGetContext, (petsclib, pc)))
end

@for_petsc function PCShellGetContext(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellGetContext", "pc")
	ctx_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:PCShellGetContext, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, ctx_,
              )

	ctx = ctx_[]

	return ctx
end 

"""
	name::String = PCShellGetName(petsclib::PetscLibType, pc::AbstractPC) 
Gets an optional name that the user has set for a `PCSHELL` with `PCShellSetName()`
preconditioner.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `name` - character string describing shell preconditioner (you should not free this)

Level: intermediate

See also: `PCSHELL`, `PCShellSetName()`, `PetscObjectSetName()`, `PetscObjectGetName()`

# External Links
$(_doc_external("PC/PCShellGetName"))
"""
function PCShellGetName(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCShellGetName, (petsclib, pc)))
end

@for_petsc function PCShellGetName(petsclib::$UnionPetscLib, pc::AbstractPC )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellGetName", "pc")
	name_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:PCShellGetName, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Ptr{Cchar}}),
               pc, name_,
              )

	name = name_[] == C_NULL ? "" : unsafe_string(name_[])

	return name
end 

"""
	PCShellSetApply(petsclib::PetscLibType, pc::AbstractPC, apply::external) 
Sets routine to use as preconditioner.

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `apply` - the application-provided preconditioning routine

Calling sequence of `apply`:
- `pc`   - the preconditioner, get the application context with `PCShellGetContext()`
- `xin`  - input vector
- `xout` - output vector

Level: intermediate

See also: `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetContext()`, `PCShellSetApplyBA()`, `PCShellSetApplySymmetricRight()`, `PCShellSetApplySymmetricLeft()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetApply"))
"""
function PCShellSetApply(petsclib::PetscLibType, pc::AbstractPC, apply::external)
    throw(MethodError(PCShellSetApply, (petsclib, pc, apply)))
end

@for_petsc function PCShellSetApply(petsclib::$UnionPetscLib, pc::AbstractPC, apply::external )

    @chk ccall(
               (:PCShellSetApply, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, apply,
              )


	return nothing
end 

"""
	PCShellSetApplyBA(petsclib::PetscLibType, pc::AbstractPC, applyBA::external) 
Sets routine to use as the preconditioner times the operator.

Logically Collective

Input Parameters:
- `pc`      - the preconditioner context
- `applyBA` - the application-provided BA routine

Calling sequence of `applyBA`:
- `pc`   - the preconditioner
- `side` - `PC_LEFT`, `PC_RIGHT`, or `PC_SYMMETRIC`
- `xin`  - input vector
- `xout` - output vector
- `w`    - work vector

Level: intermediate

See also: `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetContext()`, `PCShellSetApply()`, `PCShellGetContext()`, `PCSide`

# External Links
$(_doc_external("PC/PCShellSetApplyBA"))
"""
function PCShellSetApplyBA(petsclib::PetscLibType, pc::AbstractPC, applyBA::external)
    throw(MethodError(PCShellSetApplyBA, (petsclib, pc, applyBA)))
end

@for_petsc function PCShellSetApplyBA(petsclib::$UnionPetscLib, pc::AbstractPC, applyBA::external )

    @chk ccall(
               (:PCShellSetApplyBA, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, applyBA,
              )


	return nothing
end 

"""
	PCShellSetApplyRichardson(petsclib::PetscLibType, pc::AbstractPC, apply::external) 
Sets routine to use as preconditioner
in Richardson iteration.

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `apply` - the application-provided preconditioning routine

Calling sequence of `apply`:
- `pc`               - the preconditioner
- `b`                - right-hand side
- `x`                - current iterate
- `r`                - work space
- `rtol`             - relative tolerance of residual norm to stop at
- `abstol`           - absolute tolerance of residual norm to stop at
- `dtol`             - if residual norm increases by this factor than return
- `maxits`           - number of iterations to run
- `zeroinitialguess` - `PETSC_TRUE` if `x` is known to be initially zero
- `its`              - returns the number of iterations used
- `reason`           - returns the reason the iteration has converged

Level: advanced

See also: `PCSHELL`, `PCShellSetApply()`, `PCShellSetContext()`, `PCRichardsonConvergedReason()`, `PCShellGetContext()`, `KSPRICHARDSON`

# External Links
$(_doc_external("PC/PCShellSetApplyRichardson"))
"""
function PCShellSetApplyRichardson(petsclib::PetscLibType, pc::AbstractPC, apply::external)
    throw(MethodError(PCShellSetApplyRichardson, (petsclib, pc, apply)))
end

@for_petsc function PCShellSetApplyRichardson(petsclib::$UnionPetscLib, pc::AbstractPC, apply::external )

    @chk ccall(
               (:PCShellSetApplyRichardson, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, apply,
              )


	return nothing
end 

"""
	PCShellSetApplySymmetricLeft(petsclib::PetscLibType, pc::AbstractPC, apply::external) 
Sets routine to use as left preconditioner (when the `PC_SYMMETRIC` is used).

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `apply` - the application-provided left preconditioning routine

Calling sequence of `apply`:
- `pc`   - the preconditioner
- `xin`  - input vector
- `xout` - output vector

Level: advanced

See also: `PCSHELL`, `PCShellSetApply()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetContext()`

# External Links
$(_doc_external("PC/PCShellSetApplySymmetricLeft"))
"""
function PCShellSetApplySymmetricLeft(petsclib::PetscLibType, pc::AbstractPC, apply::external)
    throw(MethodError(PCShellSetApplySymmetricLeft, (petsclib, pc, apply)))
end

@for_petsc function PCShellSetApplySymmetricLeft(petsclib::$UnionPetscLib, pc::AbstractPC, apply::external )

    @chk ccall(
               (:PCShellSetApplySymmetricLeft, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, apply,
              )


	return nothing
end 

"""
	PCShellSetApplySymmetricRight(petsclib::PetscLibType, pc::AbstractPC, apply::external) 
Sets routine to use as right preconditioner (when the `PC_SYMMETRIC` is used).

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `apply` - the application-provided right preconditioning routine

Calling sequence of `apply`:
- `pc`   - the preconditioner
- `xin`  - input vector
- `xout` - output vector

Level: advanced

See also: `PCSHELL`, `PCShellSetApply()`, `PCShellSetApplySymmetricLeft()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetApplySymmetricRight"))
"""
function PCShellSetApplySymmetricRight(petsclib::PetscLibType, pc::AbstractPC, apply::external)
    throw(MethodError(PCShellSetApplySymmetricRight, (petsclib, pc, apply)))
end

@for_petsc function PCShellSetApplySymmetricRight(petsclib::$UnionPetscLib, pc::AbstractPC, apply::external )

    @chk ccall(
               (:PCShellSetApplySymmetricRight, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, apply,
              )


	return nothing
end 

"""
	PCShellSetApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, applytranspose::external) 
Sets routine to use as preconditioner transpose.

Logically Collective

Input Parameters:
- `pc`             - the preconditioner context
- `applytranspose` - the application-provided preconditioning transpose routine

Calling sequence of `applytranspose`:
- `pc`   - the preconditioner
- `xin`  - input vector
- `xout` - output vector

Level: intermediate

See also: `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApply()`, `PCShellSetContext()`, `PCShellSetApplyBA()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetApplyTranspose"))
"""
function PCShellSetApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, applytranspose::external)
    throw(MethodError(PCShellSetApplyTranspose, (petsclib, pc, applytranspose)))
end

@for_petsc function PCShellSetApplyTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, applytranspose::external )

    @chk ccall(
               (:PCShellSetApplyTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, applytranspose,
              )


	return nothing
end 

"""
	PCShellSetContext(petsclib::PetscLibType, pc::AbstractPC, ctx::Ptr{Cvoid}) 
sets the context for a shell `PC` that can be accessed with `PCShellGetContext()`

Logically Collective

Input Parameters:
- `pc`  - the `PC` of type `PCSHELL`
- `ctx` - the context

Level: advanced

See also: `PC`, `PCShellGetContext()`, `PCSHELL`, `PCShellSetApply()`, `PCShellSetDestroy()`

# External Links
$(_doc_external("PC/PCShellSetContext"))
"""
function PCShellSetContext(petsclib::PetscLibType, pc::AbstractPC, ctx::Ptr{Cvoid})
    throw(MethodError(PCShellSetContext, (petsclib, pc, ctx)))
end

@for_petsc function PCShellSetContext(petsclib::$UnionPetscLib, pc::AbstractPC, ctx::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellSetContext", "pc")

    @chk ccall(
               (:PCShellSetContext, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, ctx,
              )


	return nothing
end 

"""
	PCShellSetDestroy(petsclib::PetscLibType, pc::AbstractPC, destroy::external) 
Sets routine to use to destroy the user-provided application context that was provided with `PCShellSetContext()`

Logically Collective

Input Parameters:
- `pc`      - the preconditioner context
- `destroy` - the application-provided destroy routine

Calling sequence of `destroy`:
- `pc` - the preconditioner

Level: intermediate

See also: `PCSHELL`, `PCShellSetApply()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetDestroy"))
"""
function PCShellSetDestroy(petsclib::PetscLibType, pc::AbstractPC, destroy::external)
    throw(MethodError(PCShellSetDestroy, (petsclib, pc, destroy)))
end

@for_petsc function PCShellSetDestroy(petsclib::$UnionPetscLib, pc::AbstractPC, destroy::external )

    @chk ccall(
               (:PCShellSetDestroy, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, destroy,
              )


	return nothing
end 

"""
	PCShellSetMatApply(petsclib::PetscLibType, pc::AbstractPC, matapply::external) 
Sets routine to use as preconditioner on a block of vectors.

Logically Collective

Input Parameters:
- `pc`       - the preconditioner context
- `matapply` - the application-provided preconditioning routine

Calling sequence of `matapply`:
- `pc`   - the preconditioner
- `Xin`  - input block of vectors represented as a dense `Mat`
- `Xout` - output block of vectors represented as a dense `Mat`

Level: advanced

See also: `PCSHELL`, `PCShellSetApply()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetMatApply"))
"""
function PCShellSetMatApply(petsclib::PetscLibType, pc::AbstractPC, matapply::external)
    throw(MethodError(PCShellSetMatApply, (petsclib, pc, matapply)))
end

@for_petsc function PCShellSetMatApply(petsclib::$UnionPetscLib, pc::AbstractPC, matapply::external )

    @chk ccall(
               (:PCShellSetMatApply, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, matapply,
              )


	return nothing
end 

"""
	PCShellSetMatApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, matapplytranspose::external) 
Sets routine to use as preconditioner transpose.

Logically Collective

Input Parameters:
- `pc`                - the preconditioner context
- `matapplytranspose` - the application-provided preconditioning transpose routine

Calling sequence of `matapplytranspose`:
- `pc`   - the preconditioner
- `xin`  - input matrix
- `xout` - output matrix

Level: intermediate

See also: `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApply()`, `PCShellSetContext()`, `PCShellSetApplyBA()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetMatApplyTranspose"))
"""
function PCShellSetMatApplyTranspose(petsclib::PetscLibType, pc::AbstractPC, matapplytranspose::external)
    throw(MethodError(PCShellSetMatApplyTranspose, (petsclib, pc, matapplytranspose)))
end

@for_petsc function PCShellSetMatApplyTranspose(petsclib::$UnionPetscLib, pc::AbstractPC, matapplytranspose::external )

    @chk ccall(
               (:PCShellSetMatApplyTranspose, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, matapplytranspose,
              )


	return nothing
end 

"""
	PCShellSetName(petsclib::PetscLibType, pc::AbstractPC, name::String) 
Sets an optional name to associate with a `PCSHELL`
preconditioner.

Not Collective

Input Parameters:
- `pc`   - the preconditioner context
- `name` - character string describing shell preconditioner

Level: intermediate

See also: `PCSHELL`, `PCShellGetName()`, `PetscObjectSetName()`, `PetscObjectGetName()`

# External Links
$(_doc_external("PC/PCShellSetName"))
"""
function PCShellSetName(petsclib::PetscLibType, pc::AbstractPC, name::String)
    throw(MethodError(PCShellSetName, (petsclib, pc, name)))
end

@for_petsc function PCShellSetName(petsclib::$UnionPetscLib, pc::AbstractPC, name::String )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellSetName", "pc")

    @chk ccall(
               (:PCShellSetName, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cchar}),
               pc, name,
              )


	return nothing
end 

"""
	PCShellSetPostSolve(petsclib::PetscLibType, pc::AbstractPC, postsolve::Ptr{Cvoid}) 
Sets routine to apply to the operators/vectors after a `KSPSolve()` is
applied. This usually does something like scale the linear system in some application
specific way.

Logically Collective

Input Parameters:
- `pc`        - the preconditioner context
- `postsolve` - the application-provided postsolve routine, see `PCShellPSolveFn`

Level: advanced

See also: `PCSHELL`, `PCShellPSolveFn`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetPreSolve()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetPostSolve"))
"""
function PCShellSetPostSolve(petsclib::PetscLibType, pc::AbstractPC, postsolve::Ptr{Cvoid})
    throw(MethodError(PCShellSetPostSolve, (petsclib, pc, postsolve)))
end

@for_petsc function PCShellSetPostSolve(petsclib::$UnionPetscLib, pc::AbstractPC, postsolve::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellSetPostSolve", "pc")

    @chk ccall(
               (:PCShellSetPostSolve, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, postsolve,
              )


	return nothing
end 

"""
	PCShellSetPreSolve(petsclib::PetscLibType, pc::AbstractPC, presolve::Ptr{Cvoid}) 
Sets routine to apply to the operators/vectors before a `KSPSolve()` is
applied. This usually does something like scale the linear system in some application
specific way.

Logically Collective

Input Parameters:
- `pc`       - the preconditioner context
- `presolve` - the application-provided presolve routine, see `PCShellPSolveFn`

Level: advanced

See also: `PCSHELL`, `PCShellPSolveFn`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetPostSolve()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetPreSolve"))
"""
function PCShellSetPreSolve(petsclib::PetscLibType, pc::AbstractPC, presolve::Ptr{Cvoid})
    throw(MethodError(PCShellSetPreSolve, (petsclib, pc, presolve)))
end

@for_petsc function PCShellSetPreSolve(petsclib::$UnionPetscLib, pc::AbstractPC, presolve::Ptr{Cvoid} )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCShellSetPreSolve", "pc")

    @chk ccall(
               (:PCShellSetPreSolve, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{Cvoid}),
               pc, presolve,
              )


	return nothing
end 

"""
	PCShellSetSetUp(petsclib::PetscLibType, pc::AbstractPC, setup::external) 
Sets routine to use to "setup" the preconditioner whenever the
matrix operator is changed.

Logically Collective

Input Parameters:
- `pc`    - the preconditioner context
- `setup` - the application-provided setup routine

Calling sequence of `setup`:
- `pc` - the preconditioner

Level: intermediate

See also: `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetApply()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetSetUp"))
"""
function PCShellSetSetUp(petsclib::PetscLibType, pc::AbstractPC, setup::external)
    throw(MethodError(PCShellSetSetUp, (petsclib, pc, setup)))
end

@for_petsc function PCShellSetSetUp(petsclib::$UnionPetscLib, pc::AbstractPC, setup::external )

    @chk ccall(
               (:PCShellSetSetUp, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, setup,
              )


	return nothing
end 

"""
	PCShellSetView(petsclib::PetscLibType, pc::AbstractPC, view::external) 
Sets routine to use as viewer of a `PCSHELL` shell preconditioner

Logically Collective

Input Parameters:
- `pc`   - the preconditioner context
- `view` - the application-provided view routine

Calling sequence of `view`:
- `pc` - the preconditioner
- `v`  - viewer

Level: advanced

See also: `PC`, `PCSHELL`, `PCShellSetApplyRichardson()`, `PCShellSetSetUp()`, `PCShellSetApplyTranspose()`, `PCShellSetContext()`, `PCShellGetContext()`

# External Links
$(_doc_external("PC/PCShellSetView"))
"""
function PCShellSetView(petsclib::PetscLibType, pc::AbstractPC, view::external)
    throw(MethodError(PCShellSetView, (petsclib, pc, view)))
end

@for_petsc function PCShellSetView(petsclib::$UnionPetscLib, pc::AbstractPC, view::external )

    @chk ccall(
               (:PCShellSetView, $petsc_library),
               PetscErrorCode,
               (CPC, external),
               pc, view,
              )


	return nothing
end 

"""
	subdm::PetscDM = PCTelescopeGetDM(petsclib::PetscLibType, pc::AbstractPC) 
Get the re-partitioned `DM` attached to the sub-`KSP`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `subdm` - The re-partitioned `DM`

Level: advanced

See also: `DM`, `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`, `PCTelescopeSetUseCoarseDM()`, `PCTelescopeGetIgnoreKSPComputeOperators()`

# External Links
$(_doc_external("PC/PCTelescopeGetDM"))
"""
function PCTelescopeGetDM(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetDM, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetDM(petsclib::$UnionPetscLib, pc::AbstractPC )
	subdm_ = Ref{CDM}()

    @chk ccall(
               (:PCTelescopeGetDM, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CDM}),
               pc, subdm_,
              )

	subdm = PetscDM(subdm_[], petsclib; own = false)

	return subdm
end 

"""
	v::PetscBool = PCTelescopeGetIgnoreDM(petsclib::PetscLibType, pc::AbstractPC) 
Get the flag indicating if any `DM` attached to the `PC` will be used in constructing the `PC` on the
reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - the flag

Level: advanced

See also: `DM`, `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`

# External Links
$(_doc_external("PC/PCTelescopeGetIgnoreDM"))
"""
function PCTelescopeGetIgnoreDM(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetIgnoreDM, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetIgnoreDM(petsclib::$UnionPetscLib, pc::AbstractPC )
	v_ = Ref{PetscBool}()

    @chk ccall(
               (:PCTelescopeGetIgnoreDM, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, v_,
              )

	v = v_[]

	return v
end 

"""
	v::PetscBool = PCTelescopeGetIgnoreKSPComputeOperators(petsclib::PetscLibType, pc::AbstractPC) 
Get the flag indicating if `KSPComputeOperators()` will be used to construct
the matrix on the reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - the flag

Level: advanced

See also: `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`, `PCTelescopeSetUseCoarseDM()`, `PCTelescopeSetIgnoreKSPComputeOperators()`

# External Links
$(_doc_external("PC/PCTelescopeGetIgnoreKSPComputeOperators"))
"""
function PCTelescopeGetIgnoreKSPComputeOperators(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetIgnoreKSPComputeOperators, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetIgnoreKSPComputeOperators(petsclib::$UnionPetscLib, pc::AbstractPC )
	v_ = Ref{PetscBool}()

    @chk ccall(
               (:PCTelescopeGetIgnoreKSPComputeOperators, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, v_,
              )

	v = v_[]

	return v
end 

"""
	subksp::KSP = PCTelescopeGetKSP(petsclib::PetscLibType, pc::AbstractPC) 
Gets the `KSP` created by the telescoping `PC`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `subksp` - the `KSP` defined on the smaller set of processes

Level: advanced

See also: `PC`, `KSP`, `PCTELESCOPE`

# External Links
$(_doc_external("PC/PCTelescopeGetKSP"))
"""
function PCTelescopeGetKSP(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetKSP, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetKSP(petsclib::$UnionPetscLib, pc::AbstractPC )
	subksp_ = Ref{CKSP}()

    @chk ccall(
               (:PCTelescopeGetKSP, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{CKSP}),
               pc, subksp_,
              )

	subksp = KSP(subksp_[], petsclib; own = false)

	return subksp
end 

"""
	fact::PetscInt = PCTelescopeGetReductionFactor(petsclib::PetscLibType, pc::AbstractPC) 
Gets the factor by which the original number of MPI processes has been reduced by that was set by
`PCTelescopeSetReductionFactor()`

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `fact` - the reduction factor

Level: advanced

See also: `PC`, `PCTELESCOPE`, `PCTelescopeSetReductionFactor()`

# External Links
$(_doc_external("PC/PCTelescopeGetReductionFactor"))
"""
function PCTelescopeGetReductionFactor(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetReductionFactor, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetReductionFactor(petsclib::$UnionPetscLib, pc::AbstractPC )
	fact_ = Ref{$PetscInt}()

    @chk ccall(
               (:PCTelescopeGetReductionFactor, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{$PetscInt}),
               pc, fact_,
              )

	fact = fact_[]

	return fact
end 

"""
	subcommtype::PetscSubcommType = PCTelescopeGetSubcommType(petsclib::PetscLibType, pc::AbstractPC) 
Get the subcommunicator type `PetscSubcommType` (interlaced or contiguous) set with `PCTelescopeSetSubcommType()`

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `subcommtype` - the subcommunicator type (see `PetscSubcommType`)

Level: advanced

See also: `PetscSubcomm`, `PetscSubcommType`, `PCTELESCOPE`, `PCTelescopeSetSubcommType()`

# External Links
$(_doc_external("PC/PCTelescopeGetSubcommType"))
"""
function PCTelescopeGetSubcommType(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetSubcommType, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetSubcommType(petsclib::$UnionPetscLib, pc::AbstractPC )
	subcommtype_ = Ref{PetscSubcommType}()

    @chk ccall(
               (:PCTelescopeGetSubcommType, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscSubcommType}),
               pc, subcommtype_,
              )

	subcommtype = subcommtype_[]

	return subcommtype
end 

"""
	v::PetscBool = PCTelescopeGetUseCoarseDM(petsclib::PetscLibType, pc::AbstractPC) 
Get the flag indicating if the coarse `DM` attached to `DM` associated with the `PC` will be used in constructing
the `PC` on the reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - the flag

Level: advanced

See also: `DM`, `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`, `PCTelescopeSetUseCoarseDM()`

# External Links
$(_doc_external("PC/PCTelescopeGetUseCoarseDM"))
"""
function PCTelescopeGetUseCoarseDM(petsclib::PetscLibType, pc::AbstractPC)
    throw(MethodError(PCTelescopeGetUseCoarseDM, (petsclib, pc)))
end

@for_petsc function PCTelescopeGetUseCoarseDM(petsclib::$UnionPetscLib, pc::AbstractPC )
	v_ = Ref{PetscBool}()

    @chk ccall(
               (:PCTelescopeGetUseCoarseDM, $petsc_library),
               PetscErrorCode,
               (CPC, Ptr{PetscBool}),
               pc, v_,
              )

	v = v_[]

	return v
end 

"""
	PCTelescopeSetIgnoreDM(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool) 
Set a flag to ignore any `DM` attached to the `PC` when constructing the `PC` on the
reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - Use `PETSC_TRUE` to ignore any `DM`

Level: advanced

See also: `DM`, `PCTELESCOPE`, `PCTelescopeGetIgnoreDM()`

# External Links
$(_doc_external("PC/PCTelescopeSetIgnoreDM"))
"""
function PCTelescopeSetIgnoreDM(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool)
    throw(MethodError(PCTelescopeSetIgnoreDM, (petsclib, pc, v)))
end

@for_petsc function PCTelescopeSetIgnoreDM(petsclib::$UnionPetscLib, pc::AbstractPC, v::PetscBool )

    @chk ccall(
               (:PCTelescopeSetIgnoreDM, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, v,
              )


	return nothing
end 

"""
	PCTelescopeSetIgnoreKSPComputeOperators(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool) 
Set a flag to have `PCTELESCOPE` ignore the function provided to `KSPComputeOperators()` in
constructint the matrix on the reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - Use `PETSC_TRUE` to ignore the function (if defined) set via `KSPSetComputeOperators()` on `pc`

Level: advanced

See also: `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`, `PCTelescopeSetUseCoarseDM()`, `PCTelescopeGetIgnoreKSPComputeOperators()`

# External Links
$(_doc_external("PC/PCTelescopeSetIgnoreKSPComputeOperators"))
"""
function PCTelescopeSetIgnoreKSPComputeOperators(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool)
    throw(MethodError(PCTelescopeSetIgnoreKSPComputeOperators, (petsclib, pc, v)))
end

@for_petsc function PCTelescopeSetIgnoreKSPComputeOperators(petsclib::$UnionPetscLib, pc::AbstractPC, v::PetscBool )

    @chk ccall(
               (:PCTelescopeSetIgnoreKSPComputeOperators, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, v,
              )


	return nothing
end 

"""
	PCTelescopeSetReductionFactor(petsclib::PetscLibType, pc::AbstractPC, fact::PetscInt) 
Sets the factor by which the original number of MPI processes will been reduced by when
constructing the subcommunicator to be used with the `PCTELESCOPE`.

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `fact` - the reduction factor

Level: advanced

See also: `PCTELESCOPE`, `PCTelescopeGetReductionFactor()`

# External Links
$(_doc_external("PC/PCTelescopeSetReductionFactor"))
"""
function PCTelescopeSetReductionFactor(petsclib::PetscLibType, pc::AbstractPC, fact::Integer)
    throw(MethodError(PCTelescopeSetReductionFactor, (petsclib, pc, fact)))
end

@for_petsc function PCTelescopeSetReductionFactor(petsclib::$UnionPetscLib, pc::AbstractPC, fact::$PetscInt )

    @chk ccall(
               (:PCTelescopeSetReductionFactor, $petsc_library),
               PetscErrorCode,
               (CPC, $PetscInt),
               pc, fact,
              )


	return nothing
end 

"""
	PCTelescopeSetSubcommType(petsclib::PetscLibType, pc::AbstractPC, subcommtype::PetscSubcommType) 
set subcommunicator type `PetscSubcommType` (interlaced or contiguous) to be used when
the subcommunicator is generated from the given `PC`

Logically Collective

Input Parameters:
- `pc`          - the preconditioner context
- `subcommtype` - the subcommunicator type (see `PetscSubcommType`)

Level: advanced

See also: `PetscSubcommType`, `PetscSubcomm`, `PCTELESCOPE`, `PCTelescopeGetSubcommType()`

# External Links
$(_doc_external("PC/PCTelescopeSetSubcommType"))
"""
function PCTelescopeSetSubcommType(petsclib::PetscLibType, pc::AbstractPC, subcommtype::PetscSubcommType)
    throw(MethodError(PCTelescopeSetSubcommType, (petsclib, pc, subcommtype)))
end

@for_petsc function PCTelescopeSetSubcommType(petsclib::$UnionPetscLib, pc::AbstractPC, subcommtype::PetscSubcommType )

    @chk ccall(
               (:PCTelescopeSetSubcommType, $petsc_library),
               PetscErrorCode,
               (CPC, PetscSubcommType),
               pc, subcommtype,
              )


	return nothing
end 

"""
	PCTelescopeSetUseCoarseDM(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool) 
Set a flag to query the `DM` attached to the `PC` if it also has a coarse `DM` and utilize that `DM`
in constructing the `PC` on the reduced number of MPI processes

Not Collective

Input Parameter:
- `pc` - the preconditioner context

Output Parameter:
- `v` - Use `PETSC_FALSE` to ignore any coarse `DM`

Level: advanced

See also: `DM`, `PCTELESCOPE`, `PCTelescopeSetIgnoreDM()`

# External Links
$(_doc_external("PC/PCTelescopeSetUseCoarseDM"))
"""
function PCTelescopeSetUseCoarseDM(petsclib::PetscLibType, pc::AbstractPC, v::PetscBool)
    throw(MethodError(PCTelescopeSetUseCoarseDM, (petsclib, pc, v)))
end

@for_petsc function PCTelescopeSetUseCoarseDM(petsclib::$UnionPetscLib, pc::AbstractPC, v::PetscBool )

    @chk ccall(
               (:PCTelescopeSetUseCoarseDM, $petsc_library),
               PetscErrorCode,
               (CPC, PetscBool),
               pc, v,
              )


	return nothing
end 

"""
	PCView(petsclib::PetscLibType, pc::AbstractPC, viewer::PetscViewer) 
Prints information about the `PC`

Collective

Input Parameters:
- `pc`     - the `PC` preconditioner context
- `viewer` - optional `PetscViewer` visualization context

Level: intermediate

See also: `PC`, `PetscViewer`, `PetscViewerType`, `KSPView()`, `PetscViewerASCIIOpen()`

# External Links
$(_doc_external("PC/PCView"))
"""
function PCView(petsclib::PetscLibType, pc::AbstractPC, viewer::PetscViewer)
    throw(MethodError(PCView, (petsclib, pc, viewer)))
end

@for_petsc function PCView(petsclib::$UnionPetscLib, pc::AbstractPC, viewer::PetscViewer )
	pc.ptr == C_NULL && throw_null_handle(pc, "PCView", "pc")

    @chk ccall(
               (:PCView, $petsc_library),
               PetscErrorCode,
               (CPC, PetscViewer),
               pc, viewer,
              )


	return nothing
end 

"""
	PCViewFromOptions(petsclib::PetscLibType, A::AbstractPC, obj, name::String) 
View (print or provide information about) the `PC`, based on options in the options database

Collective

Input Parameters:
- `A`    - the `PC` context
- `obj`  - Optional object that provides the options prefix
- `name` - command line option name

Options Database Key:
- `-name [viewertype][:...]` - option name and values. See `PetscObjectViewFromOptions()` for the possible arguments

Level: developer

See also: `PC`, `PCView`, `PetscObjectViewFromOptions()`, `PCCreate()`

# External Links
$(_doc_external("PC/PCViewFromOptions"))
"""
function PCViewFromOptions(petsclib::PetscLibType, A::AbstractPC, obj, name::String)
    throw(MethodError(PCViewFromOptions, (petsclib, A, obj, name)))
end

@for_petsc function PCViewFromOptions(petsclib::$UnionPetscLib, A::AbstractPC, obj, name::String )
	A.ptr == C_NULL && throw_null_handle(A, "PCViewFromOptions", "A")

    @chk ccall(
               (:PCViewFromOptions, $petsc_library),
               PetscErrorCode,
               (CPC, PetscObject, Ptr{Cchar}),
               A, obj, name,
              )


	return nothing
end 

