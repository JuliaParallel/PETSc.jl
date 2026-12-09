"""
	MatCoarsenApply(petsclib::PetscLibType, coarser::MatCoarsen) 
Gets a coarsen for a matrix.

Collective

Input Parameter:
- `coarser` - the coarsen

Options Database Keys:
- `-mat_coarsen_type (mis|hem|misk)` - `mis`: maximal independent set based; `misk`: distance k MIS; `hem`: heavy edge matching
- `-mat_coarsen_view`                - view the coarsening object

Level: advanced

See also: `MatCoarsen`, `MatCoarsenSetFromOptions()`, `MatCoarsenSetType()`, `MatCoarsenRegister()`, `MatCoarsenCreate()`,
`MatCoarsenDestroy()`, `MatCoarsenSetAdjacency()`,
`MatCoarsenGetData()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenApply"))
"""
function MatCoarsenApply(petsclib::PetscLibType, coarser::MatCoarsen)
    throw(MethodError(MatCoarsenApply, (petsclib, coarser)))
end

@for_petsc function MatCoarsenApply(petsclib::$UnionPetscLib, coarser::MatCoarsen )

    @chk ccall(
               (:MatCoarsenApply, $petsc_library),
               PetscErrorCode,
               (MatCoarsen,),
               coarser,
              )


	return nothing
end 

"""
	newcrs::MatCoarsen = MatCoarsenCreate(petsclib::PetscLibType, comm::MPI_Comm) 
Creates a coarsen context.

Collective

Input Parameter:
- `comm` - MPI communicator

Output Parameter:
- `newcrs` - location to put the context

Level: advanced

See also: `MatCoarsen`, `MatCoarsenSetType()`, `MatCoarsenApply()`, `MatCoarsenDestroy()`,
`MatCoarsenSetAdjacency()`, `MatCoarsenGetData()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenCreate"))
"""
function MatCoarsenCreate(petsclib::PetscLibType, comm::MPI_Comm)
    throw(MethodError(MatCoarsenCreate, (petsclib, comm)))
end

@for_petsc function MatCoarsenCreate(petsclib::$UnionPetscLib, comm::MPI_Comm )
	newcrs_ = Ref{MatCoarsen}()

    @chk ccall(
               (:MatCoarsenCreate, $petsc_library),
               PetscErrorCode,
               (MPI_Comm, Ptr{MatCoarsen}),
               comm, newcrs_,
              )

	newcrs = newcrs_[]

	return newcrs
end 

"""
	MatCoarsenDestroy(petsclib::PetscLibType, agg::Union{MatCoarsen, Ref{MatCoarsen}}) 
Destroys the coarsen context.

Collective

Input Parameter:
- `agg` - the coarsen context

Level: advanced

See also: `MatCoarsen`, `MatCoarsenCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenDestroy"))
"""
function MatCoarsenDestroy(petsclib::PetscLibType, agg::Union{MatCoarsen, Ref{MatCoarsen}})
    throw(MethodError(MatCoarsenDestroy, (petsclib, agg)))
end

@for_petsc function MatCoarsenDestroy(petsclib::$UnionPetscLib, agg::Union{MatCoarsen, Ref{MatCoarsen}} )
	agg_ = agg isa Base.RefValue ? agg : Ref{MatCoarsen}(agg)

    @chk ccall(
               (:MatCoarsenDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{MatCoarsen},),
               agg_,
              )


	return nothing
end 

"""
	llist::Ptr{PetscCoarsenData} = MatCoarsenGetData(petsclib::PetscLibType, coarser::MatCoarsen) 
Gets the weights for vertices for a coarsener.

Logically Collective, No Fortran Support

Input Parameter:
- `coarser` - the coarsen context

Output Parameter:
- `llist` - linked list of aggregates

Level: advanced

See also: `MatCoarsen`, `MatCoarsenApply()`, `MatCoarsenCreate()`, `MatCoarsenSetType()`, `PetscCoarsenData`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenGetData"))
"""
function MatCoarsenGetData(petsclib::PetscLibType, coarser::MatCoarsen)
    throw(MethodError(MatCoarsenGetData, (petsclib, coarser)))
end

@for_petsc function MatCoarsenGetData(petsclib::$UnionPetscLib, coarser::MatCoarsen )
	llist_ = Ref{Ptr{PetscCoarsenData}}()

    @chk ccall(
               (:MatCoarsenGetData, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, Ptr{Ptr{PetscCoarsenData}}),
               coarser, llist_,
              )

	llist = llist_[]

	return llist
end 

"""
	type::String = MatCoarsenGetType(petsclib::PetscLibType, coarsen::MatCoarsen) 
Gets the Coarsen method type and name (as a string)
from the coarsen context.

Not Collective

Input Parameter:
- `coarsen` - the coarsen context

Output Parameter:
- `type` - coarsener type

Level: advanced

See also: `MatCoarsen`, `MatCoarsenCreate()`, `MatCoarsenType`, `MatCoarsenSetType()`, `MatCoarsenRegister()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenGetType"))
"""
function MatCoarsenGetType(petsclib::PetscLibType, coarsen::MatCoarsen)
    throw(MethodError(MatCoarsenGetType, (petsclib, coarsen)))
end

@for_petsc function MatCoarsenGetType(petsclib::$UnionPetscLib, coarsen::MatCoarsen )
	type_ = Ref{MatCoarsenType}()

    @chk ccall(
               (:MatCoarsenGetType, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, Ptr{MatCoarsenType}),
               coarsen, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	k::PetscInt = MatCoarsenMISKGetDistance(petsclib::PetscLibType, crs::MatCoarsen) 
gets the distance to be used by MISK

Collective

Input Parameter:
- `crs` - the coarsen

Output Parameter:
- `k` - the distance

Level: advanced

See also: `MATCOARSENMISK`, `MatCoarsen`, `MatCoarsenSetFromOptions()`, `MatCoarsenSetType()`,
`MatCoarsenRegister()`, `MatCoarsenCreate()`, `MatCoarsenDestroy()`,
`MatCoarsenSetAdjacency()`, `MatCoarsenGetData()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenMISKGetDistance"))
"""
function MatCoarsenMISKGetDistance(petsclib::PetscLibType, crs::MatCoarsen)
    throw(MethodError(MatCoarsenMISKGetDistance, (petsclib, crs)))
end

@for_petsc function MatCoarsenMISKGetDistance(petsclib::$UnionPetscLib, crs::MatCoarsen )
	k_ = Ref{$PetscInt}()

    @chk ccall(
               (:MatCoarsenMISKGetDistance, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, Ptr{$PetscInt}),
               crs, k_,
              )

	k = k_[]

	return k
end 

"""
	MatCoarsenMISKSetDistance(petsclib::PetscLibType, crs::MatCoarsen, k::PetscInt) 
the distance to be used by MISK

Collective

Input Parameters:
- `crs` - the coarsen
- `k`   - the distance

Options Database Key:
- `-mat_coarsen_misk_distance k` - distance for MIS

Level: advanced

See also: `MATCOARSENMISK`, `MatCoarsen`, `MatCoarsenSetFromOptions()`, `MatCoarsenSetType()`, `MatCoarsenRegister()`, `MatCoarsenCreate()`,
`MatCoarsenDestroy()`, `MatCoarsenSetAdjacency()`, `MatCoarsenMISKGetDistance()`,
`MatCoarsenGetData()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenMISKSetDistance"))
"""
function MatCoarsenMISKSetDistance(petsclib::PetscLibType, crs::MatCoarsen, k::Integer)
    throw(MethodError(MatCoarsenMISKSetDistance, (petsclib, crs, k)))
end

@for_petsc function MatCoarsenMISKSetDistance(petsclib::$UnionPetscLib, crs::MatCoarsen, k::$PetscInt )

    @chk ccall(
               (:MatCoarsenMISKSetDistance, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, $PetscInt),
               crs, k,
              )


	return nothing
end 

"""
	MatCoarsenRegister(petsclib::PetscLibType, sname::String, fnc::external) 
Adds a new sparse matrix coarsening algorithm to the matrix package.

Logically Collective, No Fortran Support

Input Parameters:
- `sname`    - name of coarsen (for example `MATCOARSENMIS`)
- `function` - function pointer that creates the coarsen type

Level: developer

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenSetType()`, `MatCoarsenCreate()`, `MatCoarsenRegisterDestroy()`, `MatCoarsenRegisterAll()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenRegister"))
"""
function MatCoarsenRegister(petsclib::PetscLibType, sname::String, fnc::external)
    throw(MethodError(MatCoarsenRegister, (petsclib, sname, fnc)))
end

@for_petsc function MatCoarsenRegister(petsclib::$UnionPetscLib, sname::String, fnc::external )

    @chk ccall(
               (:MatCoarsenRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, fnc,
              )


	return nothing
end 

"""
	MatCoarsenSetAdjacency(petsclib::PetscLibType, agg::MatCoarsen, adj::AbstractPetscMat) 
Sets the adjacency graph (matrix) of the thing to be coarsened.

Collective

Input Parameters:
- `agg` - the coarsen context
- `adj` - the adjacency matrix

Level: advanced

See also: `MatCoarsen`, `MatCoarsenSetFromOptions()`, `Mat`, `MatCoarsenCreate()`, `MatCoarsenApply()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetAdjacency"))
"""
function MatCoarsenSetAdjacency(petsclib::PetscLibType, agg::MatCoarsen, adj::AbstractPetscMat)
    throw(MethodError(MatCoarsenSetAdjacency, (petsclib, agg, adj)))
end

@for_petsc function MatCoarsenSetAdjacency(petsclib::$UnionPetscLib, agg::MatCoarsen, adj::AbstractPetscMat )
	adj.ptr == C_NULL && throw_null_handle(adj, "MatCoarsenSetAdjacency", "adj")

    @chk ccall(
               (:MatCoarsenSetAdjacency, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, CMat),
               agg, adj,
              )


	return nothing
end 

"""
	MatCoarsenSetFromOptions(petsclib::PetscLibType, coarser::MatCoarsen) 
Sets various coarsen options from the options database.

Collective

Input Parameter:
- `coarser` - the coarsen context.

Options Database Key:
- `-mat_coarsen_type  (mis|hem|misk)` - see `MatCoarsenType`
- `-mat_coarsen_max_it its`           - number of iterations to use in the coarsening process, see `MatCoarsenSetMaximumIterations()`
- `-mat_coarsen_threshold threshold`  - see `MatCoarsenSetThreshold()`, for `MATCOARSENHEM` only

Level: advanced

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenApply()`, `MatCoarsenCreate()`, `MatCoarsenSetType()`,
`MatCoarsenSetMaximumIterations()`, `MATCOARSENHEM`, `MATCOARSENMIS`, `MATCOARSENMISK`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetFromOptions"))
"""
function MatCoarsenSetFromOptions(petsclib::PetscLibType, coarser::MatCoarsen)
    throw(MethodError(MatCoarsenSetFromOptions, (petsclib, coarser)))
end

@for_petsc function MatCoarsenSetFromOptions(petsclib::$UnionPetscLib, coarser::MatCoarsen )

    @chk ccall(
               (:MatCoarsenSetFromOptions, $petsc_library),
               PetscErrorCode,
               (MatCoarsen,),
               coarser,
              )


	return nothing
end 

"""
	MatCoarsenSetGreedyOrdering(petsclib::PetscLibType, coarser::MatCoarsen, perm::AbstractIS) 
Sets the ordering of the vertices to use with a greedy coarsening method

Logically Collective

Input Parameters:
- `coarser` - the coarsen context
- `perm`    - vertex ordering of (greedy) algorithm

Level: advanced

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenCreate()`, `MatCoarsenSetType()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetGreedyOrdering"))
"""
function MatCoarsenSetGreedyOrdering(petsclib::PetscLibType, coarser::MatCoarsen, perm::AbstractIS)
    throw(MethodError(MatCoarsenSetGreedyOrdering, (petsclib, coarser, perm)))
end

@for_petsc function MatCoarsenSetGreedyOrdering(petsclib::$UnionPetscLib, coarser::MatCoarsen, perm::AbstractIS )

    @chk ccall(
               (:MatCoarsenSetGreedyOrdering, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, CIS),
               coarser, perm,
              )


	return nothing
end 

"""
	MatCoarsenSetMaximumIterations(petsclib::PetscLibType, coarse::MatCoarsen, n::PetscInt) 
Maximum `MATCOARSENHEM` iterations to use

Logically Collective

Input Parameters:
- `coarse` - the coarsen context
- `n`      - number of HEM iterations

Options Database Key:
- `-mat_coarsen_max_it n` - Maximum `MATCOARSENHEM` iterations to use

Level: intermediate

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenApply()`, `MatCoarsenCreate()`, `MatCoarsenSetType()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetMaximumIterations"))
"""
function MatCoarsenSetMaximumIterations(petsclib::PetscLibType, coarse::MatCoarsen, n::Integer)
    throw(MethodError(MatCoarsenSetMaximumIterations, (petsclib, coarse, n)))
end

@for_petsc function MatCoarsenSetMaximumIterations(petsclib::$UnionPetscLib, coarse::MatCoarsen, n::$PetscInt )

    @chk ccall(
               (:MatCoarsenSetMaximumIterations, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, $PetscInt),
               coarse, n,
              )


	return nothing
end 

"""
	MatCoarsenSetStrengthIndex(petsclib::PetscLibType, coarse::MatCoarsen, n::PetscInt, idx::Vector{PetscInt}) 
Index array to use for index to use for strength of connection

Logically Collective

Input Parameters:
- `coarse` - the coarsen context
- `n`      - number of indices
- `idx`    - array of indices

Options Database Key:
- `-mat_coarsen_strength_index` - array of subset of variables per vertex to use for strength norm, -1 for using all (default)

Level: intermediate

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenApply()`, `MatCoarsenCreate()`, `MatCoarsenSetType()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetStrengthIndex"))
"""
function MatCoarsenSetStrengthIndex(petsclib::PetscLibType, coarse::MatCoarsen, n::Integer, idx::AbstractVector{<:Number})
    throw(MethodError(MatCoarsenSetStrengthIndex, (petsclib, coarse, n, idx)))
end

@for_petsc function MatCoarsenSetStrengthIndex(petsclib::$UnionPetscLib, coarse::MatCoarsen, n::$PetscInt, idx::Vector{$PetscInt} )

    @chk ccall(
               (:MatCoarsenSetStrengthIndex, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, $PetscInt, Ptr{$PetscInt}),
               coarse, n, idx,
              )


	return nothing
end 

"""
	MatCoarsenSetStrictAggs(petsclib::PetscLibType, agg::MatCoarsen, str::PetscBool) 
Set whether to keep strict (non overlapping) aggregates in the linked list of aggregates for a coarsen context

Logically Collective

Input Parameters:
- `agg` - the coarsen context
- `str` - `PETSC_TRUE` keep strict aggregates, `PETSC_FALSE` allow overlap

Level: advanced

See also: `MatCoarsen`, `MatCoarsenCreate()`, `MatCoarsenSetFromOptions()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetStrictAggs"))
"""
function MatCoarsenSetStrictAggs(petsclib::PetscLibType, agg::MatCoarsen, str::PetscBool)
    throw(MethodError(MatCoarsenSetStrictAggs, (petsclib, agg, str)))
end

@for_petsc function MatCoarsenSetStrictAggs(petsclib::$UnionPetscLib, agg::MatCoarsen, str::PetscBool )

    @chk ccall(
               (:MatCoarsenSetStrictAggs, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, PetscBool),
               agg, str,
              )


	return nothing
end 

"""
	MatCoarsenSetThreshold(petsclib::PetscLibType, coarse::MatCoarsen, b::PetscReal) 
Set the threshold for HEM

Logically Collective

Input Parameters:
- `coarse` - the coarsen context
- `b`      - threshold value, default is 0

Options Database Key:
- `-mat_coarsen_threshold b` - threshold

Level: intermediate

See also: `MatCoarsen`, `MatCoarsenType`, `MatCoarsenApply()`, `MatCoarsenCreate()`, `MatCoarsenSetType()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetThreshold"))
"""
function MatCoarsenSetThreshold(petsclib::PetscLibType, coarse::MatCoarsen, b::Real)
    throw(MethodError(MatCoarsenSetThreshold, (petsclib, coarse, b)))
end

@for_petsc function MatCoarsenSetThreshold(petsclib::$UnionPetscLib, coarse::MatCoarsen, b::$PetscReal )

    @chk ccall(
               (:MatCoarsenSetThreshold, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, $PetscReal),
               coarse, b,
              )


	return nothing
end 

"""
	MatCoarsenSetType(petsclib::PetscLibType, coarser::MatCoarsen, type::String) 
Sets the type of aggregator to use

Collective

Input Parameters:
- `coarser` - the coarsen context.
- `type`    - a known coarsening method

Options Database Key:
- `-mat_coarsen_type  type` - maximal independent set based; distance k MIS; heavy edge matching

Level: advanced

See also: `MatCoarsen`, `MatCoarsenCreate()`, `MatCoarsenApply()`, `MatCoarsenType`, `MatCoarsenGetType()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenSetType"))
"""
function MatCoarsenSetType(petsclib::PetscLibType, coarser::MatCoarsen, type::String)
    throw(MethodError(MatCoarsenSetType, (petsclib, coarser, type)))
end

@for_petsc function MatCoarsenSetType(petsclib::$UnionPetscLib, coarser::MatCoarsen, type::String )

    @chk ccall(
               (:MatCoarsenSetType, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, MatCoarsenType),
               coarser, type,
              )


	return nothing
end 

"""
	MatCoarsenView(petsclib::PetscLibType, agg::MatCoarsen, viewer::PetscViewer) 
Prints the coarsen data structure.

Collective

Input Parameters:
- `agg`    - the coarsen context
- `viewer` - optional visualization context

For viewing the options database see `MatCoarsenViewFromOptions()`

Level: advanced

See also: `MatCoarsen`, `PetscViewer`, `PetscViewerASCIIOpen()`, `MatCoarsenViewFromOptions`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenView"))
"""
function MatCoarsenView(petsclib::PetscLibType, agg::MatCoarsen, viewer::PetscViewer)
    throw(MethodError(MatCoarsenView, (petsclib, agg, viewer)))
end

@for_petsc function MatCoarsenView(petsclib::$UnionPetscLib, agg::MatCoarsen, viewer::PetscViewer )

    @chk ccall(
               (:MatCoarsenView, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, PetscViewer),
               agg, viewer,
              )


	return nothing
end 

"""
	MatCoarsenViewFromOptions(petsclib::PetscLibType, A::MatCoarsen, obj, name::String) 
View the coarsener from the options database

Collective

Input Parameters:
- `A`    - the coarsen context
- `obj`  - Optional object that provides the prefix for the option name
- `name` - command line option (usually `-mat_coarsen_view`)

Options Database Key:
- `-name [viewertype][:...]` - option name and values. See `PetscObjectViewFromOptions()` for the possible arguments

Level: intermediate

See also: `MatCoarsen`, `MatCoarsenView()`, `PetscObjectViewFromOptions()`, `MatCoarsenCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatCoarsenViewFromOptions"))
"""
function MatCoarsenViewFromOptions(petsclib::PetscLibType, A::MatCoarsen, obj, name::String)
    throw(MethodError(MatCoarsenViewFromOptions, (petsclib, A, obj, name)))
end

@for_petsc function MatCoarsenViewFromOptions(petsclib::$UnionPetscLib, A::MatCoarsen, obj, name::String )

    @chk ccall(
               (:MatCoarsenViewFromOptions, $petsc_library),
               PetscErrorCode,
               (MatCoarsen, PetscObject, Ptr{Cchar}),
               A, obj, name,
              )


	return nothing
end 

"""
	coloring::ISColoring = MatColoringApply(petsclib::PetscLibType, mc::MatColoring) 
Apply the coloring to the matrix, producing index
sets corresponding to a number of independent sets in the induced
graph.

Collective

Input Parameter:
- `mc` - the `MatColoring` context

Output Parameter:
- `coloring` - the `ISColoring` instance containing the coloring

Level: beginner

See also: `ISColoring`, `MatColoring`, `MatColoringCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringApply"))
"""
function MatColoringApply(petsclib::PetscLibType, mc::MatColoring)
    throw(MethodError(MatColoringApply, (petsclib, mc)))
end

@for_petsc function MatColoringApply(petsclib::$UnionPetscLib, mc::MatColoring )
	coloring_ = Ref{ISColoring}()

    @chk ccall(
               (:MatColoringApply, $petsc_library),
               PetscErrorCode,
               (MatColoring, Ptr{ISColoring}),
               mc, coloring_,
              )

	coloring = coloring_[]

	return coloring
end 

"""
	mcptr::MatColoring = MatColoringCreate(petsclib::PetscLibType, m::AbstractPetscMat) 
Creates a matrix coloring context.

Collective

Input Parameter:
- `m` - a `Mat` from which a coloring is derived

Output Parameter:
- `mcptr` - the new `MatColoring` context

Options Database Keys:
- `-mat_coloring_type`      - the type of coloring algorithm used. See `MatColoringType`.
- `-mat_coloring_maxcolors` - the maximum number of relevant colors, all nodes not in a color are in maxcolors+1
- `-mat_coloring_distance`  - compute a distance 1,2,... coloring.
- `-mat_coloring_view`      - print information about the coloring and the produced index sets
- `-mat_coloring_test`      - debugging option that prints all coloring incompatibilities
- `-mat_is_coloring_test`   - debugging option that throws an error if MatColoringApply() generates an incorrect iscoloring

Level: beginner

See also: `MatColoringSetFromOptions()`, `MatColoring`, `MatColoringApply()`, `MatFDColoringCreate()`, `DMCreateColoring()`, `MatColoringType`

# External Links
$(_doc_external("MatGraphOperations/MatColoringCreate"))
"""
function MatColoringCreate(petsclib::PetscLibType, m::AbstractPetscMat)
    throw(MethodError(MatColoringCreate, (petsclib, m)))
end

@for_petsc function MatColoringCreate(petsclib::$UnionPetscLib, m::AbstractPetscMat )
	m.ptr == C_NULL && throw_null_handle(m, "MatColoringCreate", "m")
	mcptr_ = Ref{MatColoring}()

    @chk ccall(
               (:MatColoringCreate, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{MatColoring}),
               m, mcptr_,
              )

	mcptr = mcptr_[]

	return mcptr
end 

"""
	weights::Ptr{PetscReal},lperm::Ptr{PetscInt} = MatColoringCreateWeights(petsclib::PetscLibType, mc::MatColoring) 
Create per-row weights and, optionally, a decreasing-order permutation of them
for a `MatColoring`, using the weight scheme set on the `MatColoring`.

Collective

Input Parameter:
- `mc` - the `MatColoring`

Output Parameters:
- `weights` - the array of per-row weights, or `NULL` if not needed
- `lperm`   - the permutation that sorts `weights` in decreasing order, or `NULL` if not needed

Level: developer

See also: `MatColoring`, `MatColoringWeightType`, `MatColoringSetWeights()`, `MatColoringGetDegrees()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringCreateWeights"))
"""
function MatColoringCreateWeights(petsclib::PetscLibType, mc::MatColoring)
    throw(MethodError(MatColoringCreateWeights, (petsclib, mc)))
end

@for_petsc function MatColoringCreateWeights(petsclib::$UnionPetscLib, mc::MatColoring )
	weights_ = Ref{Ptr{$PetscReal}}()
	lperm_ = Ref{Ptr{$PetscInt}}()

    @chk ccall(
               (:MatColoringCreateWeights, $petsc_library),
               PetscErrorCode,
               (MatColoring, Ptr{Ptr{$PetscReal}}, Ptr{Ptr{$PetscInt}}),
               mc, weights_, lperm_,
              )

	weights = weights_[]
	lperm = lperm_[]

	return weights,lperm
end 

"""
	MatColoringDestroy(petsclib::PetscLibType, mc::Union{MatColoring, Ref{MatColoring}}) 
Destroys the matrix coloring context

Collective

Input Parameter:
- `mc` - the `MatColoring` context

Level: beginner

See also: `MatColoring`, `MatColoringCreate()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringDestroy"))
"""
function MatColoringDestroy(petsclib::PetscLibType, mc::Union{MatColoring, Ref{MatColoring}})
    throw(MethodError(MatColoringDestroy, (petsclib, mc)))
end

@for_petsc function MatColoringDestroy(petsclib::$UnionPetscLib, mc::Union{MatColoring, Ref{MatColoring}} )
	mc_ = mc isa Base.RefValue ? mc : Ref{MatColoring}(mc)

    @chk ccall(
               (:MatColoringDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{MatColoring},),
               mc_,
              )


	return nothing
end 

"""
	degrees::Vector{PetscInt} = MatColoringGetDegrees(petsclib::PetscLibType, G::AbstractPetscMat, distance::PetscInt) 
Compute the number of vertices reachable in the graph within a given distance for each locally owned row.

Collective

Input Parameters:
- `G`        - the graph matrix
- `distance` - the distance (in graph edges) used to define the neighborhood

Output Parameter:
- `degrees` - array (of local size) of neighborhood sizes for each row

Level: developer

See also: `MatColoring`, `MatColoringCreateWeights()`, `MatColoringSetWeights()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringGetDegrees"))
"""
function MatColoringGetDegrees(petsclib::PetscLibType, G::AbstractPetscMat, distance::Integer)
    throw(MethodError(MatColoringGetDegrees, (petsclib, G, distance)))
end

@for_petsc function MatColoringGetDegrees(petsclib::$UnionPetscLib, G::AbstractPetscMat, distance::$PetscInt )
	G.ptr == C_NULL && throw_null_handle(G, "MatColoringGetDegrees", "G")
	degrees = Vector{$PetscInt}(undef, MatGetLocalSize(petsclib, G)[1])

    @chk ccall(
               (:MatColoringGetDegrees, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscInt, Ptr{$PetscInt}),
               G, distance, degrees,
              )


	return degrees
end 

"""
	dist::PetscInt = MatColoringGetDistance(petsclib::PetscLibType, mc::MatColoring) 
Gets the distance of the coloring

Logically Collective

Input Parameter:
- `mc` - the `MatColoring` context

Output Parameter:
- `dist` - the current distance being used for the coloring.

Level: beginner

See also: `MatColoring`, `MatColoringSetDistance()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringGetDistance"))
"""
function MatColoringGetDistance(petsclib::PetscLibType, mc::MatColoring)
    throw(MethodError(MatColoringGetDistance, (petsclib, mc)))
end

@for_petsc function MatColoringGetDistance(petsclib::$UnionPetscLib, mc::MatColoring )
	dist_ = Ref{$PetscInt}()

    @chk ccall(
               (:MatColoringGetDistance, $petsc_library),
               PetscErrorCode,
               (MatColoring, Ptr{$PetscInt}),
               mc, dist_,
              )

	dist = dist_[]

	return dist
end 

"""
	maxcolors::PetscInt = MatColoringGetMaxColors(petsclib::PetscLibType, mc::MatColoring) 
Gets the maximum number of colors

Logically Collective

Input Parameter:
- `mc` - the `MatColoring` context

Output Parameter:
- `maxcolors` - the current maximum number of colors to produce

Level: beginner

See also: `MatColoring`, `MatColoringSetMaxColors()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringGetMaxColors"))
"""
function MatColoringGetMaxColors(petsclib::PetscLibType, mc::MatColoring)
    throw(MethodError(MatColoringGetMaxColors, (petsclib, mc)))
end

@for_petsc function MatColoringGetMaxColors(petsclib::$UnionPetscLib, mc::MatColoring )
	maxcolors_ = Ref{$PetscInt}()

    @chk ccall(
               (:MatColoringGetMaxColors, $petsc_library),
               PetscErrorCode,
               (MatColoring, Ptr{$PetscInt}),
               mc, maxcolors_,
              )

	maxcolors = maxcolors_[]

	return maxcolors
end 

"""
	iscoloring::ISColoring = MatColoringPatch(petsclib::PetscLibType, mat::AbstractPetscMat, ncolors::PetscInt, n::PetscInt, colorarray::Vector{ISColoringValue}) 
Used inside matrix coloring routines that use `MatGetRowIJ()` and/or
`MatGetColumnIJ()`.

Collective

Input Parameters:
- `mat`        - the matrix
- `ncolors`    - maximum color value
- `n`          - number of entries in colorarray
- `colorarray` - array indicating color for each column

Output Parameter:
- `iscoloring` - coloring generated using colorarray information

Level: developer

See also: `Mat`, `MatGetRowIJ()`, `MatGetColumnIJ()`

# External Links
$(_doc_external("Mat/MatColoringPatch"))
"""
function MatColoringPatch(petsclib::PetscLibType, mat::AbstractPetscMat, ncolors::Integer, n::Integer, colorarray::Vector{ISColoringValue})
    throw(MethodError(MatColoringPatch, (petsclib, mat, ncolors, n, colorarray)))
end

@for_petsc function MatColoringPatch(petsclib::$UnionPetscLib, mat::AbstractPetscMat, ncolors::$PetscInt, n::$PetscInt, colorarray::Vector{ISColoringValue} )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatColoringPatch", "mat")
	iscoloring_ = Ref{ISColoring}()

    @chk ccall(
               (:MatColoringPatch, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscInt, $PetscInt, Ptr{ISColoringValue}, Ptr{ISColoring}),
               mat, ncolors, n, colorarray, iscoloring_,
              )

	iscoloring = iscoloring_[]

	return iscoloring
end 

"""
	MatColoringRegister(petsclib::PetscLibType, sname::String, fnc::external) 
Adds a new sparse matrix coloring to the  matrix package.

Not Collective, No Fortran Support

Input Parameters:
- `sname`    - name of Coloring (for example `MATCOLORINGSL`)
- `function` - function pointer that creates the coloring

Level: developer

See also: `MatColoringType`, `MatColoringRegisterDestroy()`, `MatColoringRegisterAll()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringRegister"))
"""
function MatColoringRegister(petsclib::PetscLibType, sname::String, fnc::external)
    throw(MethodError(MatColoringRegister, (petsclib, sname, fnc)))
end

@for_petsc function MatColoringRegister(petsclib::$UnionPetscLib, sname::String, fnc::external )

    @chk ccall(
               (:MatColoringRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, fnc,
              )


	return nothing
end 

"""
	MatColoringSetDistance(petsclib::PetscLibType, mc::MatColoring, dist::PetscInt) 
Sets the distance of the coloring

Logically Collective

Input Parameters:
- `mc`   - the `MatColoring` context
- `dist` - the distance the coloring should compute

Options Database Key:
- `-mat_coloring_type` - the type of coloring algorithm used. See `MatColoringType`.

Level: beginner

See also: `MatColoring`, `MatColoringSetFromOptions()`, `MatColoringGetDistance()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetDistance"))
"""
function MatColoringSetDistance(petsclib::PetscLibType, mc::MatColoring, dist::Integer)
    throw(MethodError(MatColoringSetDistance, (petsclib, mc, dist)))
end

@for_petsc function MatColoringSetDistance(petsclib::$UnionPetscLib, mc::MatColoring, dist::$PetscInt )

    @chk ccall(
               (:MatColoringSetDistance, $petsc_library),
               PetscErrorCode,
               (MatColoring, $PetscInt),
               mc, dist,
              )


	return nothing
end 

"""
	MatColoringSetFromOptions(petsclib::PetscLibType, mc::MatColoring) 
Sets `MatColoring` options from options database

Collective

Input Parameter:
- `mc` - `MatColoring` context

Options Database Keys:
- `-mat_coloring_type`      - the type of coloring algorithm used. See `MatColoringType`.
- `-mat_coloring_maxcolors` - the maximum number of relevant colors, all nodes not in a color are in maxcolors+1
- `-mat_coloring_distance`  - compute a distance 1,2,... coloring.
- `-mat_coloring_view`      - print information about the coloring and the produced index sets
- `-snes_fd_color`          - instruct SNES to using coloring and then `MatFDColoring` to compute the Jacobians
- `-snes_fd_color_use_mat`  - instruct `SNES` to color the matrix directly instead of the `DM` from which the matrix comes (the default)

Level: beginner

See also: `MatColoring`, `MatColoringApply()`, `MatColoringSetDistance()`, `MatColoringSetType()`, `SNESComputeJacobianDefaultColor()`, `MatColoringType`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetFromOptions"))
"""
function MatColoringSetFromOptions(petsclib::PetscLibType, mc::MatColoring)
    throw(MethodError(MatColoringSetFromOptions, (petsclib, mc)))
end

@for_petsc function MatColoringSetFromOptions(petsclib::$UnionPetscLib, mc::MatColoring )

    @chk ccall(
               (:MatColoringSetFromOptions, $petsc_library),
               PetscErrorCode,
               (MatColoring,),
               mc,
              )


	return nothing
end 

"""
	MatColoringSetMaxColors(petsclib::PetscLibType, mc::MatColoring, maxcolors::PetscInt) 
Sets the maximum number of colors to produce

Logically Collective

Input Parameters:
- `mc`        - the `MatColoring` context
- `maxcolors` - the maximum number of colors to produce

Level: beginner

See also: `MatColoring`, `MatColoringGetMaxColors()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetMaxColors"))
"""
function MatColoringSetMaxColors(petsclib::PetscLibType, mc::MatColoring, maxcolors::Integer)
    throw(MethodError(MatColoringSetMaxColors, (petsclib, mc, maxcolors)))
end

@for_petsc function MatColoringSetMaxColors(petsclib::$UnionPetscLib, mc::MatColoring, maxcolors::$PetscInt )

    @chk ccall(
               (:MatColoringSetMaxColors, $petsc_library),
               PetscErrorCode,
               (MatColoring, $PetscInt),
               mc, maxcolors,
              )


	return nothing
end 

"""
	MatColoringSetType(petsclib::PetscLibType, mc::MatColoring, type::String) 
Sets the type of coloring algorithm used

Collective

Input Parameters:
- `mc`   - the `MatColoring` context
- `type` - the type of coloring

Options Database Key:
- `-mat_coloring_type type` - the name of the type

Level: beginner

See also: `MatColoring`, `MatColoringSetFromOptions()`, `MatColoringType`, `MatColoringCreate()`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetType"))
"""
function MatColoringSetType(petsclib::PetscLibType, mc::MatColoring, type::String)
    throw(MethodError(MatColoringSetType, (petsclib, mc, type)))
end

@for_petsc function MatColoringSetType(petsclib::$UnionPetscLib, mc::MatColoring, type::String )

    @chk ccall(
               (:MatColoringSetType, $petsc_library),
               PetscErrorCode,
               (MatColoring, MatColoringType),
               mc, type,
              )


	return nothing
end 

"""
	MatColoringSetWeightType(petsclib::PetscLibType, mc::MatColoring, wt::MatColoringWeightType) 
Set the type of weight computation used while computing the coloring

Logically Collective

Input Parameters:
- `mc` - the `MatColoring` context
- `wt` - the weight type

Level: beginner

See also: `MatColoring`, `MatColoringWeightType`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetWeightType"))
"""
function MatColoringSetWeightType(petsclib::PetscLibType, mc::MatColoring, wt::MatColoringWeightType)
    throw(MethodError(MatColoringSetWeightType, (petsclib, mc, wt)))
end

@for_petsc function MatColoringSetWeightType(petsclib::$UnionPetscLib, mc::MatColoring, wt::MatColoringWeightType )

    @chk ccall(
               (:MatColoringSetWeightType, $petsc_library),
               PetscErrorCode,
               (MatColoring, MatColoringWeightType),
               mc, wt,
              )


	return nothing
end 

"""
	MatColoringSetWeights(petsclib::PetscLibType, mc::MatColoring, weights::Vector{PetscReal}, lperm::Vector{PetscInt}) 
Provide user weights (and optionally a permutation ordering) for a `MatColoring`.

Collective

Input Parameters:
- `mc`      - the `MatColoring`
- `weights` - array of per-row weights, or `NULL` to clear any previously set weights
- `lperm`   - the permutation sorting `weights` in decreasing order, or `NULL` to have it computed

Level: developer

See also: `MatColoring`, `MatColoringCreateWeights()`, `MatColoringGetDegrees()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringSetWeights"))
"""
function MatColoringSetWeights(petsclib::PetscLibType, mc::MatColoring, weights::AbstractVector{<:Number}, lperm::AbstractVector{<:Number})
    throw(MethodError(MatColoringSetWeights, (petsclib, mc, weights, lperm)))
end

@for_petsc function MatColoringSetWeights(petsclib::$UnionPetscLib, mc::MatColoring, weights::Vector{$PetscReal}, lperm::Vector{$PetscInt} )

    @chk ccall(
               (:MatColoringSetWeights, $petsc_library),
               PetscErrorCode,
               (MatColoring, Ptr{$PetscReal}, Ptr{$PetscInt}),
               mc, weights, lperm,
              )


	return nothing
end 

"""
	MatColoringView(petsclib::PetscLibType, mc::MatColoring, viewer::PetscViewer) 
Output details about the `MatColoring`.

Collective

Input Parameters:
- `mc`     - the `MatColoring` context
- `viewer` - the Viewer context

Level: beginner

See also: `PetscViewer`, `MatColoring`, `MatColoringApply()`

# External Links
$(_doc_external("MatGraphOperations/MatColoringView"))
"""
function MatColoringView(petsclib::PetscLibType, mc::MatColoring, viewer::PetscViewer)
    throw(MethodError(MatColoringView, (petsclib, mc, viewer)))
end

@for_petsc function MatColoringView(petsclib::$UnionPetscLib, mc::MatColoring, viewer::PetscViewer )

    @chk ccall(
               (:MatColoringView, $petsc_library),
               PetscErrorCode,
               (MatColoring, PetscViewer),
               mc, viewer,
              )


	return nothing
end 

"""
	MatFDColoringApply(petsclib::PetscLibType, J::AbstractPetscMat, coloring::MatFDColoring, x1::AbstractPetscVec, sctx::Ptr{Cvoid}) 
Given a matrix for which a `MatFDColoring` context
has been created, computes the Jacobian for a function via finite differences.

Collective

Input Parameters:
- `J`        - matrix to store Jacobian entries into
- `coloring` - coloring context created with `MatFDColoringCreate()`
- `x1`       - location at which Jacobian is to be computed
- `sctx`     - context required by function, if this is being used with the `SNES` solver then it is `SNES` object, otherwise it is `NULL`

Options Database Keys:
- `-mat_fd_type`                       - "wp" or "ds"  (see `MATMFFD_WP` or `MATMFFD_DS`)
- `-mat_fd_coloring_view`              - Activates basic viewing or coloring
- `-mat_fd_coloring_view draw`         - Activates drawing of coloring
- `-mat_fd_coloring_view ::ascii_info` - Activates viewing of coloring info

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringDestroy()`, `MatFDColoringView()`, `MatFDColoringSetFunction()`, `MatFDColoringSetValues()`

# External Links
$(_doc_external("MatFD/MatFDColoringApply"))
"""
function MatFDColoringApply(petsclib::PetscLibType, J::AbstractPetscMat, coloring::MatFDColoring, x1::AbstractPetscVec, sctx::Ptr{Cvoid})
    throw(MethodError(MatFDColoringApply, (petsclib, J, coloring, x1, sctx)))
end

@for_petsc function MatFDColoringApply(petsclib::$UnionPetscLib, J::AbstractPetscMat, coloring::MatFDColoring, x1::AbstractPetscVec, sctx::Ptr{Cvoid} )
	J.ptr == C_NULL && throw_null_handle(J, "MatFDColoringApply", "J")
	x1.ptr == C_NULL && throw_null_handle(x1, "MatFDColoringApply", "x1")

    @chk ccall(
               (:MatFDColoringApply, $petsc_library),
               PetscErrorCode,
               (CMat, MatFDColoring, CVec, Ptr{Cvoid}),
               J, coloring, x1, sctx,
              )


	return nothing
end 

"""
	color::MatFDColoring = MatFDColoringCreate(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring) 
Creates a matrix coloring context for finite difference
computation of Jacobians.

Collective

Input Parameters:
- `mat`        - the matrix containing the nonzero structure of the Jacobian
- `iscoloring` - the coloring of the matrix; usually obtained with `MatColoringCreate()` or `DMCreateColoring()`

Output Parameter:
- `color` - the new coloring context

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringDestroy()`, `SNESComputeJacobianDefaultColor()`, `ISColoringCreate()`,
`MatFDColoringSetFunction()`, `MatFDColoringSetFromOptions()`, `MatFDColoringApply()`,
`MatFDColoringView()`, `MatFDColoringSetParameters()`, `MatColoringCreate()`, `DMCreateColoring()`, `MatFDColoringSetValues()`

# External Links
$(_doc_external("MatFD/MatFDColoringCreate"))
"""
function MatFDColoringCreate(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring)
    throw(MethodError(MatFDColoringCreate, (petsclib, mat, iscoloring)))
end

@for_petsc function MatFDColoringCreate(petsclib::$UnionPetscLib, mat::AbstractPetscMat, iscoloring::ISColoring )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatFDColoringCreate", "mat")
	color_ = Ref{MatFDColoring}()

    @chk ccall(
               (:MatFDColoringCreate, $petsc_library),
               PetscErrorCode,
               (CMat, ISColoring, Ptr{MatFDColoring}),
               mat, iscoloring, color_,
              )

	color = color_[]

	return color
end 

"""
	MatFDColoringDestroy(petsclib::PetscLibType, c::Union{MatFDColoring, Ref{MatFDColoring}}) 
Destroys a matrix coloring context that was created
via `MatFDColoringCreate()`.

Collective

Input Parameter:
- `c` - coloring context

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`

# External Links
$(_doc_external("MatFD/MatFDColoringDestroy"))
"""
function MatFDColoringDestroy(petsclib::PetscLibType, c::Union{MatFDColoring, Ref{MatFDColoring}})
    throw(MethodError(MatFDColoringDestroy, (petsclib, c)))
end

@for_petsc function MatFDColoringDestroy(petsclib::$UnionPetscLib, c::Union{MatFDColoring, Ref{MatFDColoring}} )
	c_ = c isa Base.RefValue ? c : Ref{MatFDColoring}(c)

    @chk ccall(
               (:MatFDColoringDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{MatFDColoring},),
               c_,
              )


	return nothing
end 

"""
	f::Ptr{Cvoid},fctx::Ptr{Cvoid} = MatFDColoringGetFunction(petsclib::PetscLibType, matfd::MatFDColoring) 
Gets the function to use for computing the Jacobian.

Not Collective

Input Parameter:
- `matfd` - the coloring context

Output Parameters:
- `f`    - the function, see `MatFDColoringFn` for the calling sequence
- `fctx` - the optional user-defined function context

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringSetFunction()`, `MatFDColoringSetFromOptions()`, `MatFDColoringFn`

# External Links
$(_doc_external("MatFD/MatFDColoringGetFunction"))
"""
function MatFDColoringGetFunction(petsclib::PetscLibType, matfd::MatFDColoring)
    throw(MethodError(MatFDColoringGetFunction, (petsclib, matfd)))
end

@for_petsc function MatFDColoringGetFunction(petsclib::$UnionPetscLib, matfd::MatFDColoring )
	f_ = Ref{Ptr{Cvoid}}()
	fctx_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:MatFDColoringGetFunction, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cvoid}}),
               matfd, f_, fctx_,
              )

	f = f_[]
	fctx = fctx_[]

	return f,fctx
end 

"""
	n::PetscInt,cols::Vector{PetscInt} = MatFDColoringGetPerturbedColumns(petsclib::PetscLibType, coloring::MatFDColoring) 
Returns the indices of the columns that
that are currently being perturbed.

Not Collective

Input Parameter:
- `coloring` - coloring context created with `MatFDColoringCreate()`

Output Parameters:
- `n`    - the number of local columns being perturbed
- `cols` - the column indices, in global numbering

Level: advanced

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringDestroy()`, `MatFDColoringView()`, `MatFDColoringApply()`

# External Links
$(_doc_external("MatFD/MatFDColoringGetPerturbedColumns"))
"""
function MatFDColoringGetPerturbedColumns(petsclib::PetscLibType, coloring::MatFDColoring)
    throw(MethodError(MatFDColoringGetPerturbedColumns, (petsclib, coloring)))
end

@for_petsc function MatFDColoringGetPerturbedColumns(petsclib::$UnionPetscLib, coloring::MatFDColoring )
	n_ = Ref{$PetscInt}()
	cols_ = Ref{Ptr{$PetscInt}}()

    @chk ccall(
               (:MatFDColoringGetPerturbedColumns, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, Ptr{$PetscInt}, Ptr{Ptr{$PetscInt}}),
               coloring, n_, cols_,
              )

	n = n_[]
	cols = cols_[] == C_NULL ? $PetscInt[] : unsafe_wrap(Array, cols_[], n; own = false)

	return n,cols
end 

"""
	MatFDColoringSetBlockSize(petsclib::PetscLibType, matfd::MatFDColoring, brows::PetscInt, bcols::PetscInt) 
Sets block size for efficient inserting entries of Jacobian matrix.

Logically Collective

Input Parameters:
- `matfd` - the coloring context
- `brows` - number of rows in the block
- `bcols` - number of columns in the block

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringSetFromOptions()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetBlockSize"))
"""
function MatFDColoringSetBlockSize(petsclib::PetscLibType, matfd::MatFDColoring, brows::Integer, bcols::Integer)
    throw(MethodError(MatFDColoringSetBlockSize, (petsclib, matfd, brows, bcols)))
end

@for_petsc function MatFDColoringSetBlockSize(petsclib::$UnionPetscLib, matfd::MatFDColoring, brows::$PetscInt, bcols::$PetscInt )

    @chk ccall(
               (:MatFDColoringSetBlockSize, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, $PetscInt, $PetscInt),
               matfd, brows, bcols,
              )


	return nothing
end 

"""
	MatFDColoringSetF(petsclib::PetscLibType, fd::MatFDColoring, F::AbstractPetscVec) 
Cache the current function value used by the finite-difference coloring context to
avoid recomputing `F(x)` during a Jacobian evaluation.

Logically Collective

Input Parameters:
- `fd` - the `MatFDColoring` context
- `F`  - the current function value `F(x)`, or `NULL` to invalidate any cached value

Level: advanced

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringApply()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetF"))
"""
function MatFDColoringSetF(petsclib::PetscLibType, fd::MatFDColoring, F::AbstractPetscVec)
    throw(MethodError(MatFDColoringSetF, (petsclib, fd, F)))
end

@for_petsc function MatFDColoringSetF(petsclib::$UnionPetscLib, fd::MatFDColoring, F::AbstractPetscVec )

    @chk ccall(
               (:MatFDColoringSetF, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, CVec),
               fd, F,
              )


	return nothing
end 

"""
	MatFDColoringSetFromOptions(petsclib::PetscLibType, matfd::MatFDColoring) 
Sets coloring finite difference parameters from
the options database.

Collective

The Jacobian, F'(u), is estimated with the differencing approximation
``
F'(u)_{:,i} = [F(u+h*dx_{i}) - F(u)]/h where
h = error_rel*u[i]                 if  abs(u[i]) > umin
= +/- error_rel*umin             otherwise, with +/- determined by the sign of u[i]
dx_{i} = (0, ... 1, .... 0)
``

Input Parameter:
- `matfd` - the coloring context

Options Database Keys:
- `-mat_fd_coloring_err err`           - Sets err (square root of relative error in the function)
- `-mat_fd_coloring_umin umin`         - Sets umin, the minimum allowable u-value magnitude
- `-mat_fd_type (wp|ds)`               - See `MATMFFD_WP` and `MATMFFD_DS`
- `-mat_fd_coloring_view`              - Activates basic viewing
- `-mat_fd_coloring_view ::ascii_info` - Activates viewing info
- `-mat_fd_coloring_view draw`         - Activates drawing

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringView()`, `MatFDColoringSetParameters()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetFromOptions"))
"""
function MatFDColoringSetFromOptions(petsclib::PetscLibType, matfd::MatFDColoring)
    throw(MethodError(MatFDColoringSetFromOptions, (petsclib, matfd)))
end

@for_petsc function MatFDColoringSetFromOptions(petsclib::$UnionPetscLib, matfd::MatFDColoring )

    @chk ccall(
               (:MatFDColoringSetFromOptions, $petsc_library),
               PetscErrorCode,
               (MatFDColoring,),
               matfd,
              )


	return nothing
end 

"""
	MatFDColoringSetFunction(petsclib::PetscLibType, matfd::MatFDColoring, f::Ptr{Cvoid}, fctx::Ptr{Cvoid}) 
Sets the function to use for computing the Jacobian.

Logically Collective

Input Parameters:
- `matfd` - the coloring context
- `f`     - the function, see `MatFDColoringFn` for the calling sequence
- `fctx`  - the optional user-defined function context

Level: advanced

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringGetFunction()`, `MatFDColoringSetFromOptions()`, `MatFDColoringFn`

# External Links
$(_doc_external("MatFD/MatFDColoringSetFunction"))
"""
function MatFDColoringSetFunction(petsclib::PetscLibType, matfd::MatFDColoring, f::Ptr{Cvoid}, fctx::Ptr{Cvoid})
    throw(MethodError(MatFDColoringSetFunction, (petsclib, matfd, f, fctx)))
end

@for_petsc function MatFDColoringSetFunction(petsclib::$UnionPetscLib, matfd::MatFDColoring, f::Ptr{Cvoid}, fctx::Ptr{Cvoid} )

    @chk ccall(
               (:MatFDColoringSetFunction, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, Ptr{Cvoid}, Ptr{Cvoid}),
               matfd, f, fctx,
              )


	return nothing
end 

"""
	MatFDColoringSetParameters(petsclib::PetscLibType, matfd::MatFDColoring, error::PetscReal, umin::PetscReal) 
Sets the parameters for the approximation of
a sparse Jacobian matrix using finite differences and matrix coloring

Logically Collective

Input Parameters:
- `matfd` - the coloring context
- `error` - relative error
- `umin`  - minimum allowable u-value magnitude

Level: advanced

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringSetFromOptions()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetParameters"))
"""
function MatFDColoringSetParameters(petsclib::PetscLibType, matfd::MatFDColoring, error::Real, umin::Real)
    throw(MethodError(MatFDColoringSetParameters, (petsclib, matfd, error, umin)))
end

@for_petsc function MatFDColoringSetParameters(petsclib::$UnionPetscLib, matfd::MatFDColoring, error::$PetscReal, umin::$PetscReal )

    @chk ccall(
               (:MatFDColoringSetParameters, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, $PetscReal, $PetscReal),
               matfd, error, umin,
              )


	return nothing
end 

"""
	MatFDColoringSetType(petsclib::PetscLibType, matfd::MatFDColoring, type::String) 
Sets the approach for computing the finite difference parameter

Collective

Input Parameters:
- `matfd` - the coloring context
- `type`  - either `MATMFFD_WP` or `MATMFFD_DS`

Options Database Key:
- `-mat_fd_type` - "wp" or "ds"

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringView()`, `MatFDColoringSetParameters()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetType"))
"""
function MatFDColoringSetType(petsclib::PetscLibType, matfd::MatFDColoring, type::String)
    throw(MethodError(MatFDColoringSetType, (petsclib, matfd, type)))
end

@for_petsc function MatFDColoringSetType(petsclib::$UnionPetscLib, matfd::MatFDColoring, type::String )

    @chk ccall(
               (:MatFDColoringSetType, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, MatMFFDType),
               matfd, type,
              )


	return nothing
end 

"""
	MatFDColoringSetUp(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring, color::MatFDColoring) 
Sets up the internal data structures of matrix coloring context for the later use.

Collective

Input Parameters:
- `mat`        - the matrix containing the nonzero structure of the Jacobian
- `iscoloring` - the coloring of the matrix; usually obtained with `MatGetColoring()` or `DMCreateColoring()`
- `color`      - the matrix coloring context

Level: beginner

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`, `MatFDColoringDestroy()`

# External Links
$(_doc_external("MatFD/MatFDColoringSetUp"))
"""
function MatFDColoringSetUp(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring, color::MatFDColoring)
    throw(MethodError(MatFDColoringSetUp, (petsclib, mat, iscoloring, color)))
end

@for_petsc function MatFDColoringSetUp(petsclib::$UnionPetscLib, mat::AbstractPetscMat, iscoloring::ISColoring, color::MatFDColoring )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatFDColoringSetUp", "mat")

    @chk ccall(
               (:MatFDColoringSetUp, $petsc_library),
               PetscErrorCode,
               (CMat, ISColoring, MatFDColoring),
               mat, iscoloring, color,
              )


	return nothing
end 

"""
	MatFDColoringSetValues(petsclib::PetscLibType, J::AbstractPetscMat, coloring::MatFDColoring, y::Vector{PetscScalar}) 
takes a matrix in compressed color format and enters the matrix into a PETSc `Mat`

Collective

Input Parameters:
- `J`        - the sparse matrix
- `coloring` - created with `MatFDColoringCreate()` and a local coloring
- `y`        - column major storage of matrix values with one color of values per column, the number of rows of `y` should match
the number of local rows of `J` and the number of columns is the number of colors.

Level: intermediate

See also: `Mat`, `MatFDColoringCreate()`, `ISColoring`, `ISColoringCreate()`, `ISColoringSetType()`, `IS_COLORING_LOCAL`, `MatFDColoringSetBlockSize()`

# External Links
$(_doc_external("Mat/MatFDColoringSetValues"))
"""
function MatFDColoringSetValues(petsclib::PetscLibType, J::AbstractPetscMat, coloring::MatFDColoring, y::AbstractVector{<:Number})
    throw(MethodError(MatFDColoringSetValues, (petsclib, J, coloring, y)))
end

@for_petsc function MatFDColoringSetValues(petsclib::$UnionPetscLib, J::AbstractPetscMat, coloring::MatFDColoring, y::Vector{$PetscScalar} )
	J.ptr == C_NULL && throw_null_handle(J, "MatFDColoringSetValues", "J")

    @chk ccall(
               (:MatFDColoringSetValues, $petsc_library),
               PetscErrorCode,
               (CMat, MatFDColoring, Ptr{$PetscScalar}),
               J, coloring, y,
              )


	return nothing
end 

"""
	MatFDColoringUseDM(petsclib::PetscLibType, coloring::AbstractPetscMat, fdcoloring::MatFDColoring) 
allows a `MatFDColoring` object to use the `DM` associated with the matrix to compute a `IS_COLORING_LOCAL` coloring

Input Parameters:
- `coloring`   - The matrix to get the `DM` from
- `fdcoloring` - the `MatFDColoring` object

Level: advanced

See also: `DM`, `MatFDColoring`, `MatFDColoringCreate()`, `ISColoringType`

# External Links
$(_doc_external("DM/MatFDColoringUseDM"))
"""
function MatFDColoringUseDM(petsclib::PetscLibType, coloring::AbstractPetscMat, fdcoloring::MatFDColoring)
    throw(MethodError(MatFDColoringUseDM, (petsclib, coloring, fdcoloring)))
end

@for_petsc function MatFDColoringUseDM(petsclib::$UnionPetscLib, coloring::AbstractPetscMat, fdcoloring::MatFDColoring )

    @chk ccall(
               (:MatFDColoringUseDM, $petsc_library),
               PetscErrorCode,
               (CMat, MatFDColoring),
               coloring, fdcoloring,
              )


	return nothing
end 

"""
	MatFDColoringView(petsclib::PetscLibType, c::MatFDColoring, viewer::PetscViewer) 
Views a finite difference coloring context.

Collective

Input Parameters:
- `c`      - the coloring context
- `viewer` - visualization context

Level: intermediate

See also: `Mat`, `MatFDColoring`, `MatFDColoringCreate()`

# External Links
$(_doc_external("MatFD/MatFDColoringView"))
"""
function MatFDColoringView(petsclib::PetscLibType, c::MatFDColoring, viewer::PetscViewer)
    throw(MethodError(MatFDColoringView, (petsclib, c, viewer)))
end

@for_petsc function MatFDColoringView(petsclib::$UnionPetscLib, c::MatFDColoring, viewer::PetscViewer )

    @chk ccall(
               (:MatFDColoringView, $petsc_library),
               PetscErrorCode,
               (MatFDColoring, PetscViewer),
               c, viewer,
              )


	return nothing
end 

"""
	h::PetscScalar = MatMFFDCheckPositivity(petsclib::PetscLibType, dummy::Ptr{Cvoid}, U::AbstractPetscVec, a::AbstractPetscVec) 
Checks that all entries in U + h*a  are positive or
zero, decreases `h` until this is satisfied for a `MATMFFD` matrix

Logically Collective

Input Parameters:
- `dummy` - context variable (unused)
- `U`     - base vector that is added to
- `a`     - vector that is added
- `h`     - scaling factor on `a`, may be changed on output

Options Database Keys:
- `-mat_mffd_check_positivity (true|false)` - Ensure that U + h*a is nonnegative

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDSetCheckh()`

# External Links
$(_doc_external("Mat/MatMFFDCheckPositivity"))
"""
function MatMFFDCheckPositivity(petsclib::PetscLibType, dummy::Ptr{Cvoid}, U::AbstractPetscVec, a::AbstractPetscVec)
    throw(MethodError(MatMFFDCheckPositivity, (petsclib, dummy, U, a)))
end

@for_petsc function MatMFFDCheckPositivity(petsclib::$UnionPetscLib, dummy::Ptr{Cvoid}, U::AbstractPetscVec, a::AbstractPetscVec )
	U.ptr == C_NULL && throw_null_handle(U, "MatMFFDCheckPositivity", "U")
	a.ptr == C_NULL && throw_null_handle(a, "MatMFFDCheckPositivity", "a")
	h_ = Ref{$PetscScalar}()

    @chk ccall(
               (:MatMFFDCheckPositivity, $petsc_library),
               PetscErrorCode,
               (Ptr{Cvoid}, CVec, CVec, Ptr{$PetscScalar}),
               dummy, U, a, h_,
              )

	h = h_[]

	return h
end 

"""
	MatMFFDComputeJacobian(petsclib::PetscLibType, snes::AbstractSNES, x::AbstractPetscVec, jac::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid}) 
Tells the matrix-free Jacobian object the new location at which
Jacobian matrix-vector products will be computed at, i.e. J(x) * a. The x is obtained
from the `SNES` object (using `SNESGetSolution()`).

Collective

Input Parameters:
- `snes`  - the nonlinear solver context
- `x`     - the point at which the Jacobian-vector products will be performed
- `jac`   - the matrix-free Jacobian object of `MatType` `MATMFFD`, likely obtained with `MatCreateSNESMF()`
- `B`     - either the same as `jac` or another matrix type (ignored)
- `dummy` - the application context (ignored)

Options Database Key:
- `-snes_mf` - use the matrix created with `MatSNESMFCreate()` to setup the Jacobian for each new solution in the Newton process

Level: developer

See also: `MatMFFDGetH()`, `MatCreateSNESMF()`, `MatMFFDSetBase()`, `MatCreateMFFD()`, `MATMFFD`,
`MatMFFDSetHHistory()`, `MatMFFDSetFunctionError()`, `SNESSetJacobian()`

# External Links
$(_doc_external("SNES/MatMFFDComputeJacobian"))
"""
function MatMFFDComputeJacobian(petsclib::PetscLibType, snes::AbstractSNES, x::AbstractPetscVec, jac::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid})
    throw(MethodError(MatMFFDComputeJacobian, (petsclib, snes, x, jac, B, dummy)))
end

@for_petsc function MatMFFDComputeJacobian(petsclib::$UnionPetscLib, snes::AbstractSNES, x::AbstractPetscVec, jac::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid} )
	jac.ptr == C_NULL && throw_null_handle(jac, "MatMFFDComputeJacobian", "jac")

    @chk ccall(
               (:MatMFFDComputeJacobian, $petsc_library),
               PetscErrorCode,
               (CSNES, CVec, CMat, CMat, Ptr{Cvoid}),
               snes, x, jac, B, dummy,
              )


	return nothing
end 

"""
	MatMFFDDSSetUmin(petsclib::PetscLibType, A::AbstractPetscMat, umin::PetscReal) 
Sets the "umin" parameter used by the
PETSc routine for computing the differencing parameter, h, which is used
for matrix-free Jacobian-vector products for a `MATMFFD` matrix.

Input Parameters:
- `A`    - the `MATMFFD` matrix
- `umin` - the parameter

Level: advanced

See also: `MATMFFD`, `MatMFFDSetFunctionError()`, `MatCreateSNESMF()`

# External Links
$(_doc_external("Mat/MatMFFDDSSetUmin"))
"""
function MatMFFDDSSetUmin(petsclib::PetscLibType, A::AbstractPetscMat, umin::Real)
    throw(MethodError(MatMFFDDSSetUmin, (petsclib, A, umin)))
end

@for_petsc function MatMFFDDSSetUmin(petsclib::$UnionPetscLib, A::AbstractPetscMat, umin::$PetscReal )
	A.ptr == C_NULL && throw_null_handle(A, "MatMFFDDSSetUmin", "A")

    @chk ccall(
               (:MatMFFDDSSetUmin, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscReal),
               A, umin,
              )


	return nothing
end 

"""
	MatMFFDFinalizePackage(petsclib::PetscLibType) 
This function destroys everything in the MATMFFD` package. It is
called from `PetscFinalize()`.

Level: developer

See also: `Mat`, `MATMFFD`, `PetscFinalize()`, `MatCreateMFFD()`, `MatCreateSNESMF()`

# External Links
$(_doc_external("Mat/MatMFFDFinalizePackage"))
"""
function MatMFFDFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(MatMFFDFinalizePackage, (petsclib, )))
end

@for_petsc function MatMFFDFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:MatMFFDFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	h::PetscScalar = MatMFFDGetH(petsclib::PetscLibType, mat::AbstractPetscMat) 
Gets the last value that was used as the differencing for a `MATMFFD` matrix
parameter.

Not Collective

Input Parameters:
- `mat` - the `MATMFFD` matrix

Output Parameter:
- `h` - the differencing step size

Level: advanced

See also: `Mat`, `MATMFFD`, `MatCreateSNESMF()`, `MatMFFDSetHHistory()`, `MatCreateMFFD()`, `MatMFFDResetHHistory()`

# External Links
$(_doc_external("Mat/MatMFFDGetH"))
"""
function MatMFFDGetH(petsclib::PetscLibType, mat::AbstractPetscMat)
    throw(MethodError(MatMFFDGetH, (petsclib, mat)))
end

@for_petsc function MatMFFDGetH(petsclib::$UnionPetscLib, mat::AbstractPetscMat )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDGetH", "mat")
	h_ = Ref{$PetscScalar}()

    @chk ccall(
               (:MatMFFDGetH, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{$PetscScalar}),
               mat, h_,
              )

	h = h_[]

	return h
end 

"""
	MatMFFDInitializePackage(petsclib::PetscLibType) 
This function initializes everything in the MATMFFD` package. It is called
from `MatInitializePackage()`.

Level: developer

See also: `Mat`, `MATMFFD`, `PetscInitialize()`

# External Links
$(_doc_external("Mat/MatMFFDInitializePackage"))
"""
function MatMFFDInitializePackage(petsclib::PetscLibType)
    throw(MethodError(MatMFFDInitializePackage, (petsclib, )))
end

@for_petsc function MatMFFDInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:MatMFFDInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	MatMFFDRegister(petsclib::PetscLibType, sname::String, fnc::external) 
Adds a method to the `MATMFFD` registry.

Not Collective, No Fortran Support

Input Parameters:
- `sname`    - name of a new user-defined compute-h module
- `function` - routine to create method context

Level: developer

See also: `Mat`, `MATMFFD`, `MatMFFDRegisterAll()`, `MatMFFDRegisterDestroy()`

# External Links
$(_doc_external("Mat/MatMFFDRegister"))
"""
function MatMFFDRegister(petsclib::PetscLibType, sname::String, fnc::external)
    throw(MethodError(MatMFFDRegister, (petsclib, sname, fnc)))
end

@for_petsc function MatMFFDRegister(petsclib::$UnionPetscLib, sname::String, fnc::external )

    @chk ccall(
               (:MatMFFDRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, fnc,
              )


	return nothing
end 

"""
	MatMFFDResetHHistory(petsclib::PetscLibType, J::AbstractPetscMat) 
Resets the counter to zero to begin
collecting a new set of differencing histories for the `MATMFFD` matrix

Logically Collective

Input Parameter:
- `J` - the matrix-free matrix context

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDGetH()`, `MatCreateSNESMF()`,
`MatMFFDSetHHistory()`, `MatMFFDSetFunctionError()`

# External Links
$(_doc_external("Mat/MatMFFDResetHHistory"))
"""
function MatMFFDResetHHistory(petsclib::PetscLibType, J::AbstractPetscMat)
    throw(MethodError(MatMFFDResetHHistory, (petsclib, J)))
end

@for_petsc function MatMFFDResetHHistory(petsclib::$UnionPetscLib, J::AbstractPetscMat )
	J.ptr == C_NULL && throw_null_handle(J, "MatMFFDResetHHistory", "J")

    @chk ccall(
               (:MatMFFDResetHHistory, $petsc_library),
               PetscErrorCode,
               (CMat,),
               J,
              )


	return nothing
end 

"""
	MatMFFDSetBase(petsclib::PetscLibType, J::AbstractPetscMat, U::AbstractPetscVec, F::AbstractPetscVec) 
Sets the vector `U` at which matrix vector products of the
Jacobian are computed for the `MATMFFD` matrix

Logically Collective

Input Parameters:
- `J` - the `MATMFFD` matrix
- `U` - the vector
- `F` - (optional) vector that contains F(u) if it has been already computed

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMult()`

# External Links
$(_doc_external("Mat/MatMFFDSetBase"))
"""
function MatMFFDSetBase(petsclib::PetscLibType, J::AbstractPetscMat, U::AbstractPetscVec, F::AbstractPetscVec)
    throw(MethodError(MatMFFDSetBase, (petsclib, J, U, F)))
end

@for_petsc function MatMFFDSetBase(petsclib::$UnionPetscLib, J::AbstractPetscMat, U::AbstractPetscVec, F::AbstractPetscVec )
	J.ptr == C_NULL && throw_null_handle(J, "MatMFFDSetBase", "J")
	U.ptr == C_NULL && throw_null_handle(U, "MatMFFDSetBase", "U")

    @chk ccall(
               (:MatMFFDSetBase, $petsc_library),
               PetscErrorCode,
               (CMat, CVec, CVec),
               J, U, F,
              )


	return nothing
end 

"""
	MatMFFDSetCheckh(petsclib::PetscLibType, J::AbstractPetscMat, fun::Ptr{Cvoid}, ctx::Ptr{Cvoid}) 
Sets a function that checks the computed `h` and adjusts
it to satisfy some criteria for the `MATMFFD` matrix

Logically Collective

Input Parameters:
- `J`   - the `MATMFFD` matrix
- `fun` - the function that checks `h`, see `MatMFFDCheckhFn`
- `ctx` - any context needed by the function

Options Database Keys:
- `-mat_mffd_check_positivity (true|false)` - Ensure that U + h*a  is non-negative

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDCheckhFn`, `MatMFFDCheckPositivity()`

# External Links
$(_doc_external("Mat/MatMFFDSetCheckh"))
"""
function MatMFFDSetCheckh(petsclib::PetscLibType, J::AbstractPetscMat, fun::Ptr{Cvoid}, ctx::Ptr{Cvoid})
    throw(MethodError(MatMFFDSetCheckh, (petsclib, J, fun, ctx)))
end

@for_petsc function MatMFFDSetCheckh(petsclib::$UnionPetscLib, J::AbstractPetscMat, fun::Ptr{Cvoid}, ctx::Ptr{Cvoid} )
	J.ptr == C_NULL && throw_null_handle(J, "MatMFFDSetCheckh", "J")

    @chk ccall(
               (:MatMFFDSetCheckh, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{Cvoid}, Ptr{Cvoid}),
               J, fun, ctx,
              )


	return nothing
end 

"""
	MatMFFDSetFunction(petsclib::PetscLibType, mat::AbstractPetscMat, func::Ptr{Cvoid}, funcctx::Ptr{Cvoid}) 
Sets the function used in applying the matrix-free `MATMFFD` matrix.

Logically Collective

Input Parameters:
- `mat`     - the matrix-free matrix `MATMFFD` created via `MatCreateSNESMF()` or `MatCreateMFFD()`
- `func`    - the function to use
- `funcctx` - optional function context passed to function

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDFn`, `MatCreateSNESMF()`, `MatMFFDGetH()`, `MatCreateMFFD()`,
`MatMFFDSetHHistory()`, `MatMFFDResetHHistory()`, `SNESSetFunction()`

# External Links
$(_doc_external("Mat/MatMFFDSetFunction"))
"""
function MatMFFDSetFunction(petsclib::PetscLibType, mat::AbstractPetscMat, func::Ptr{Cvoid}, funcctx::Ptr{Cvoid})
    throw(MethodError(MatMFFDSetFunction, (petsclib, mat, func, funcctx)))
end

@for_petsc function MatMFFDSetFunction(petsclib::$UnionPetscLib, mat::AbstractPetscMat, func::Ptr{Cvoid}, funcctx::Ptr{Cvoid} )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetFunction", "mat")

    @chk ccall(
               (:MatMFFDSetFunction, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{Cvoid}, Ptr{Cvoid}),
               mat, func, funcctx,
              )


	return nothing
end 

"""
	MatMFFDSetFunctionError(petsclib::PetscLibType, mat::AbstractPetscMat, error::PetscReal) 
Sets the error_rel for the approximation of matrix-vector products using finite differences with the `MATMFFD` matrix

Logically Collective

Input Parameters:
- `mat`   - the `MATMFFD` matrix-free matrix
- `error` - relative error (should be set to the square root of the relative error in the function evaluations)

Options Database Key:
- `-mat_mffd_err error_rel` - Sets error_rel

Level: advanced

See also: `Mat`, `MATMFFD`, `MatCreateSNESMF()`, `MatMFFDGetH()`, `MatCreateMFFD()`,
`MatMFFDSetHHistory()`, `MatMFFDResetHHistory()`

# External Links
$(_doc_external("Mat/MatMFFDSetFunctionError"))
"""
function MatMFFDSetFunctionError(petsclib::PetscLibType, mat::AbstractPetscMat, error::Real)
    throw(MethodError(MatMFFDSetFunctionError, (petsclib, mat, error)))
end

@for_petsc function MatMFFDSetFunctionError(petsclib::$UnionPetscLib, mat::AbstractPetscMat, error::$PetscReal )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetFunctionError", "mat")

    @chk ccall(
               (:MatMFFDSetFunctionError, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscReal),
               mat, error,
              )


	return nothing
end 

"""
	MatMFFDSetFunctioni(petsclib::PetscLibType, mat::AbstractPetscMat, funci::Ptr{Cvoid}) 
Sets the function for computing a single component for a `MATMFFD` matrix

Logically Collective

Input Parameters:
- `mat`   - the matrix-free matrix `MATMFFD`
- `funci` - the function to use

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDiFn`, `MatCreateSNESMF()`, `MatMFFDGetH()`, `MatMFFDSetHHistory()`, `MatMFFDResetHHistory()`,
`SNESSetFunction()`, `MatGetDiagonal()`

# External Links
$(_doc_external("Mat/MatMFFDSetFunctioni"))
"""
function MatMFFDSetFunctioni(petsclib::PetscLibType, mat::AbstractPetscMat, funci::Ptr{Cvoid})
    throw(MethodError(MatMFFDSetFunctioni, (petsclib, mat, funci)))
end

@for_petsc function MatMFFDSetFunctioni(petsclib::$UnionPetscLib, mat::AbstractPetscMat, funci::Ptr{Cvoid} )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetFunctioni", "mat")

    @chk ccall(
               (:MatMFFDSetFunctioni, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{Cvoid}),
               mat, funci,
              )


	return nothing
end 

"""
	MatMFFDSetFunctioniBase(petsclib::PetscLibType, mat::AbstractPetscMat, func::Ptr{Cvoid}) 
Sets the function to compute the base vector for a single component function evaluation for a `MATMFFD` matrix

Logically Collective

Input Parameters:
- `mat`  - the `MATMFFD` matrix-free matrix
- `func` - the function to use

Level: advanced

See also: `Mat`, `MATMFFD`, `MatCreateSNESMF()`, `MatMFFDGetH()`, `MatCreateMFFD()`,
`MatMFFDSetHHistory()`, `MatMFFDResetHHistory()`, `SNESSetFunction()`, `MatGetDiagonal()`

# External Links
$(_doc_external("Mat/MatMFFDSetFunctioniBase"))
"""
function MatMFFDSetFunctioniBase(petsclib::PetscLibType, mat::AbstractPetscMat, func::Ptr{Cvoid})
    throw(MethodError(MatMFFDSetFunctioniBase, (petsclib, mat, func)))
end

@for_petsc function MatMFFDSetFunctioniBase(petsclib::$UnionPetscLib, mat::AbstractPetscMat, func::Ptr{Cvoid} )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetFunctioniBase", "mat")

    @chk ccall(
               (:MatMFFDSetFunctioniBase, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{Cvoid}),
               mat, func,
              )


	return nothing
end 

"""
	MatMFFDSetHHistory(petsclib::PetscLibType, J::AbstractPetscMat, history::Vector{PetscScalar}, nhistory::PetscInt) 
Sets an array to collect a history of the
differencing values (h) computed for the matrix-free product `MATMFFD` matrix

Logically Collective

Input Parameters:
- `J`        - the `MATMFFD` matrix-free matrix
- `history`  - space to hold the history
- `nhistory` - number of entries in history, if more entries are generated than
nhistory, then the later ones are discarded

Level: advanced

See also: `Mat`, `MATMFFD`, `MatMFFDGetH()`, `MatCreateSNESMF()`,
`MatMFFDResetHHistory()`, `MatMFFDSetFunctionError()`

# External Links
$(_doc_external("Mat/MatMFFDSetHHistory"))
"""
function MatMFFDSetHHistory(petsclib::PetscLibType, J::AbstractPetscMat, history::AbstractVector{<:Number}, nhistory::Integer)
    throw(MethodError(MatMFFDSetHHistory, (petsclib, J, history, nhistory)))
end

@for_petsc function MatMFFDSetHHistory(petsclib::$UnionPetscLib, J::AbstractPetscMat, history::Vector{$PetscScalar}, nhistory::$PetscInt )
	J.ptr == C_NULL && throw_null_handle(J, "MatMFFDSetHHistory", "J")

    @chk ccall(
               (:MatMFFDSetHHistory, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{$PetscScalar}, $PetscInt),
               J, history, nhistory,
              )


	return nothing
end 

"""
	MatMFFDSetOptionsPrefix(petsclib::PetscLibType, mat::AbstractPetscMat, prefix::String) 
Sets the prefix used for searching for all
MATMFFD` options in the database.

Collective

Input Parameters:
- `mat`    - the `MATMFFD` context
- `prefix` - the prefix to prepend to all option names

See also: `Mat`, `MATMFFD`, `MatSetFromOptions()`, `MatCreateSNESMF()`, `MatCreateMFFD()`

# External Links
$(_doc_external("Mat/MatMFFDSetOptionsPrefix"))
"""
function MatMFFDSetOptionsPrefix(petsclib::PetscLibType, mat::AbstractPetscMat, prefix::String)
    throw(MethodError(MatMFFDSetOptionsPrefix, (petsclib, mat, prefix)))
end

@for_petsc function MatMFFDSetOptionsPrefix(petsclib::$UnionPetscLib, mat::AbstractPetscMat, prefix::String )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetOptionsPrefix", "mat")

    @chk ccall(
               (:MatMFFDSetOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CMat, Ptr{Cchar}),
               mat, prefix,
              )


	return nothing
end 

"""
	MatMFFDSetPeriod(petsclib::PetscLibType, mat::AbstractPetscMat, period::PetscInt) 
Sets how often the step-size `h` is recomputed for a `MATMFFD` matrix, by default it is every time

Logically Collective

Input Parameters:
- `mat`    - the `MATMFFD` matrix-free matrix
- `period` - 1 for every time, 2 for every second etc

Options Database Key:
- `-mat_mffd_period period` - Sets how often `h` is recomputed

Level: advanced

See also: `Mat`, `MATMFFD`, `MatCreateSNESMF()`, `MatMFFDGetH()`,
`MatMFFDSetHHistory()`, `MatMFFDResetHHistory()`

# External Links
$(_doc_external("Mat/MatMFFDSetPeriod"))
"""
function MatMFFDSetPeriod(petsclib::PetscLibType, mat::AbstractPetscMat, period::Integer)
    throw(MethodError(MatMFFDSetPeriod, (petsclib, mat, period)))
end

@for_petsc function MatMFFDSetPeriod(petsclib::$UnionPetscLib, mat::AbstractPetscMat, period::$PetscInt )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetPeriod", "mat")

    @chk ccall(
               (:MatMFFDSetPeriod, $petsc_library),
               PetscErrorCode,
               (CMat, $PetscInt),
               mat, period,
              )


	return nothing
end 

"""
	MatMFFDSetType(petsclib::PetscLibType, mat::AbstractPetscMat, ftype::String) 
Sets the method that is used to compute the
differencing parameter for finite difference matrix-free formulations.

Input Parameters:
- `mat`   - the "matrix-free" matrix created via `MatCreateSNESMF()`, or `MatCreateMFFD()`
or `MatSetType`(mat,`MATMFFD`);
- `ftype` - the type requested, either `MATMFFD_WP` or `MATMFFD_DS`

Level: advanced

See also: `Mat`, `MATMFFD`, `MATMFFD_WP`, `MATMFFD_DS`, `MatCreateSNESMF()`, `MatMFFDRegister()`, `MatMFFDSetFunction()`, `MatCreateMFFD()`

# External Links
$(_doc_external("Mat/MatMFFDSetType"))
"""
function MatMFFDSetType(petsclib::PetscLibType, mat::AbstractPetscMat, ftype::String)
    throw(MethodError(MatMFFDSetType, (petsclib, mat, ftype)))
end

@for_petsc function MatMFFDSetType(petsclib::$UnionPetscLib, mat::AbstractPetscMat, ftype::String )
	mat.ptr == C_NULL && throw_null_handle(mat, "MatMFFDSetType", "mat")

    @chk ccall(
               (:MatMFFDSetType, $petsc_library),
               PetscErrorCode,
               (CMat, MatMFFDType),
               mat, ftype,
              )


	return nothing
end 

"""
	MatMFFDWPSetComputeNormU(petsclib::PetscLibType, A::AbstractPetscMat, flag::PetscBool) 
Sets whether it computes the ||U|| used by the Walker-Pernice {cite}`pw98`
PETSc routine for computing h. With any Krylov solver this need only
be computed during the first iteration and kept for later.

Input Parameters:
- `A`    - the `MATMFFD` matrix
- `flag` - `PETSC_TRUE` causes it to compute ||U||, `PETSC_FALSE` uses the previous value

Options Database Key:
- `-mat_mffd_compute_normu (true|false)` - true by default, false can save calculations but you
must be sure that ||U|| has not changed in the mean time.

Level: advanced

See also: `MATMFFD_WP`, `MATMFFD`, `MatMFFDSetFunctionError()`, `MatCreateSNESMF()`

# External Links
$(_doc_external("Mat/MatMFFDWPSetComputeNormU"))
"""
function MatMFFDWPSetComputeNormU(petsclib::PetscLibType, A::AbstractPetscMat, flag::PetscBool)
    throw(MethodError(MatMFFDWPSetComputeNormU, (petsclib, A, flag)))
end

@for_petsc function MatMFFDWPSetComputeNormU(petsclib::$UnionPetscLib, A::AbstractPetscMat, flag::PetscBool )
	A.ptr == C_NULL && throw_null_handle(A, "MatMFFDWPSetComputeNormU", "A")

    @chk ccall(
               (:MatMFFDWPSetComputeNormU, $petsc_library),
               PetscErrorCode,
               (CMat, PetscBool),
               A, flag,
              )


	return nothing
end 

"""
	SP::MatNullSpace = MatNullSpaceCreate(petsclib::PetscLibType, comm::MPI_Comm, has_cnst::PetscBool, n::PetscInt, vecs::Vector{<:AbstractPetscVec}) 
Creates a `MatNullSpace` data structure used to project vectors out of null spaces.

Collective

Input Parameters:
- `comm`     - the MPI communicator associated with the object
- `has_cnst` - `PETSC_TRUE` if the null space contains the constant vector; otherwise `PETSC_FALSE`
- `n`        - number of vectors (excluding constant vector) in null space
- `vecs`     - the vectors that span the null space (excluding the constant vector);
these vectors must be orthonormal. These vectors are NOT copied, so do not change them
after this call. You should free the array that you pass in and destroy the vectors (this will reduce the reference count
for them by one).

Output Parameter:
- `SP` - the null space context

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceDestroy()`, `MatNullSpaceRemove()`, `MatSetNullSpace()`, `MatNullSpaceSetFunction()`

# External Links
$(_doc_external("Mat/MatNullSpaceCreate"))
"""
function MatNullSpaceCreate(petsclib::PetscLibType, comm::MPI_Comm, has_cnst::PetscBool, n::Integer, vecs::Vector{<:AbstractPetscVec})
    throw(MethodError(MatNullSpaceCreate, (petsclib, comm, has_cnst, n, vecs)))
end

@for_petsc function MatNullSpaceCreate(petsclib::$UnionPetscLib, comm::MPI_Comm, has_cnst::PetscBool, n::$PetscInt, vecs::Vector{<:AbstractPetscVec} )
	SP_ = Ref{CMatNullSpace}()

    @chk ccall(
               (:MatNullSpaceCreate, $petsc_library),
               PetscErrorCode,
               (MPI_Comm, PetscBool, $PetscInt, Ptr{CVec}, Ptr{CMatNullSpace}),
               comm, has_cnst, n, vecs, SP_,
              )

	SP = MatNullSpace(SP_[], petsclib)

	return SP
end 

"""
	sp::MatNullSpace = MatNullSpaceCreateRigidBody(petsclib::PetscLibType, coords::AbstractPetscVec) 
create rigid body modes from coordinates

Collective

Input Parameter:
- `coords` - block of coordinates of each node, must have block size set

Output Parameter:
- `sp` - the null space

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceCreate()`, `MatSetNearNullSpace()`, `MatSetNullSpace()`, `PCGAMG`

# External Links
$(_doc_external("Mat/MatNullSpaceCreateRigidBody"))
"""
function MatNullSpaceCreateRigidBody(petsclib::PetscLibType, coords::AbstractPetscVec)
    throw(MethodError(MatNullSpaceCreateRigidBody, (petsclib, coords)))
end

@for_petsc function MatNullSpaceCreateRigidBody(petsclib::$UnionPetscLib, coords::AbstractPetscVec )
	coords.ptr == C_NULL && throw_null_handle(coords, "MatNullSpaceCreateRigidBody", "coords")
	sp_ = Ref{CMatNullSpace}()

    @chk ccall(
               (:MatNullSpaceCreateRigidBody, $petsc_library),
               PetscErrorCode,
               (CVec, Ptr{CMatNullSpace}),
               coords, sp_,
              )

	sp = MatNullSpace(sp_[], petsclib)

	return sp
end 

"""
	MatNullSpaceDestroy(petsclib::PetscLibType, sp::AbstractMatNullSpace) 
Destroys a data structure used to project vectors out of null spaces.

Collective

Input Parameter:
- `sp` - the null space context to be destroyed

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceCreate()`, `MatNullSpaceRemove()`, `MatNullSpaceSetFunction()`

# External Links
$(_doc_external("Mat/MatNullSpaceDestroy"))
"""
function MatNullSpaceDestroy(petsclib::PetscLibType, sp::AbstractMatNullSpace)
    throw(MethodError(MatNullSpaceDestroy, (petsclib, sp)))
end

@for_petsc function MatNullSpaceDestroy(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace )
	sp_ = Ref(sp.ptr)

    @chk ccall(
               (:MatNullSpaceDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{CMatNullSpace},),
               sp_,
              )

	sp.ptr = C_NULL

	return nothing
end 

"""
	has_const::PetscBool,n::PetscInt,vecs::Vector{PetscVec} = MatNullSpaceGetVecs(petsclib::PetscLibType, sp::AbstractMatNullSpace) 
get the vectors defining the null space

Not Collective

Input Parameter:
- `sp` - null space object

Output Parameters:
- `has_const` - `PETSC_TRUE` if the null space contains the constant vector, otherwise `PETSC_FALSE`
- `n`         - number of vectors (excluding constant vector) in the null space
- `vecs`      - returns array of length `n` containing the orthonormal vectors that span the null space (excluding the constant vector), `NULL` if `n` is 0

Level: developer

See also: `Mat`, `MatNullSpace`, `MatNullSpaceCreate()`, `MatGetNullSpace()`, `MatGetNearNullSpace()`

# External Links
$(_doc_external("Mat/MatNullSpaceGetVecs"))
"""
function MatNullSpaceGetVecs(petsclib::PetscLibType, sp::AbstractMatNullSpace)
    throw(MethodError(MatNullSpaceGetVecs, (petsclib, sp)))
end

@for_petsc function MatNullSpaceGetVecs(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace )
	sp.ptr == C_NULL && throw_null_handle(sp, "MatNullSpaceGetVecs", "sp")
	has_const_ = Ref{PetscBool}()
	n_ = Ref{$PetscInt}()
	vecs_ = Ref{Ptr{CVec}}()

    @chk ccall(
               (:MatNullSpaceGetVecs, $petsc_library),
               PetscErrorCode,
               (CMatNullSpace, Ptr{PetscBool}, Ptr{$PetscInt}, Ptr{Ptr{CVec}}),
               sp, has_const_, n_, vecs_,
              )

	has_const = has_const_[]
	n = n_[]
	vecs = vecs_[] == C_NULL ? PetscVec{$PetscLib, $PetscScalar}[] : [PetscVec(p, petsclib; own = false) for p in unsafe_wrap(Array, vecs_[], n; own = false)]

	return has_const,n,vecs
end 

"""
	MatNullSpaceRemove(petsclib::PetscLibType, sp::AbstractMatNullSpace, vec::AbstractPetscVec) 
Removes all the components of a null space from a vector.

Collective

Input Parameters:
- `sp`  - the null space context (if this is `NULL` then no null space is removed)
- `vec` - the vector from which the null space is to be removed

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceCreate()`, `MatNullSpaceDestroy()`, `MatNullSpaceSetFunction()`

# External Links
$(_doc_external("Mat/MatNullSpaceRemove"))
"""
function MatNullSpaceRemove(petsclib::PetscLibType, sp::AbstractMatNullSpace, vec::AbstractPetscVec)
    throw(MethodError(MatNullSpaceRemove, (petsclib, sp, vec)))
end

@for_petsc function MatNullSpaceRemove(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace, vec::AbstractPetscVec )
	vec.ptr == C_NULL && throw_null_handle(vec, "MatNullSpaceRemove", "vec")

    @chk ccall(
               (:MatNullSpaceRemove, $petsc_library),
               PetscErrorCode,
               (CMatNullSpace, CVec),
               sp, vec,
              )


	return nothing
end 

"""
	MatNullSpaceSetFunction(petsclib::PetscLibType, sp::AbstractMatNullSpace, rem::Ptr{Cvoid}, ctx::Ptr{Cvoid}) 
set a function that removes a null space from a vector
out of null spaces.

Logically Collective

Input Parameters:
- `sp`  - the `MatNullSpace` null space object
- `rem` - the function that removes the null space
- `ctx` - context for the remove function

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceDestroy()`, `MatNullSpaceRemove()`, `MatSetNullSpace()`, `MatNullSpaceCreate()`, `MatNullSpaceRemoveFn`

# External Links
$(_doc_external("Mat/MatNullSpaceSetFunction"))
"""
function MatNullSpaceSetFunction(petsclib::PetscLibType, sp::AbstractMatNullSpace, rem::Ptr{Cvoid}, ctx::Ptr{Cvoid})
    throw(MethodError(MatNullSpaceSetFunction, (petsclib, sp, rem, ctx)))
end

@for_petsc function MatNullSpaceSetFunction(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace, rem::Ptr{Cvoid}, ctx::Ptr{Cvoid} )
	sp.ptr == C_NULL && throw_null_handle(sp, "MatNullSpaceSetFunction", "sp")

    @chk ccall(
               (:MatNullSpaceSetFunction, $petsc_library),
               PetscErrorCode,
               (CMatNullSpace, Ptr{Cvoid}, Ptr{Cvoid}),
               sp, rem, ctx,
              )


	return nothing
end 

"""
	isNull::PetscBool = MatNullSpaceTest(petsclib::PetscLibType, sp::AbstractMatNullSpace, mat::AbstractPetscMat) 
Tests if the claimed null space is really a null space of a matrix

Collective

Input Parameters:
- `sp`  - the null space context
- `mat` - the matrix

Output Parameter:
- `isNull` - `PETSC_TRUE` if the nullspace is valid for this matrix

Level: advanced

See also: `Mat`, `MatNullSpace`, `MatNullSpaceCreate()`, `MatNullSpaceDestroy()`, `MatNullSpaceSetFunction()`

# External Links
$(_doc_external("Mat/MatNullSpaceTest"))
"""
function MatNullSpaceTest(petsclib::PetscLibType, sp::AbstractMatNullSpace, mat::AbstractPetscMat)
    throw(MethodError(MatNullSpaceTest, (petsclib, sp, mat)))
end

@for_petsc function MatNullSpaceTest(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace, mat::AbstractPetscMat )
	sp.ptr == C_NULL && throw_null_handle(sp, "MatNullSpaceTest", "sp")
	mat.ptr == C_NULL && throw_null_handle(mat, "MatNullSpaceTest", "mat")
	isNull_ = Ref{PetscBool}()

    @chk ccall(
               (:MatNullSpaceTest, $petsc_library),
               PetscErrorCode,
               (CMatNullSpace, CMat, Ptr{PetscBool}),
               sp, mat, isNull_,
              )

	isNull = isNull_[]

	return isNull
end 

"""
	MatNullSpaceView(petsclib::PetscLibType, sp::AbstractMatNullSpace, viewer::PetscViewer) 
Visualizes a null space object.

Collective

Input Parameters:
- `sp`     - the null space
- `viewer` - visualization context

Level: advanced

See also: `Mat`, `MatNullSpace`, `PetscViewer`, `MatNullSpaceCreate()`, `PetscViewerASCIIOpen()`

# External Links
$(_doc_external("Mat/MatNullSpaceView"))
"""
function MatNullSpaceView(petsclib::PetscLibType, sp::AbstractMatNullSpace, viewer::PetscViewer)
    throw(MethodError(MatNullSpaceView, (petsclib, sp, viewer)))
end

@for_petsc function MatNullSpaceView(petsclib::$UnionPetscLib, sp::AbstractMatNullSpace, viewer::PetscViewer )
	sp.ptr == C_NULL && throw_null_handle(sp, "MatNullSpaceView", "sp")

    @chk ccall(
               (:MatNullSpaceView, $petsc_library),
               PetscErrorCode,
               (CMatNullSpace, PetscViewer),
               sp, viewer,
              )


	return nothing
end 

"""
	partitioning::IS = MatPartitioningApply(petsclib::PetscLibType, matp::MatPartitioning) 
Gets a partitioning for the graph represented by a sparse matrix.

Collective

Input Parameter:
- `matp` - the matrix partitioning object

Output Parameter:
- `partitioning` - the partitioning. For each local node this tells the MPI rank that that node is assigned to.

Options Database Keys:
- `-mat_partitioning_type type` - set the partitioning package or algorithm to use
- `-mat_partitioning_view`      - display information about the partitioning object

Level: beginner

The user can define additional partitionings; see `MatPartitioningRegister()`.

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningRegister()`, `MatPartitioningCreate()`,
`MatPartitioningDestroy()`, `MatPartitioningSetAdjacency()`, `ISPartitioningToNumbering()`,
`ISPartitioningCount()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningApply"))
"""
function MatPartitioningApply(petsclib::PetscLibType, matp::MatPartitioning)
    throw(MethodError(MatPartitioningApply, (petsclib, matp)))
end

@for_petsc function MatPartitioningApply(petsclib::$UnionPetscLib, matp::MatPartitioning )
	partitioning_ = Ref{CIS}()

    @chk ccall(
               (:MatPartitioningApply, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{CIS}),
               matp, partitioning_,
              )

	partitioning = IS(partitioning_[], petsclib)

	return partitioning
end 

"""
	partitioning::IS = MatPartitioningApplyND(petsclib::PetscLibType, matp::MatPartitioning) 
Gets a nested dissection partitioning for a matrix.

Collective

Input Parameter:
- `matp` - the matrix partitioning object

Output Parameter:
- `partitioning` - the partitioning. For each local node, a positive value indicates the processor
number the node has been assigned to. Negative x values indicate the separator level -(x+1).

Level: intermediate

See also: `Mat`, `MatPartitioningRegister()`, `MatPartitioningCreate()`,
`MatPartitioningDestroy()`, `MatPartitioningSetAdjacency()`, `ISPartitioningToNumbering()`,
`ISPartitioningCount()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningApplyND"))
"""
function MatPartitioningApplyND(petsclib::PetscLibType, matp::MatPartitioning)
    throw(MethodError(MatPartitioningApplyND, (petsclib, matp)))
end

@for_petsc function MatPartitioningApplyND(petsclib::$UnionPetscLib, matp::MatPartitioning )
	partitioning_ = Ref{CIS}()

    @chk ccall(
               (:MatPartitioningApplyND, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{CIS}),
               matp, partitioning_,
              )

	partitioning = IS(partitioning_[], petsclib)

	return partitioning
end 

"""
	num::PetscInt = MatPartitioningChacoGetEigenNumber(petsclib::PetscLibType, part::MatPartitioning) 
Gets the number of eigenvectors used by Chaco.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `num` - number of eigenvectors

Level: advanced

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenNumber()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoGetEigenNumber"))
"""
function MatPartitioningChacoGetEigenNumber(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningChacoGetEigenNumber, (petsclib, part)))
end

@for_petsc function MatPartitioningChacoGetEigenNumber(petsclib::$UnionPetscLib, part::MatPartitioning )
	num_ = Ref{$PetscInt}()

    @chk ccall(
               (:MatPartitioningChacoGetEigenNumber, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscInt}),
               part, num_,
              )

	num = num_[]

	return num
end 

"""
	method::MPChacoEigenType = MatPartitioningChacoGetEigenSolver(petsclib::PetscLibType, part::MatPartitioning) 
Get the eigensolver used by the Chaco partitioner.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `method` - the method

Level: advanced

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenSolver()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoGetEigenSolver"))
"""
function MatPartitioningChacoGetEigenSolver(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningChacoGetEigenSolver, (petsclib, part)))
end

@for_petsc function MatPartitioningChacoGetEigenSolver(petsclib::$UnionPetscLib, part::MatPartitioning )
	method_ = Ref{MPChacoEigenType}()

    @chk ccall(
               (:MatPartitioningChacoGetEigenSolver, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{MPChacoEigenType}),
               part, method_,
              )

	method = method_[]

	return method
end 

"""
	tol::PetscReal = MatPartitioningChacoGetEigenTol(petsclib::PetscLibType, part::MatPartitioning) 
Gets the eigensolver tolerance used by Chaco

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `tol` - the tolerance

Level: advanced

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenTol()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoGetEigenTol"))
"""
function MatPartitioningChacoGetEigenTol(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningChacoGetEigenTol, (petsclib, part)))
end

@for_petsc function MatPartitioningChacoGetEigenTol(petsclib::$UnionPetscLib, part::MatPartitioning )
	tol_ = Ref{$PetscReal}()

    @chk ccall(
               (:MatPartitioningChacoGetEigenTol, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscReal}),
               part, tol_,
              )

	tol = tol_[]

	return tol
end 

"""
	method::MPChacoGlobalType = MatPartitioningChacoGetGlobal(petsclib::PetscLibType, part::MatPartitioning) 
Get the global method used by the Chaco partitioner.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `method` - the method

Level: advanced

See also: `MatPartitioningType`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetGlobal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoGetGlobal"))
"""
function MatPartitioningChacoGetGlobal(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningChacoGetGlobal, (petsclib, part)))
end

@for_petsc function MatPartitioningChacoGetGlobal(petsclib::$UnionPetscLib, part::MatPartitioning )
	method_ = Ref{MPChacoGlobalType}()

    @chk ccall(
               (:MatPartitioningChacoGetGlobal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{MPChacoGlobalType}),
               part, method_,
              )

	method = method_[]

	return method
end 

"""
	method::MPChacoLocalType = MatPartitioningChacoGetLocal(petsclib::PetscLibType, part::MatPartitioning) 
Get local method used by the Chaco partitioner.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `method` - the method

Level: advanced

See also: `MatPartitioningType`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetLocal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoGetLocal"))
"""
function MatPartitioningChacoGetLocal(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningChacoGetLocal, (petsclib, part)))
end

@for_petsc function MatPartitioningChacoGetLocal(petsclib::$UnionPetscLib, part::MatPartitioning )
	method_ = Ref{MPChacoLocalType}()

    @chk ccall(
               (:MatPartitioningChacoGetLocal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{MPChacoLocalType}),
               part, method_,
              )

	method = method_[]

	return method
end 

"""
	MatPartitioningChacoSetCoarseLevel(petsclib::PetscLibType, part::MatPartitioning, level::PetscReal) 
Set the coarse level parameter for the
Chaco partitioner.

Collective

Input Parameters:
- `part`  - the partitioning context
- `level` - the coarse level in range [0.0,1.0]

Options Database Key:
- `-mat_partitioning_chaco_coarse l` - Coarse level

Level: advanced

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetCoarseLevel"))
"""
function MatPartitioningChacoSetCoarseLevel(petsclib::PetscLibType, part::MatPartitioning, level::Real)
    throw(MethodError(MatPartitioningChacoSetCoarseLevel, (petsclib, part, level)))
end

@for_petsc function MatPartitioningChacoSetCoarseLevel(petsclib::$UnionPetscLib, part::MatPartitioning, level::$PetscReal )

    @chk ccall(
               (:MatPartitioningChacoSetCoarseLevel, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscReal),
               part, level,
              )


	return nothing
end 

"""
	MatPartitioningChacoSetEigenNumber(petsclib::PetscLibType, part::MatPartitioning, num::PetscInt) 
Sets the number of eigenvectors to compute by Chaco during partitioning
during partitioning.

Collective

Input Parameters:
- `part` - the partitioning context
- `num`  - the number of eigenvectors

Options Database Key:
- `-mat_partitioning_chaco_eigen_number n` - Number of eigenvectors

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenSolver()`, `MatPartitioningChacoGetEigenTol()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetEigenNumber"))
"""
function MatPartitioningChacoSetEigenNumber(petsclib::PetscLibType, part::MatPartitioning, num::Integer)
    throw(MethodError(MatPartitioningChacoSetEigenNumber, (petsclib, part, num)))
end

@for_petsc function MatPartitioningChacoSetEigenNumber(petsclib::$UnionPetscLib, part::MatPartitioning, num::$PetscInt )

    @chk ccall(
               (:MatPartitioningChacoSetEigenNumber, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscInt),
               part, num,
              )


	return nothing
end 

"""
	MatPartitioningChacoSetEigenSolver(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoEigenType) 
Set the eigensolver method for Chaco partitioner.

Collective

Input Parameters:
- `part`   - the partitioning context
- `method` - one of `MP_CHACO_LANCZOS` or `MP_CHACO_RQI`

Options Database Key:
- `-mat_partitioning_chaco_eigen_solver method` - the eigensolver

Level: advanced

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenTol()`, `MatPartitioningChacoSetEigenNumber()`,
`MatPartitioningChacoGetEigenSolver()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetEigenSolver"))
"""
function MatPartitioningChacoSetEigenSolver(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoEigenType)
    throw(MethodError(MatPartitioningChacoSetEigenSolver, (petsclib, part, method)))
end

@for_petsc function MatPartitioningChacoSetEigenSolver(petsclib::$UnionPetscLib, part::MatPartitioning, method::MPChacoEigenType )

    @chk ccall(
               (:MatPartitioningChacoSetEigenSolver, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, MPChacoEigenType),
               part, method,
              )


	return nothing
end 

"""
	MatPartitioningChacoSetEigenTol(petsclib::PetscLibType, part::MatPartitioning, tol::PetscReal) 
Sets the tolerance for the eigensolver used by Chaco

Collective

Input Parameters:
- `part` - the partitioning context
- `tol`  - the tolerance

Options Database Key:
- `-mat_partitioning_chaco_eigen_tol tol` - Tolerance for eigensolver

See also: `MatPartitioningType`, `MatPartitioning`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetEigenSolver()`, `MatPartitioningChacoGetEigenTol()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetEigenTol"))
"""
function MatPartitioningChacoSetEigenTol(petsclib::PetscLibType, part::MatPartitioning, tol::Real)
    throw(MethodError(MatPartitioningChacoSetEigenTol, (petsclib, part, tol)))
end

@for_petsc function MatPartitioningChacoSetEigenTol(petsclib::$UnionPetscLib, part::MatPartitioning, tol::$PetscReal )

    @chk ccall(
               (:MatPartitioningChacoSetEigenTol, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscReal),
               part, tol,
              )


	return nothing
end 

"""
	MatPartitioningChacoSetGlobal(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoGlobalType) 
Set the global method for Chaco partitioner.

Collective

Input Parameters:
- `part`   - the partitioning context
- `method` - one of `MP_CHACO_MULTILEVEL`, `MP_CHACO_SPECTRAL`, `MP_CHACO_LINEAR`,
`MP_CHACO_RANDOM` or `MP_CHACO_SCATTERED`

Options Database Key:
- `-mat_partitioning_chaco_global method` - the global method

Level: advanced

See also: `MatPartitioning`, `MatPartioningSetType()`, `MatPartitioningType`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetLocal()`, `MatPartitioningChacoGetGlobal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetGlobal"))
"""
function MatPartitioningChacoSetGlobal(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoGlobalType)
    throw(MethodError(MatPartitioningChacoSetGlobal, (petsclib, part, method)))
end

@for_petsc function MatPartitioningChacoSetGlobal(petsclib::$UnionPetscLib, part::MatPartitioning, method::MPChacoGlobalType )

    @chk ccall(
               (:MatPartitioningChacoSetGlobal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, MPChacoGlobalType),
               part, method,
              )


	return nothing
end 

"""
	MatPartitioningChacoSetLocal(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoLocalType) 
Set the local method for the Chaco partitioner.

Collective

Input Parameters:
- `part`   - the partitioning context
- `method` - one of `MP_CHACO_KERNIGHAN` or `MP_CHACO_NONE`

Options Database Key:
- `-mat_partitioning_chaco_local method` - the local method

Level: advanced

See also: `MatPartitioningType`, `MATPARTITIONINGCHACO`, `MatPartitioningChacoSetGlobal()`, `MatPartitioningChacoGetLocal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningChacoSetLocal"))
"""
function MatPartitioningChacoSetLocal(petsclib::PetscLibType, part::MatPartitioning, method::MPChacoLocalType)
    throw(MethodError(MatPartitioningChacoSetLocal, (petsclib, part, method)))
end

@for_petsc function MatPartitioningChacoSetLocal(petsclib::$UnionPetscLib, part::MatPartitioning, method::MPChacoLocalType )

    @chk ccall(
               (:MatPartitioningChacoSetLocal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, MPChacoLocalType),
               part, method,
              )


	return nothing
end 

"""
	newp::MatPartitioning = MatPartitioningCreate(petsclib::PetscLibType, comm::MPI_Comm) 
Creates a partitioning context.

Collective

Input Parameter:
- `comm` - MPI communicator

Output Parameter:
- `newp` - location to put the context

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningSetType()`, `MatPartitioningApply()`, `MatPartitioningDestroy()`,
`MatPartitioningSetAdjacency()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningCreate"))
"""
function MatPartitioningCreate(petsclib::PetscLibType, comm::MPI_Comm)
    throw(MethodError(MatPartitioningCreate, (petsclib, comm)))
end

@for_petsc function MatPartitioningCreate(petsclib::$UnionPetscLib, comm::MPI_Comm )
	newp_ = Ref{MatPartitioning}()

    @chk ccall(
               (:MatPartitioningCreate, $petsc_library),
               PetscErrorCode,
               (MPI_Comm, Ptr{MatPartitioning}),
               comm, newp_,
              )

	newp = newp_[]

	return newp
end 

"""
	MatPartitioningDestroy(petsclib::PetscLibType, part::Union{MatPartitioning, Ref{MatPartitioning}}) 
Destroys the partitioning context.

Collective

Input Parameter:
- `part` - the partitioning context

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningDestroy"))
"""
function MatPartitioningDestroy(petsclib::PetscLibType, part::Union{MatPartitioning, Ref{MatPartitioning}})
    throw(MethodError(MatPartitioningDestroy, (petsclib, part)))
end

@for_petsc function MatPartitioningDestroy(petsclib::$UnionPetscLib, part::Union{MatPartitioning, Ref{MatPartitioning}} )
	part_ = part isa Base.RefValue ? part : Ref{MatPartitioning}(part)

    @chk ccall(
               (:MatPartitioningDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{MatPartitioning},),
               part_,
              )


	return nothing
end 

"""
	type::String = MatPartitioningGetType(petsclib::PetscLibType, partitioning::MatPartitioning) 
Gets the Partitioning method type and name (as a string)
from the partitioning context.

Not Collective

Input Parameter:
- `partitioning` - the partitioning context

Output Parameter:
- `type` - partitioner type

Level: intermediate

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningCreate()`, `MatPartitioningRegisterDestroy()`, `MatPartitioningRegisterAll()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningGetType"))
"""
function MatPartitioningGetType(petsclib::PetscLibType, partitioning::MatPartitioning)
    throw(MethodError(MatPartitioningGetType, (petsclib, partitioning)))
end

@for_petsc function MatPartitioningGetType(petsclib::$UnionPetscLib, partitioning::MatPartitioning )
	type_ = Ref{MatPartitioningType}()

    @chk ccall(
               (:MatPartitioningGetType, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{MatPartitioningType}),
               partitioning, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	use_edge_weights::PetscBool = MatPartitioningGetUseEdgeWeights(petsclib::PetscLibType, part::MatPartitioning) 
Get a flag that indicates whether or not to edge weights are used.

Logically Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `use_edge_weights` - the flag indicateing whether or not to edge weights are used.

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningCreate()`, `MatPartitioningSetType()`, `MatPartitioningSetVertexWeights()`, `MatPartitioningSetPartitionWeights()`,
`MatPartitioningSetUseEdgeWeights`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningGetUseEdgeWeights"))
"""
function MatPartitioningGetUseEdgeWeights(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningGetUseEdgeWeights, (petsclib, part)))
end

@for_petsc function MatPartitioningGetUseEdgeWeights(petsclib::$UnionPetscLib, part::MatPartitioning )
	use_edge_weights_ = Ref{PetscBool}()

    @chk ccall(
               (:MatPartitioningGetUseEdgeWeights, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{PetscBool}),
               part, use_edge_weights_,
              )

	use_edge_weights = use_edge_weights_[]

	return use_edge_weights
end 

"""
	coarseparts::IS = MatPartitioningHierarchicalGetCoarseparts(petsclib::PetscLibType, part::MatPartitioning) 
Get the coarse-level partitioning of a hierarchical `MatPartitioning`.

Not Collective

Input Parameter:
- `part` - the `MatPartitioning` of type `MATPARTITIONINGHIERARCH`

Output Parameter:
- `coarseparts` - the `IS` mapping each local row to its coarse partition; the caller must destroy it with `ISDestroy()`

Level: advanced

See also: `MatPartitioning`, `MATPARTITIONINGHIERARCH`, `MatPartitioningHierarchicalGetFineparts()`, `MatPartitioningHierarchicalSetNcoarseparts()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningHierarchicalGetCoarseparts"))
"""
function MatPartitioningHierarchicalGetCoarseparts(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningHierarchicalGetCoarseparts, (petsclib, part)))
end

@for_petsc function MatPartitioningHierarchicalGetCoarseparts(petsclib::$UnionPetscLib, part::MatPartitioning )
	coarseparts_ = Ref{CIS}()

    @chk ccall(
               (:MatPartitioningHierarchicalGetCoarseparts, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{CIS}),
               part, coarseparts_,
              )

	coarseparts = IS(coarseparts_[], petsclib)

	return coarseparts
end 

"""
	fineparts::IS = MatPartitioningHierarchicalGetFineparts(petsclib::PetscLibType, part::MatPartitioning) 
Get the fine-level partitioning of a hierarchical `MatPartitioning`.

Not Collective

Input Parameter:
- `part` - the `MatPartitioning` of type `MATPARTITIONINGHIERARCH`

Output Parameter:
- `fineparts` - the `IS` mapping each local row to its fine partition; the caller must destroy it with `ISDestroy()`

Level: advanced

See also: `MatPartitioning`, `MATPARTITIONINGHIERARCH`, `MatPartitioningHierarchicalGetCoarseparts()`, `MatPartitioningHierarchicalSetNfineparts()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningHierarchicalGetFineparts"))
"""
function MatPartitioningHierarchicalGetFineparts(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningHierarchicalGetFineparts, (petsclib, part)))
end

@for_petsc function MatPartitioningHierarchicalGetFineparts(petsclib::$UnionPetscLib, part::MatPartitioning )
	fineparts_ = Ref{CIS}()

    @chk ccall(
               (:MatPartitioningHierarchicalGetFineparts, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{CIS}),
               part, fineparts_,
              )

	fineparts = IS(fineparts_[], petsclib)

	return fineparts
end 

"""
	MatPartitioningHierarchicalSetNcoarseparts(petsclib::PetscLibType, part::MatPartitioning, ncoarseparts::PetscInt) 
Set the number of coarse partitions produced by a hierarchical `MatPartitioning`.

Logically Collective

Input Parameters:
- `part`         - the `MatPartitioning` of type `MATPARTITIONINGHIERARCH`
- `ncoarseparts` - the number of coarse partitions

Level: advanced

See also: `MatPartitioning`, `MATPARTITIONINGHIERARCH`, `MatPartitioningHierarchicalSetNfineparts()`, `MatPartitioningHierarchicalGetCoarseparts()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningHierarchicalSetNcoarseparts"))
"""
function MatPartitioningHierarchicalSetNcoarseparts(petsclib::PetscLibType, part::MatPartitioning, ncoarseparts::Integer)
    throw(MethodError(MatPartitioningHierarchicalSetNcoarseparts, (petsclib, part, ncoarseparts)))
end

@for_petsc function MatPartitioningHierarchicalSetNcoarseparts(petsclib::$UnionPetscLib, part::MatPartitioning, ncoarseparts::$PetscInt )

    @chk ccall(
               (:MatPartitioningHierarchicalSetNcoarseparts, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscInt),
               part, ncoarseparts,
              )


	return nothing
end 

"""
	MatPartitioningHierarchicalSetNfineparts(petsclib::PetscLibType, part::MatPartitioning, nfineparts::PetscInt) 
Set the number of fine partitions per coarse partition produced by a hierarchical `MatPartitioning`.

Logically Collective

Input Parameters:
- `part`       - the `MatPartitioning` of type `MATPARTITIONINGHIERARCH`
- `nfineparts` - the number of fine partitions per coarse partition

Level: advanced

See also: `MatPartitioning`, `MATPARTITIONINGHIERARCH`, `MatPartitioningHierarchicalSetNcoarseparts()`, `MatPartitioningHierarchicalGetFineparts()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningHierarchicalSetNfineparts"))
"""
function MatPartitioningHierarchicalSetNfineparts(petsclib::PetscLibType, part::MatPartitioning, nfineparts::Integer)
    throw(MethodError(MatPartitioningHierarchicalSetNfineparts, (petsclib, part, nfineparts)))
end

@for_petsc function MatPartitioningHierarchicalSetNfineparts(petsclib::$UnionPetscLib, part::MatPartitioning, nfineparts::$PetscInt )

    @chk ccall(
               (:MatPartitioningHierarchicalSetNfineparts, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscInt),
               part, nfineparts,
              )


	return nothing
end 

"""
	MatPartitioningImprove(petsclib::PetscLibType, matp::MatPartitioning, partitioning::AbstractIS) 
Improves the quality of a given partition.

Collective

Input Parameters:
- `matp`         - the matrix partitioning object
- `partitioning` - the original partitioning. For each local node this tells the processor
number that that node is assigned to.

Options Database Key:
- `-mat_partitioning_improve` - improve the quality of the given partition

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningApply()`, `MatPartitioningCreate()`,
`MatPartitioningDestroy()`, `MatPartitioningSetAdjacency()`, `ISPartitioningToNumbering()`,
`ISPartitioningCount()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningImprove"))
"""
function MatPartitioningImprove(petsclib::PetscLibType, matp::MatPartitioning, partitioning::AbstractIS)
    throw(MethodError(MatPartitioningImprove, (petsclib, matp, partitioning)))
end

@for_petsc function MatPartitioningImprove(petsclib::$UnionPetscLib, matp::MatPartitioning, partitioning::AbstractIS )
	partitioning_ = Ref(partitioning.ptr)

    @chk ccall(
               (:MatPartitioningImprove, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{CIS}),
               matp, partitioning_,
              )

	partitioning.ptr = partitioning_[]

	return nothing
end 

"""
	imb::PetscReal = MatPartitioningPTScotchGetImbalance(petsclib::PetscLibType, part::MatPartitioning) 
Gets the value of the load imbalance
ratio used during strategy selection.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `imb` - the load imbalance ratio

Level: advanced

See also: `MATPARTITIONINGSCOTCH`, `MatPartitioningPTScotchSetImbalance()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPTScotchGetImbalance"))
"""
function MatPartitioningPTScotchGetImbalance(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningPTScotchGetImbalance, (petsclib, part)))
end

@for_petsc function MatPartitioningPTScotchGetImbalance(petsclib::$UnionPetscLib, part::MatPartitioning )
	imb_ = Ref{$PetscReal}()

    @chk ccall(
               (:MatPartitioningPTScotchGetImbalance, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscReal}),
               part, imb_,
              )

	imb = imb_[]

	return imb
end 

"""
	strategy::MPPTScotchStrategyType = MatPartitioningPTScotchGetStrategy(petsclib::PetscLibType, part::MatPartitioning) 
Gets the strategy used in PTScotch.

Not Collective

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `strategy` - the strategy

Level: advanced

See also: `MATPARTITIONINGSCOTCH`, `MatPartitioningPTScotchSetStrategy()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPTScotchGetStrategy"))
"""
function MatPartitioningPTScotchGetStrategy(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningPTScotchGetStrategy, (petsclib, part)))
end

@for_petsc function MatPartitioningPTScotchGetStrategy(petsclib::$UnionPetscLib, part::MatPartitioning )
	strategy_ = Ref{MPPTScotchStrategyType}()

    @chk ccall(
               (:MatPartitioningPTScotchGetStrategy, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{MPPTScotchStrategyType}),
               part, strategy_,
              )

	strategy = strategy_[]

	return strategy
end 

"""
	MatPartitioningPTScotchSetImbalance(petsclib::PetscLibType, part::MatPartitioning, imb::PetscReal) 
Sets the value of the load imbalance
ratio to be used during strategy selection.

Collective

Input Parameters:
- `part` - the partitioning context
- `imb`  - the load imbalance ratio

Options Database Key:
- `-mat_partitioning_ptscotch_imbalance imb` - set load imbalance ratio

See also: `MATPARTITIONINGSCOTCH`, `MatPartitioningPTScotchSetStrategy()`, `MatPartitioningPTScotchGetImbalance()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPTScotchSetImbalance"))
"""
function MatPartitioningPTScotchSetImbalance(petsclib::PetscLibType, part::MatPartitioning, imb::Real)
    throw(MethodError(MatPartitioningPTScotchSetImbalance, (petsclib, part, imb)))
end

@for_petsc function MatPartitioningPTScotchSetImbalance(petsclib::$UnionPetscLib, part::MatPartitioning, imb::$PetscReal )

    @chk ccall(
               (:MatPartitioningPTScotchSetImbalance, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscReal),
               part, imb,
              )


	return nothing
end 

"""
	MatPartitioningPTScotchSetStrategy(petsclib::PetscLibType, part::MatPartitioning, strategy::MPPTScotchStrategyType) 
Sets the strategy to be used in PTScotch.

Collective

Input Parameters:
- `part`     - the partitioning context
- `strategy` - the strategy, one of
``
MP_PTSCOTCH_DEFAULT     - Default behavior
MP_PTSCOTCH_QUALITY     - Prioritize quality over speed
MP_PTSCOTCH_SPEED       - Prioritize speed over quality
MP_PTSCOTCH_BALANCE     - Enforce load balance
MP_PTSCOTCH_SAFETY      - Avoid methods that may fail
MP_PTSCOTCH_SCALABILITY - Favor scalability as much as possible
``

Options Database Key:
- `-mat_partitioning_ptscotch_strategy [quality,speed,balance,safety,scalability]` - strategy

Level: advanced

See also: `MATPARTITIONINGSCOTCH`, `MatPartitioningPTScotchSetImbalance()`, `MatPartitioningPTScotchGetStrategy()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPTScotchSetStrategy"))
"""
function MatPartitioningPTScotchSetStrategy(petsclib::PetscLibType, part::MatPartitioning, strategy::MPPTScotchStrategyType)
    throw(MethodError(MatPartitioningPTScotchSetStrategy, (petsclib, part, strategy)))
end

@for_petsc function MatPartitioningPTScotchSetStrategy(petsclib::$UnionPetscLib, part::MatPartitioning, strategy::MPPTScotchStrategyType )

    @chk ccall(
               (:MatPartitioningPTScotchSetStrategy, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, MPPTScotchStrategyType),
               part, strategy,
              )


	return nothing
end 

"""
	cut::PetscInt = MatPartitioningParmetisGetEdgeCut(petsclib::PetscLibType, part::MatPartitioning) 
Returns the number of edge cuts in the vertex partition.

Input Parameter:
- `part` - the partitioning context

Output Parameter:
- `cut` - the edge cut

Level: advanced

See also: `MATPARTITIONINGPARMETIS`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningParmetisGetEdgeCut"))
"""
function MatPartitioningParmetisGetEdgeCut(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningParmetisGetEdgeCut, (petsclib, part)))
end

@for_petsc function MatPartitioningParmetisGetEdgeCut(petsclib::$UnionPetscLib, part::MatPartitioning )
	cut_ = Ref{$PetscInt}()

    @chk ccall(
               (:MatPartitioningParmetisGetEdgeCut, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscInt}),
               part, cut_,
              )

	cut = cut_[]

	return cut
end 

"""
	MatPartitioningParmetisSetCoarseSequential(petsclib::PetscLibType, part::MatPartitioning) 
Use the sequential code to
do the partitioning of the coarse grid.

Logically Collective

Input Parameter:
- `part` - the partitioning context

Level: advanced

See also: `MATPARTITIONINGPARMETIS`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningParmetisSetCoarseSequential"))
"""
function MatPartitioningParmetisSetCoarseSequential(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningParmetisSetCoarseSequential, (petsclib, part)))
end

@for_petsc function MatPartitioningParmetisSetCoarseSequential(petsclib::$UnionPetscLib, part::MatPartitioning )

    @chk ccall(
               (:MatPartitioningParmetisSetCoarseSequential, $petsc_library),
               PetscErrorCode,
               (MatPartitioning,),
               part,
              )


	return nothing
end 

"""
	MatPartitioningParmetisSetRepartition(petsclib::PetscLibType, part::MatPartitioning) 
Repartition
current mesh to rebalance computation.

Logically Collective

Input Parameter:
- `part` - the partitioning context

Level: advanced

See also: `MATPARTITIONINGPARMETIS`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningParmetisSetRepartition"))
"""
function MatPartitioningParmetisSetRepartition(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningParmetisSetRepartition, (petsclib, part)))
end

@for_petsc function MatPartitioningParmetisSetRepartition(petsclib::$UnionPetscLib, part::MatPartitioning )

    @chk ccall(
               (:MatPartitioningParmetisSetRepartition, $petsc_library),
               PetscErrorCode,
               (MatPartitioning,),
               part,
              )


	return nothing
end 

"""
	MatPartitioningPartySetBipart(petsclib::PetscLibType, part::MatPartitioning, bp::PetscBool) 
Activate or deactivate recursive bisection in the Party partitioner

Collective

Input Parameters:
- `part` - the partitioning context
- `bp`   - boolean flag

Options Database Key:
- `-mat_partitioning_party_bipart` - Bipartitioning option on/off

Level: advanced

See also: `MATPARTITIONINGPARTY`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPartySetBipart"))
"""
function MatPartitioningPartySetBipart(petsclib::PetscLibType, part::MatPartitioning, bp::PetscBool)
    throw(MethodError(MatPartitioningPartySetBipart, (petsclib, part, bp)))
end

@for_petsc function MatPartitioningPartySetBipart(petsclib::$UnionPetscLib, part::MatPartitioning, bp::PetscBool )

    @chk ccall(
               (:MatPartitioningPartySetBipart, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, PetscBool),
               part, bp,
              )


	return nothing
end 

"""
	MatPartitioningPartySetCoarseLevel(petsclib::PetscLibType, part::MatPartitioning, level::PetscReal) 
Set the coarse level parameter for the
Party partitioner.

Collective

Input Parameters:
- `part`  - the partitioning context
- `level` - the coarse level in range [0.0,1.0]

Options Database Key:
- `-mat_partitioning_party_coarse l` - Coarse level

Level: advanced

See also: `MATPARTITIONINGPARTY`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPartySetCoarseLevel"))
"""
function MatPartitioningPartySetCoarseLevel(petsclib::PetscLibType, part::MatPartitioning, level::Real)
    throw(MethodError(MatPartitioningPartySetCoarseLevel, (petsclib, part, level)))
end

@for_petsc function MatPartitioningPartySetCoarseLevel(petsclib::$UnionPetscLib, part::MatPartitioning, level::$PetscReal )

    @chk ccall(
               (:MatPartitioningPartySetCoarseLevel, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscReal),
               part, level,
              )


	return nothing
end 

"""
	MatPartitioningPartySetGlobal(petsclib::PetscLibType, part::MatPartitioning, glob::String) 
Set global method for Party partitioner.

Collective

Input Parameters:
- `part`   - the partitioning context
- `global` - a string representing the method

Options Database Key:
- `-mat_partitioning_party_global method` - the global method

Level: advanced

See also: `MATPARTITIONINGPARTY`, `MatPartitioningPartySetLocal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPartySetGlobal"))
"""
function MatPartitioningPartySetGlobal(petsclib::PetscLibType, part::MatPartitioning, glob::String)
    throw(MethodError(MatPartitioningPartySetGlobal, (petsclib, part, glob)))
end

@for_petsc function MatPartitioningPartySetGlobal(petsclib::$UnionPetscLib, part::MatPartitioning, glob::String )

    @chk ccall(
               (:MatPartitioningPartySetGlobal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{Cchar}),
               part, glob,
              )


	return nothing
end 

"""
	MatPartitioningPartySetLocal(petsclib::PetscLibType, part::MatPartitioning, loc::String) 
Set local method used by the Party partitioner.

Collective

Input Parameters:
- `part`  - the partitioning context
- `local` - a string representing the method

Options Database Key:
- `-mat_partitioning_party_local method` - the local method

Level: advanced

See also: `MATPARTITIONINGPARTY`, `MatPartitioningPartySetGlobal()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPartySetLocal"))
"""
function MatPartitioningPartySetLocal(petsclib::PetscLibType, part::MatPartitioning, loc::String)
    throw(MethodError(MatPartitioningPartySetLocal, (petsclib, part, loc)))
end

@for_petsc function MatPartitioningPartySetLocal(petsclib::$UnionPetscLib, part::MatPartitioning, loc::String )

    @chk ccall(
               (:MatPartitioningPartySetLocal, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{Cchar}),
               part, loc,
              )


	return nothing
end 

"""
	MatPartitioningPartySetMatchOptimization(petsclib::PetscLibType, part::MatPartitioning, opt::PetscBool) 
Activate matching optimization for
graph reduction.

Collective

Input Parameters:
- `part` - the partitioning context
- `opt`  - boolean flag

Options Database Key:
- `-mat_partitioning_party_match_optimization` - Matching optimization on/off

Level: advanced

See also: `MATPARTITIONINGPARTY`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningPartySetMatchOptimization"))
"""
function MatPartitioningPartySetMatchOptimization(petsclib::PetscLibType, part::MatPartitioning, opt::PetscBool)
    throw(MethodError(MatPartitioningPartySetMatchOptimization, (petsclib, part, opt)))
end

@for_petsc function MatPartitioningPartySetMatchOptimization(petsclib::$UnionPetscLib, part::MatPartitioning, opt::PetscBool )

    @chk ccall(
               (:MatPartitioningPartySetMatchOptimization, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, PetscBool),
               part, opt,
              )


	return nothing
end 

"""
	MatPartitioningRegister(petsclib::PetscLibType, sname::String, fnc::external) 
Adds a new sparse matrix partitioning to the  matrix package.

Not Collective, No Fortran Support

Input Parameters:
- `sname`    - name of partitioning (for example `MATPARTITIONINGCURRENT`) or `MATPARTITIONINGPARMETIS`
- `function` - function pointer that creates the partitioning type

Level: developer

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningCreate()`, `MatPartitioningRegisterDestroy()`, `MatPartitioningRegisterAll()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningRegister"))
"""
function MatPartitioningRegister(petsclib::PetscLibType, sname::String, fnc::external)
    throw(MethodError(MatPartitioningRegister, (petsclib, sname, fnc)))
end

@for_petsc function MatPartitioningRegister(petsclib::$UnionPetscLib, sname::String, fnc::external )

    @chk ccall(
               (:MatPartitioningRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, fnc,
              )


	return nothing
end 

"""
	MatPartitioningSetAdjacency(petsclib::PetscLibType, part::MatPartitioning, adj::AbstractPetscMat) 
Sets the adjacency graph (matrix) of the thing to be
partitioned.

Collective

Input Parameters:
- `part` - the partitioning context
- `adj`  - the adjacency matrix, this can be any `MatType` but the natural representation is `MATMPIADJ`

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetAdjacency"))
"""
function MatPartitioningSetAdjacency(petsclib::PetscLibType, part::MatPartitioning, adj::AbstractPetscMat)
    throw(MethodError(MatPartitioningSetAdjacency, (petsclib, part, adj)))
end

@for_petsc function MatPartitioningSetAdjacency(petsclib::$UnionPetscLib, part::MatPartitioning, adj::AbstractPetscMat )
	adj.ptr == C_NULL && throw_null_handle(adj, "MatPartitioningSetAdjacency", "adj")

    @chk ccall(
               (:MatPartitioningSetAdjacency, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, CMat),
               part, adj,
              )


	return nothing
end 

"""
	MatPartitioningSetFromOptions(petsclib::PetscLibType, part::MatPartitioning) 
Sets various partitioning options from the
options database for the partitioning object

Collective

Input Parameter:
- `part` - the partitioning context.

Options Database Keys:
- `-mat_partitioning_type type` - (for instance, parmetis), use -help for a list of available methods
- `-mat_partitioning_nparts`    - number of subgraphs

Level: beginner

See also: `Mat`, `MatPartitioning`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetFromOptions"))
"""
function MatPartitioningSetFromOptions(petsclib::PetscLibType, part::MatPartitioning)
    throw(MethodError(MatPartitioningSetFromOptions, (petsclib, part)))
end

@for_petsc function MatPartitioningSetFromOptions(petsclib::$UnionPetscLib, part::MatPartitioning )

    @chk ccall(
               (:MatPartitioningSetFromOptions, $petsc_library),
               PetscErrorCode,
               (MatPartitioning,),
               part,
              )


	return nothing
end 

"""
	MatPartitioningSetNParts(petsclib::PetscLibType, part::MatPartitioning, n::PetscInt) 
Set how many partitions need to be created;
by default this is one per processor. Certain partitioning schemes may
in fact only support that option.

Collective

Input Parameters:
- `part` - the partitioning context
- `n`    - the number of partitions

Level: intermediate

See also: `Mat`, `MatPartitioning`, `MatPartitioningCreate()`, `MatPartitioningApply()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetNParts"))
"""
function MatPartitioningSetNParts(petsclib::PetscLibType, part::MatPartitioning, n::Integer)
    throw(MethodError(MatPartitioningSetNParts, (petsclib, part, n)))
end

@for_petsc function MatPartitioningSetNParts(petsclib::$UnionPetscLib, part::MatPartitioning, n::$PetscInt )

    @chk ccall(
               (:MatPartitioningSetNParts, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscInt),
               part, n,
              )


	return nothing
end 

"""
	MatPartitioningSetNumberVertexWeights(petsclib::PetscLibType, partitioning::MatPartitioning, ncon::PetscInt) 
Sets the number of weights per vertex

Not Collective

Input Parameters:
- `partitioning` - the partitioning context
- `ncon`         - the number of weights

Level: intermediate

See also: `Mat`, `MatPartitioning`, `MatPartitioningSetVertexWeights()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetNumberVertexWeights"))
"""
function MatPartitioningSetNumberVertexWeights(petsclib::PetscLibType, partitioning::MatPartitioning, ncon::Integer)
    throw(MethodError(MatPartitioningSetNumberVertexWeights, (petsclib, partitioning, ncon)))
end

@for_petsc function MatPartitioningSetNumberVertexWeights(petsclib::$UnionPetscLib, partitioning::MatPartitioning, ncon::$PetscInt )

    @chk ccall(
               (:MatPartitioningSetNumberVertexWeights, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, $PetscInt),
               partitioning, ncon,
              )


	return nothing
end 

"""
	MatPartitioningSetPartitionWeights(petsclib::PetscLibType, part::MatPartitioning, weights::Vector{PetscReal}) 
Sets the weights for each partition.

Logically Collective

Input Parameters:
- `part`    - the partitioning context
- `weights` - An array of size nparts that is used to specify the fraction of
vertex weight that should be distributed to each sub-domain for
the balance constraint. If all of the sub-domains are to be of
the same size, then each of the nparts elements should be set
to a value of 1/nparts. Note that the sum of all of the weights
should be one.

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningSetVertexWeights()`, `MatPartitioningCreate()`, `MatPartitioningSetType()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetPartitionWeights"))
"""
function MatPartitioningSetPartitionWeights(petsclib::PetscLibType, part::MatPartitioning, weights::AbstractVector{<:Number})
    throw(MethodError(MatPartitioningSetPartitionWeights, (petsclib, part, weights)))
end

@for_petsc function MatPartitioningSetPartitionWeights(petsclib::$UnionPetscLib, part::MatPartitioning, weights::Vector{$PetscReal} )

    @chk ccall(
               (:MatPartitioningSetPartitionWeights, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscReal}),
               part, weights,
              )


	return nothing
end 

"""
	MatPartitioningSetType(petsclib::PetscLibType, part::MatPartitioning, type::String) 
Sets the type of partitioner to use

Collective

Input Parameters:
- `part` - the partitioning context.
- `type` - a known method

Options Database Key:
- `-mat_partitioning_type type` - (for instance, parmetis), see `MatPartitioningType`

Level: intermediate

See also: `Mat`, `MatPartitioning`, `MatPartitioningCreate()`, `MatPartitioningApply()`, `MatPartitioningType`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetType"))
"""
function MatPartitioningSetType(petsclib::PetscLibType, part::MatPartitioning, type::String)
    throw(MethodError(MatPartitioningSetType, (petsclib, part, type)))
end

@for_petsc function MatPartitioningSetType(petsclib::$UnionPetscLib, part::MatPartitioning, type::String )

    @chk ccall(
               (:MatPartitioningSetType, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, MatPartitioningType),
               part, type,
              )


	return nothing
end 

"""
	MatPartitioningSetUseEdgeWeights(petsclib::PetscLibType, part::MatPartitioning, use_edge_weights::PetscBool) 
Set a flag to indicate whether or not to use edge weights.

Logically Collective

Input Parameters:
- `part`             - the partitioning context
- `use_edge_weights` - the flag indicateing whether or not to use edge weights. By default no edge weights will be used,
that is, use_edge_weights is set to FALSE. If set use_edge_weights to TRUE, users need to make sure legal
edge weights are stored in an ADJ matrix.

Options Database Key:
- `-mat_partitioning_use_edge_weights` - (true or false)

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningCreate()`, `MatPartitioningSetType()`, `MatPartitioningSetVertexWeights()`, `MatPartitioningSetPartitionWeights()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetUseEdgeWeights"))
"""
function MatPartitioningSetUseEdgeWeights(petsclib::PetscLibType, part::MatPartitioning, use_edge_weights::PetscBool)
    throw(MethodError(MatPartitioningSetUseEdgeWeights, (petsclib, part, use_edge_weights)))
end

@for_petsc function MatPartitioningSetUseEdgeWeights(petsclib::$UnionPetscLib, part::MatPartitioning, use_edge_weights::PetscBool )

    @chk ccall(
               (:MatPartitioningSetUseEdgeWeights, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, PetscBool),
               part, use_edge_weights,
              )


	return nothing
end 

"""
	MatPartitioningSetVertexWeights(petsclib::PetscLibType, part::MatPartitioning, weights::Vector{PetscInt}) 
Sets the weights for vertices for a partitioning.

Logically Collective

Input Parameters:
- `part`    - the partitioning context
- `weights` - the weights, on each process this array must have the same size as the number of local rows times the value passed with `MatPartitioningSetNumberVertexWeights()` or
1 if that is not provided

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningCreate()`, `MatPartitioningSetType()`, `MatPartitioningSetPartitionWeights()`, `MatPartitioningSetNumberVertexWeights()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningSetVertexWeights"))
"""
function MatPartitioningSetVertexWeights(petsclib::PetscLibType, part::MatPartitioning, weights::AbstractVector{<:Number})
    throw(MethodError(MatPartitioningSetVertexWeights, (petsclib, part, weights)))
end

@for_petsc function MatPartitioningSetVertexWeights(petsclib::$UnionPetscLib, part::MatPartitioning, weights::Vector{$PetscInt} )

    @chk ccall(
               (:MatPartitioningSetVertexWeights, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, Ptr{$PetscInt}),
               part, weights,
              )


	return nothing
end 

"""
	MatPartitioningView(petsclib::PetscLibType, part::MatPartitioning, viewer::PetscViewer) 
Prints the partitioning data structure.

Collective

Input Parameters:
- `part`   - the partitioning context
- `viewer` - optional visualization context

Level: intermediate

See also: `Mat`, `MatPartitioning`, `PetscViewer`, `PetscViewerASCIIOpen()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningView"))
"""
function MatPartitioningView(petsclib::PetscLibType, part::MatPartitioning, viewer::PetscViewer)
    throw(MethodError(MatPartitioningView, (petsclib, part, viewer)))
end

@for_petsc function MatPartitioningView(petsclib::$UnionPetscLib, part::MatPartitioning, viewer::PetscViewer )

    @chk ccall(
               (:MatPartitioningView, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, PetscViewer),
               part, viewer,
              )


	return nothing
end 

"""
	MatPartitioningViewFromOptions(petsclib::PetscLibType, A::MatPartitioning, obj, name::String) 
View a partitioning context from the options database

Collective

Input Parameters:
- `A`    - the partitioning context
- `obj`  - Optional object that provides the prefix used in the options database check
- `name` - command line option

Options Database Key:
- `-name [viewertype][:...]` - option name and values. See `PetscObjectViewFromOptions()` for the possible arguments

Level: intermediate

See also: `Mat`, `MatPartitioning`, `MatPartitioningView()`, `PetscObjectViewFromOptions()`, `MatPartitioningCreate()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningViewFromOptions"))
"""
function MatPartitioningViewFromOptions(petsclib::PetscLibType, A::MatPartitioning, obj, name::String)
    throw(MethodError(MatPartitioningViewFromOptions, (petsclib, A, obj, name)))
end

@for_petsc function MatPartitioningViewFromOptions(petsclib::$UnionPetscLib, A::MatPartitioning, obj, name::String )

    @chk ccall(
               (:MatPartitioningViewFromOptions, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, PetscObject, Ptr{Cchar}),
               A, obj, name,
              )


	return nothing
end 

"""
	MatPartitioningViewImbalance(petsclib::PetscLibType, matp::MatPartitioning, partitioning::AbstractIS) 
Display partitioning imbalance information.

Collective

Input Parameters:
- `matp`         - the matrix partitioning object
- `partitioning` - the partitioning. For each local node this tells the MPI rank that that node is assigned to.

Options Database Key:
- `-mat_partitioning_view_balance` - view the balance information from the last partitioning

Level: beginner

See also: `Mat`, `MatPartitioning`, `MatPartitioningType`, `MatPartitioningApply()`, `MatPartitioningView()`

# External Links
$(_doc_external("MatGraphOperations/MatPartitioningViewImbalance"))
"""
function MatPartitioningViewImbalance(petsclib::PetscLibType, matp::MatPartitioning, partitioning::AbstractIS)
    throw(MethodError(MatPartitioningViewImbalance, (petsclib, matp, partitioning)))
end

@for_petsc function MatPartitioningViewImbalance(petsclib::$UnionPetscLib, matp::MatPartitioning, partitioning::AbstractIS )
	partitioning.ptr == C_NULL && throw_null_handle(partitioning, "MatPartitioningViewImbalance", "partitioning")

    @chk ccall(
               (:MatPartitioningViewImbalance, $petsc_library),
               PetscErrorCode,
               (MatPartitioning, CIS),
               matp, partitioning,
              )


	return nothing
end 

"""
	color::MatTransposeColoring = MatTransposeColoringCreate(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring) 
Creates a matrix coloring context for the matrix product C = A*B^T.

Collective

Input Parameters:
- `mat`        - the matrix product C
- `iscoloring` - the coloring of the matrix; usually obtained with `MatColoringCreate()` or `DMCreateColoring()`

Output Parameter:
- `color` - the new coloring context

Level: intermediate

See also: `Mat`, `MatTransposeColoringDestroy()`, `MatTransColoringApplySpToDen()`,
`MatTransColoringApplyDenToSp()`

# External Links
$(_doc_external("Mat/MatTransposeColoringCreate"))
"""
function MatTransposeColoringCreate(petsclib::PetscLibType, mat::AbstractPetscMat, iscoloring::ISColoring)
    throw(MethodError(MatTransposeColoringCreate, (petsclib, mat, iscoloring)))
end

@for_petsc function MatTransposeColoringCreate(petsclib::$UnionPetscLib, mat::AbstractPetscMat, iscoloring::ISColoring )
	color_ = Ref{MatTransposeColoring}()

    @chk ccall(
               (:MatTransposeColoringCreate, $petsc_library),
               PetscErrorCode,
               (CMat, ISColoring, Ptr{MatTransposeColoring}),
               mat, iscoloring, color_,
              )

	color = color_[]

	return color
end 

"""
	MatTransposeColoringDestroy(petsclib::PetscLibType, c::Union{MatTransposeColoring, Ref{MatTransposeColoring}}) 
Destroys a coloring context for matrix product C = A*B^T that was created
via `MatTransposeColoringCreate()`.

Collective

Input Parameter:
- `c` - coloring context

Level: intermediate

See also: `Mat`, `MatTransposeColoringCreate()`

# External Links
$(_doc_external("Mat/MatTransposeColoringDestroy"))
"""
function MatTransposeColoringDestroy(petsclib::PetscLibType, c::Union{MatTransposeColoring, Ref{MatTransposeColoring}})
    throw(MethodError(MatTransposeColoringDestroy, (petsclib, c)))
end

@for_petsc function MatTransposeColoringDestroy(petsclib::$UnionPetscLib, c::Union{MatTransposeColoring, Ref{MatTransposeColoring}} )
	c_ = c isa Base.RefValue ? c : Ref{MatTransposeColoring}(c)

    @chk ccall(
               (:MatTransposeColoringDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{MatTransposeColoring},),
               c_,
              )


	return nothing
end 

