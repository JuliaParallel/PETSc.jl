"""
	Y::PetscVec = TaoADMMGetDualVector(petsclib::PetscLibType, tao::AbstractTao) 
Returns the dual vector associated with the current `TAOADMM` state

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `Y` - the current solution

Level: intermediate

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMGetDualVector"))
"""
function TaoADMMGetDualVector(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetDualVector, (petsclib, tao)))
end

@for_petsc function TaoADMMGetDualVector(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMGetDualVector", "tao")
	Y_ = Ref{CVec}()

    @chk ccall(
               (:TaoADMMGetDualVector, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}),
               tao, Y_,
              )

	Y = PetscVec(Y_[], petsclib; own = false)

	return Y
end 

"""
	misfit::Tao = TaoADMMGetMisfitSubsolver(petsclib::PetscLibType, tao::AbstractTao) 
Get the pointer to the misfit subsolver inside `TAOADMM`

Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `misfit` - the `Tao` subsolver context

Level: advanced

See also: `TAOADMM`, `Tao`

# External Links
$(_doc_external("Tao/TaoADMMGetMisfitSubsolver"))
"""
function TaoADMMGetMisfitSubsolver(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetMisfitSubsolver, (petsclib, tao)))
end

@for_petsc function TaoADMMGetMisfitSubsolver(petsclib::$UnionPetscLib, tao::AbstractTao )
	misfit_ = Ref{CTao}()

    @chk ccall(
               (:TaoADMMGetMisfitSubsolver, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CTao}),
               tao, misfit_,
              )

	misfit = Tao(misfit_[], petsclib; own = false)

	return misfit
end 

"""
	reg::Tao = TaoADMMGetRegularizationSubsolver(petsclib::PetscLibType, tao::AbstractTao) 
Get the pointer to the regularization subsolver inside `TAOADMM`

Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `reg` - the `Tao` subsolver context

Level: advanced

See also: `TAOADMM`, `Tao`

# External Links
$(_doc_external("Tao/TaoADMMGetRegularizationSubsolver"))
"""
function TaoADMMGetRegularizationSubsolver(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetRegularizationSubsolver, (petsclib, tao)))
end

@for_petsc function TaoADMMGetRegularizationSubsolver(petsclib::$UnionPetscLib, tao::AbstractTao )
	reg_ = Ref{CTao}()

    @chk ccall(
               (:TaoADMMGetRegularizationSubsolver, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CTao}),
               tao, reg_,
              )

	reg = Tao(reg_[], petsclib; own = false)

	return reg
end 

"""
	lambda::PetscReal = TaoADMMGetRegularizerCoefficient(petsclib::PetscLibType, tao::AbstractTao) 
Get the regularization coefficient lambda for L1 norm regularization case

Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `lambda` - L1-norm regularizer coefficient

Level: advanced

See also: `TaoADMMSetMisfitConstraintJacobian()`, `TaoADMMSetRegularizerConstraintJacobian()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMGetRegularizerCoefficient"))
"""
function TaoADMMGetRegularizerCoefficient(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetRegularizerCoefficient, (petsclib, tao)))
end

@for_petsc function TaoADMMGetRegularizerCoefficient(petsclib::$UnionPetscLib, tao::AbstractTao )
	lambda_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoADMMGetRegularizerCoefficient, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, lambda_,
              )

	lambda = lambda_[]

	return lambda
end 

"""
	type::TaoADMMRegularizerType = TaoADMMGetRegularizerType(petsclib::PetscLibType, tao::AbstractTao) 
Gets the type of regularizer routine for `TAOADMM`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `type` - the type of regularizer

Level: intermediate

See also: `TaoADMMSetRegularizerType()`, `TaoADMMRegularizerType`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMGetRegularizerType"))
"""
function TaoADMMGetRegularizerType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetRegularizerType, (petsclib, tao)))
end

@for_petsc function TaoADMMGetRegularizerType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMGetRegularizerType", "tao")
	type_ = Ref{TaoADMMRegularizerType}()

    @chk ccall(
               (:TaoADMMGetRegularizerType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoADMMRegularizerType}),
               tao, type_,
              )

	type = type_[]

	return type
end 

"""
	mu::PetscReal = TaoADMMGetSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao) 
Get the spectral penalty (mu) value

Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `mu` - spectral penalty

Level: advanced

See also: `TaoADMMSetMinimumSpectralPenalty()`, `TaoADMMSetSpectralPenalty()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMGetSpectralPenalty"))
"""
function TaoADMMGetSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetSpectralPenalty, (petsclib, tao)))
end

@for_petsc function TaoADMMGetSpectralPenalty(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMGetSpectralPenalty", "tao")
	mu_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoADMMGetSpectralPenalty, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, mu_,
              )

	mu = mu_[]

	return mu
end 

"""
	type::TaoADMMUpdateType = TaoADMMGetUpdateType(petsclib::PetscLibType, tao::AbstractTao) 
Gets the type of spectral penalty update routine for `TAOADMM`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `type` - the type of spectral penalty update routine

Level: intermediate

See also: `TaoADMMSetUpdateType()`, `TaoADMMUpdateType`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMGetUpdateType"))
"""
function TaoADMMGetUpdateType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoADMMGetUpdateType, (petsclib, tao)))
end

@for_petsc function TaoADMMGetUpdateType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMGetUpdateType", "tao")
	type_ = Ref{TaoADMMUpdateType}()

    @chk ccall(
               (:TaoADMMGetUpdateType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoADMMUpdateType}),
               tao, type_,
              )

	type = type_[]

	return type
end 

"""
	TaoADMMSetConstraintVectorRHS(petsclib::PetscLibType, tao::AbstractTao, c::AbstractPetscVec) 
Set the RHS constraint vector for `TAOADMM`

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `c`   - RHS vector

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetConstraintVectorRHS"))
"""
function TaoADMMSetConstraintVectorRHS(petsclib::PetscLibType, tao::AbstractTao, c::AbstractPetscVec)
    throw(MethodError(TaoADMMSetConstraintVectorRHS, (petsclib, tao, c)))
end

@for_petsc function TaoADMMSetConstraintVectorRHS(petsclib::$UnionPetscLib, tao::AbstractTao, c::AbstractPetscVec )

    @chk ccall(
               (:TaoADMMSetConstraintVectorRHS, $petsc_library),
               PetscErrorCode,
               (CTao, CVec),
               tao, c,
              )


	return nothing
end 

"""
	TaoADMMSetMinimumSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao, mu::PetscReal) 
Set the minimum value for the spectral penalty

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `mu`  - minimum spectral penalty value

Level: advanced

See also: `TaoADMMGetSpectralPenalty()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetMinimumSpectralPenalty"))
"""
function TaoADMMSetMinimumSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao, mu::Real)
    throw(MethodError(TaoADMMSetMinimumSpectralPenalty, (petsclib, tao, mu)))
end

@for_petsc function TaoADMMSetMinimumSpectralPenalty(petsclib::$UnionPetscLib, tao::AbstractTao, mu::$PetscReal )

    @chk ccall(
               (:TaoADMMSetMinimumSpectralPenalty, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, mu,
              )


	return nothing
end 

"""
	TaoADMMSetMisfitConstraintJacobian(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Set the constraint matrix B for the `TAOADMM` algorithm. Matrix B constrains the z variable.

Collective

Input Parameters:
- `tao`  - the Tao solver context
- `J`    - user-created misfit constraint Jacobian matrix
- `Jpre` - user-created misfit Jacobian constraint matrix for constructing the preconditioner, often this is `J`
- `func` - function pointer for the misfit constraint Jacobian update function
- `ctx`  - application context for the regularizer constraint Jacobian

Calling sequence of func:
- `tao`  - the `Tao` context
- `u`    - in current input solution
- `J`    - the contribution to the misfit constraint Jacobian
- `Jpre` - the contribution to matrix from which to construct a preconditioner for the misfit constraint Jacobian
- `ctx`  - the optional application context

Level: advanced

See also: `TaoADMMSetRegularizerCoefficient()`, `TaoADMMSetRegularizerConstraintJacobian()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetMisfitConstraintJacobian"))
"""
function TaoADMMSetMisfitConstraintJacobian(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetMisfitConstraintJacobian, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoADMMSetMisfitConstraintJacobian(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetMisfitConstraintJacobian, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetMisfitHessianChangeStatus(petsclib::PetscLibType, tao::AbstractTao, b::PetscBool) 
Set boolean that determines  whether Hessian matrix of misfit subsolver changes with respect to input vector.

Collective

Input Parameters:
- `tao` - the Tao solver context.
- `b`   - the Hessian matrix change status boolean, `PETSC_FALSE`  when the Hessian matrix does not change, `PETSC_TRUE` otherwise.

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetMisfitHessianChangeStatus"))
"""
function TaoADMMSetMisfitHessianChangeStatus(petsclib::PetscLibType, tao::AbstractTao, b::PetscBool)
    throw(MethodError(TaoADMMSetMisfitHessianChangeStatus, (petsclib, tao, b)))
end

@for_petsc function TaoADMMSetMisfitHessianChangeStatus(petsclib::$UnionPetscLib, tao::AbstractTao, b::PetscBool )

    @chk ccall(
               (:TaoADMMSetMisfitHessianChangeStatus, $petsc_library),
               PetscErrorCode,
               (CTao, PetscBool),
               tao, b,
              )


	return nothing
end 

"""
	TaoADMMSetMisfitHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined misfit Hessian call-back
function into the algorithm, to be used for subsolverX.

Collective

Input Parameters:
- `tao`  - the `Tao` context
- `H`    - user-created matrix for the Hessian of the misfit term
- `Hpre` - user-created matrix for the preconditioner of Hessian of the misfit term
- `func` - function pointer for the misfit Hessian evaluation
- `ctx`  - application context for the misfit Hessian

Calling sequence of func:
- `tao`  - the `Tao` context
- `u`    - in current input solution
- `H`    - output, the contribution to the Hessian matrix
- `Hpre` - an optional contribution to an alternative matrix with which the preconditioner is to be constructed
- `ctx`  - the optional application context

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetMisfitHessianRoutine"))
"""
function TaoADMMSetMisfitHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetMisfitHessianRoutine, (petsclib, tao, H, Hpre, func, ctx)))
end

@for_petsc function TaoADMMSetMisfitHessianRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetMisfitHessianRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, H, Hpre, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetMisfitObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined misfit call-back function

Collective

Input Parameters:
- `tao`  - the `Tao` context
- `func` - function pointer for the misfit value and gradient evaluation
- `ctx`  - application context for the misfit

Calling sequence of func:
- `tao` - the `Tao` context
- `u`   - in current input solution
- `f`   - the contribution to the objective function
- `g`   - the contribution to the gradient
- `ctx` - the optional application context

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetMisfitObjectiveAndGradientRoutine"))
"""
function TaoADMMSetMisfitObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetMisfitObjectiveAndGradientRoutine, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoADMMSetMisfitObjectiveAndGradientRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetMisfitObjectiveAndGradientRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetRegHessianChangeStatus(petsclib::PetscLibType, tao::AbstractTao, b::PetscBool) 
Set boolean that determines whether Hessian matrix of regularization subsolver changes with respect to input vector.

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `b`   - the Hessian matrix change status boolean, `PETSC_FALSE` when the Hessian matrix does not change, `PETSC_TRUE` otherwise.

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegHessianChangeStatus"))
"""
function TaoADMMSetRegHessianChangeStatus(petsclib::PetscLibType, tao::AbstractTao, b::PetscBool)
    throw(MethodError(TaoADMMSetRegHessianChangeStatus, (petsclib, tao, b)))
end

@for_petsc function TaoADMMSetRegHessianChangeStatus(petsclib::$UnionPetscLib, tao::AbstractTao, b::PetscBool )

    @chk ccall(
               (:TaoADMMSetRegHessianChangeStatus, $petsc_library),
               PetscErrorCode,
               (CTao, PetscBool),
               tao, b,
              )


	return nothing
end 

"""
	TaoADMMSetRegularizerCoefficient(petsclib::PetscLibType, tao::AbstractTao, lambda::PetscReal) 
Set the regularization coefficient lambda for L1 norm regularization case

Collective

Input Parameters:
- `tao`    - the `Tao` solver context
- `lambda` - L1-norm regularizer coefficient

Level: advanced

See also: `TaoADMMSetMisfitConstraintJacobian()`, `TaoADMMSetRegularizerConstraintJacobian()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegularizerCoefficient"))
"""
function TaoADMMSetRegularizerCoefficient(petsclib::PetscLibType, tao::AbstractTao, lambda::Real)
    throw(MethodError(TaoADMMSetRegularizerCoefficient, (petsclib, tao, lambda)))
end

@for_petsc function TaoADMMSetRegularizerCoefficient(petsclib::$UnionPetscLib, tao::AbstractTao, lambda::$PetscReal )

    @chk ccall(
               (:TaoADMMSetRegularizerCoefficient, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, lambda,
              )


	return nothing
end 

"""
	TaoADMMSetRegularizerConstraintJacobian(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Set the constraint matrix B for `TAOADMM` algorithm. Matrix B constraints z variable.

Collective

Input Parameters:
- `tao`  - the `Tao` solver context
- `J`    - user-created regularizer constraint Jacobian matrix
- `Jpre` - user-created regularizer Jacobian constraint matrix for constructing the preconditioner, often this is `J`
- `func` - function pointer for the regularizer constraint Jacobian update function
- `ctx`  - application context for the regularizer constraint Jacobian

Calling sequence of func:
- `tao`  - the `Tao` context
- `u`    - in current input solution
- `J`    - the contribution to the constraint Jacobian
- `Jpre` - the contribution to matrix from which to construct a preconditioner for the constraint Jacobian
- `ctx`  - the optional application context

Level: advanced

See also: `TaoADMMSetRegularizerCoefficient()`, `TaoADMMSetMisfitConstraintJacobian()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegularizerConstraintJacobian"))
"""
function TaoADMMSetRegularizerConstraintJacobian(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetRegularizerConstraintJacobian, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoADMMSetRegularizerConstraintJacobian(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetRegularizerConstraintJacobian, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetRegularizerHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined regularizer Hessian call-back
function, to be used for subsolverZ.

Collective

Input Parameters:
- `tao`  - the `Tao` context
- `H`    - user-created matrix for the Hessian of the regularization term
- `Hpre` - user-created matrix for building the preconditioner of the Hessian of the regularization term
- `func` - function pointer for the regularizer Hessian evaluation
- `ctx`  - application context for the regularizer Hessian

Calling sequence of func:
- `tao`  - the `Tao` context
- `u`    - in current input solution
- `H`    - output, the contribution to the Hessian matrix
- `Hpre` - an optional contribution to an alternative matrix with which the preconditioner is to be constructed
- `ctx`  - the optional application context

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegularizerHessianRoutine"))
"""
function TaoADMMSetRegularizerHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetRegularizerHessianRoutine, (petsclib, tao, H, Hpre, func, ctx)))
end

@for_petsc function TaoADMMSetRegularizerHessianRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetRegularizerHessianRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, H, Hpre, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetRegularizerObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined regularizer call-back function

Collective

Input Parameters:
- `tao`  - the Tao context
- `func` - function pointer for the regularizer value and gradient evaluation
- `ctx`  - application context for the regularizer

Calling sequence of func:
- `tao` - the `Tao` context
- `u`   - in current input solution
- `f`   - the contribution to the objective function
- `g`   - the contribution to the gradient
- `ctx` - the optional application context

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegularizerObjectiveAndGradientRoutine"))
"""
function TaoADMMSetRegularizerObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoADMMSetRegularizerObjectiveAndGradientRoutine, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoADMMSetRegularizerObjectiveAndGradientRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoADMMSetRegularizerObjectiveAndGradientRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	TaoADMMSetRegularizerType(petsclib::PetscLibType, tao::AbstractTao, type::TaoADMMRegularizerType) 
Set regularizer type for `TAOADMM` routine

Not Collective

Input Parameters:
- `tao`  - the `Tao` context
- `type` - regularizer type

Options Database Key:
- `-tao_admm_regularizer_type (regularizer_user|regularizer_soft_thresh)` - select the regularizer

Level: intermediate

See also: `TaoADMMGetRegularizerType()`, `TaoADMMRegularizerType`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetRegularizerType"))
"""
function TaoADMMSetRegularizerType(petsclib::PetscLibType, tao::AbstractTao, type::TaoADMMRegularizerType)
    throw(MethodError(TaoADMMSetRegularizerType, (petsclib, tao, type)))
end

@for_petsc function TaoADMMSetRegularizerType(petsclib::$UnionPetscLib, tao::AbstractTao, type::TaoADMMRegularizerType )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMSetRegularizerType", "tao")

    @chk ccall(
               (:TaoADMMSetRegularizerType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoADMMRegularizerType),
               tao, type,
              )


	return nothing
end 

"""
	TaoADMMSetSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao, mu::PetscReal) 
Set the spectral penalty (mu) value

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `mu`  - spectral penalty

Level: advanced

See also: `TaoADMMSetMinimumSpectralPenalty()`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetSpectralPenalty"))
"""
function TaoADMMSetSpectralPenalty(petsclib::PetscLibType, tao::AbstractTao, mu::Real)
    throw(MethodError(TaoADMMSetSpectralPenalty, (petsclib, tao, mu)))
end

@for_petsc function TaoADMMSetSpectralPenalty(petsclib::$UnionPetscLib, tao::AbstractTao, mu::$PetscReal )

    @chk ccall(
               (:TaoADMMSetSpectralPenalty, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, mu,
              )


	return nothing
end 

"""
	TaoADMMSetUpdateType(petsclib::PetscLibType, tao::AbstractTao, type::TaoADMMUpdateType) 
Set update routine for `TAOADMM` routine

Not Collective

Input Parameters:
- `tao`  - the `Tao` context
- `type` - spectral parameter update type

Level: intermediate

See also: `TaoADMMGetUpdateType()`, `TaoADMMUpdateType`, `TAOADMM`

# External Links
$(_doc_external("Tao/TaoADMMSetUpdateType"))
"""
function TaoADMMSetUpdateType(petsclib::PetscLibType, tao::AbstractTao, type::TaoADMMUpdateType)
    throw(MethodError(TaoADMMSetUpdateType, (petsclib, tao, type)))
end

@for_petsc function TaoADMMSetUpdateType(petsclib::$UnionPetscLib, tao::AbstractTao, type::TaoADMMUpdateType )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoADMMSetUpdateType", "tao")

    @chk ccall(
               (:TaoADMMSetUpdateType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoADMMUpdateType),
               tao, type,
              )


	return nothing
end 

"""
	eq_is::IS,ineq_is::IS = TaoALMMGetDualIS(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve the index set that identifies equality
and inequality constraint components of the dual vector returned
by `TaoALMMGetMultipliers()`.

Input Parameter:
- `tao` - the Tao context for the `TAOALMM` solver

Output Parameters:
- `eq_is`   - index set associated with the equality constraints (`NULL` if not needed)
- `ineq_is` - index set associated with the inequality constraints (`NULL` if not needed)

Level: advanced

See also: `TAOALMM`, `Tao`, `TaoALMMGetMultipliers()`

# External Links
$(_doc_external("Tao/TaoALMMGetDualIS"))
"""
function TaoALMMGetDualIS(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoALMMGetDualIS, (petsclib, tao)))
end

@for_petsc function TaoALMMGetDualIS(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMGetDualIS", "tao")
	eq_is_ = Ref{CIS}()
	ineq_is_ = Ref{CIS}()

    @chk ccall(
               (:TaoALMMGetDualIS, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CIS}, Ptr{CIS}),
               tao, eq_is_, ineq_is_,
              )

	eq_is = IS(eq_is_[], petsclib; own = false)
	ineq_is = IS(ineq_is_[], petsclib; own = false)

	return eq_is,ineq_is
end 

"""
	Y::PetscVec = TaoALMMGetMultipliers(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve a pointer to the Lagrange multipliers.

Input Parameter:
- `tao` - the `Tao` context for the `TAOALMM` solver

Output Parameter:
- `Y` - vector of Lagrange multipliers

Level: advanced

See also: `TAOALMM`, `Tao`, `TaoALMMSetMultipliers()`, `TaoALMMGetDualIS()`

# External Links
$(_doc_external("Tao/TaoALMMGetMultipliers"))
"""
function TaoALMMGetMultipliers(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoALMMGetMultipliers, (petsclib, tao)))
end

@for_petsc function TaoALMMGetMultipliers(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMGetMultipliers", "tao")
	Y_ = Ref{CVec}()

    @chk ccall(
               (:TaoALMMGetMultipliers, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}),
               tao, Y_,
              )

	Y = PetscVec(Y_[], petsclib; own = false)

	return Y
end 

"""
	opt_is::IS,slack_is::IS = TaoALMMGetPrimalIS(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve the index set that identifies optimization
and slack variable components of the subsolver's solution vector.

Input Parameter:
- `tao` - the `Tao` context for the `TAOALMM` solver

Output Parameters:
- `opt_is`   - index set associated with the optimization variables (`NULL` if not needed)
- `slack_is` - index set associated with the slack variables (`NULL` if not needed)

Level: advanced

See also: `TAOALMM`, `Tao`, `IS`, `TaoALMMGetPrimalVector()`

# External Links
$(_doc_external("Tao/TaoALMMGetPrimalIS"))
"""
function TaoALMMGetPrimalIS(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoALMMGetPrimalIS, (petsclib, tao)))
end

@for_petsc function TaoALMMGetPrimalIS(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMGetPrimalIS", "tao")
	opt_is_ = Ref{CIS}()
	slack_is_ = Ref{CIS}()

    @chk ccall(
               (:TaoALMMGetPrimalIS, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CIS}, Ptr{CIS}),
               tao, opt_is_, slack_is_,
              )

	opt_is = IS(opt_is_[], petsclib; own = false)
	slack_is = IS(slack_is_[], petsclib; own = false)

	return opt_is,slack_is
end 

"""
	subsolver::Tao = TaoALMMGetSubsolver(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve the subsolver being used by `TAOALMM`.

Input Parameter:
- `tao` - the `Tao` context for the `TAOALMM` solver

Output Parameter:
- `subsolver` - the `Tao` context for the subsolver

Level: advanced

See also: `Tao`, `TAOALMM`, `TaoALMMSetSubsolver()`

# External Links
$(_doc_external("Tao/TaoALMMGetSubsolver"))
"""
function TaoALMMGetSubsolver(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoALMMGetSubsolver, (petsclib, tao)))
end

@for_petsc function TaoALMMGetSubsolver(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMGetSubsolver", "tao")
	subsolver_ = Ref{CTao}()

    @chk ccall(
               (:TaoALMMGetSubsolver, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CTao}),
               tao, subsolver_,
              )

	subsolver = Tao(subsolver_[], petsclib; own = false)

	return subsolver
end 

"""
	type::TaoALMMType = TaoALMMGetType(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve the augmented Lagrangian formulation type for the subproblem.

Input Parameter:
- `tao` - the `Tao` context for the `TAOALMM` solver

Output Parameter:
- `type` - augmented Lagragrangian type

Level: advanced

See also: `Tao`, `TAOALMM`, `TaoALMMSetType()`, `TaoALMMType`

# External Links
$(_doc_external("Tao/TaoALMMGetType"))
"""
function TaoALMMGetType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoALMMGetType, (petsclib, tao)))
end

@for_petsc function TaoALMMGetType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMGetType", "tao")
	type_ = Ref{TaoALMMType}()

    @chk ccall(
               (:TaoALMMGetType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoALMMType}),
               tao, type_,
              )

	type = type_[]

	return type
end 

"""
	TaoALMMSetMultipliers(petsclib::PetscLibType, tao::AbstractTao, Y::AbstractPetscVec) 
Set user-defined Lagrange multipliers.

Input Parameters:
- `tao` - the `Tao` context for the `TAOALMM` solver
- `Y`   - vector of Lagrange multipliers

Level: advanced

See also: `TAOALMM`, `Tao`, `TaoALMMGetMultipliers()`

# External Links
$(_doc_external("Tao/TaoALMMSetMultipliers"))
"""
function TaoALMMSetMultipliers(petsclib::PetscLibType, tao::AbstractTao, Y::AbstractPetscVec)
    throw(MethodError(TaoALMMSetMultipliers, (petsclib, tao, Y)))
end

@for_petsc function TaoALMMSetMultipliers(petsclib::$UnionPetscLib, tao::AbstractTao, Y::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMSetMultipliers", "tao")
	Y.ptr == C_NULL && throw_null_handle(Y, "TaoALMMSetMultipliers", "Y")

    @chk ccall(
               (:TaoALMMSetMultipliers, $petsc_library),
               PetscErrorCode,
               (CTao, CVec),
               tao, Y,
              )


	return nothing
end 

"""
	TaoALMMSetSubsolver(petsclib::PetscLibType, tao::AbstractTao, subsolver::AbstractTao) 
Changes the subsolver inside `TAOALMM` with the user provided one.

Input Parameters:
- `tao`       - the `Tao` context for the `TAOALMM` solver
- `subsolver` - the Tao context for the subsolver

Level: advanced

See also: `Tao`, `TAOALMM`, `TaoALMMGetSubsolver()`

# External Links
$(_doc_external("Tao/TaoALMMSetSubsolver"))
"""
function TaoALMMSetSubsolver(petsclib::PetscLibType, tao::AbstractTao, subsolver::AbstractTao)
    throw(MethodError(TaoALMMSetSubsolver, (petsclib, tao, subsolver)))
end

@for_petsc function TaoALMMSetSubsolver(petsclib::$UnionPetscLib, tao::AbstractTao, subsolver::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMSetSubsolver", "tao")
	subsolver.ptr == C_NULL && throw_null_handle(subsolver, "TaoALMMSetSubsolver", "subsolver")

    @chk ccall(
               (:TaoALMMSetSubsolver, $petsc_library),
               PetscErrorCode,
               (CTao, CTao),
               tao, subsolver,
              )


	return nothing
end 

"""
	TaoALMMSetType(petsclib::PetscLibType, tao::AbstractTao, type::TaoALMMType) 
Determine the augmented Lagrangian formulation type for the subproblem.

Input Parameters:
- `tao`  - the `Tao` context for the `TAOALMM` solver
- `type` - augmented Lagragrangian type

Level: advanced

See also: `Tao`, `TAOALMM`, `TaoALMMGetType()`, `TaoALMMType`

# External Links
$(_doc_external("Tao/TaoALMMSetType"))
"""
function TaoALMMSetType(petsclib::PetscLibType, tao::AbstractTao, type::TaoALMMType)
    throw(MethodError(TaoALMMSetType, (petsclib, tao, type)))
end

@for_petsc function TaoALMMSetType(petsclib::$UnionPetscLib, tao::AbstractTao, type::TaoALMMType )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoALMMSetType", "tao")

    @chk ccall(
               (:TaoALMMSetType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoALMMType),
               tao, type,
              )


	return nothing
end 

"""
	TaoAddLineSearchCounts(petsclib::PetscLibType, tao::AbstractTao) 
Adds the number of function evaluations spent
in the line search to the running total.

Input Parameters:
- `tao` - the `Tao` solver

Level: developer

See also: `Tao`, `TaoGetLineSearch()`, `TaoLineSearchApply()`

# External Links
$(_doc_external("Tao/TaoAddLineSearchCounts"))
"""
function TaoAddLineSearchCounts(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoAddLineSearchCounts, (petsclib, tao)))
end

@for_petsc function TaoAddLineSearchCounts(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoAddLineSearchCounts", "tao")

    @chk ccall(
               (:TaoAddLineSearchCounts, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoAddTerm(petsclib::PetscLibType, tao::AbstractTao, prefix::String, scale::PetscReal, term::TaoTerm, params::AbstractPetscVec, map::AbstractPetscMat) 
Add a `term` to the objective function. If `Tao` is empty,
`term` will be the objective of `Tao`.

Collective

Input Parameters:
- `tao`    - a `Tao` solver context
- `prefix` - the prefix used for configuring the new term (if `NULL`, the index of the term will be used as a prefix, e.g. "0_", "1_", etc.)
- `scale`  - scaling coefficient for the new term
- `term`   - the real-valued function defining the new term
- `params` - (optional) parameters for the new term.  It is up to each implementation of `TaoTerm` to determine how it behaves when parameters are omitted.
- `map`    - (optional) a map from the `tao` solution space to the `term` solution space; if `NULL` the map is assumed to be the identity

Level: beginner

See also: `Tao`, `TaoTerm`, `TAOTERMSUM`, `TaoGetTerm()`

# External Links
$(_doc_external("Tao/TaoAddTerm"))
"""
function TaoAddTerm(petsclib::PetscLibType, tao::AbstractTao, prefix::String, scale::Real, term::TaoTerm, params::AbstractPetscVec, map::AbstractPetscMat)
    throw(MethodError(TaoAddTerm, (petsclib, tao, prefix, scale, term, params, map)))
end

@for_petsc function TaoAddTerm(petsclib::$UnionPetscLib, tao::AbstractTao, prefix::String, scale::$PetscReal, term::TaoTerm, params::AbstractPetscVec, map::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoAddTerm", "tao")

    @chk ccall(
               (:TaoAddTerm, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cchar}, $PetscReal, TaoTerm, CVec, CMat),
               tao, prefix, scale, term, params, map,
              )


	return nothing
end 

"""
	TaoAppendOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao, p::String) 
Appends to the prefix used for searching for all Tao options in the database.

Logically Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `p`   - the prefix string to prepend to all `Tao` option requests

Level: advanced

See also: `Tao`, `TaoSetFromOptions()`, `TaoSetOptionsPrefix()`, `TaoGetOptionsPrefix()`

# External Links
$(_doc_external("Tao/TaoAppendOptionsPrefix"))
"""
function TaoAppendOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao, p::String)
    throw(MethodError(TaoAppendOptionsPrefix, (petsclib, tao, p)))
end

@for_petsc function TaoAppendOptionsPrefix(petsclib::$UnionPetscLib, tao::AbstractTao, p::String )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoAppendOptionsPrefix", "tao")

    @chk ccall(
               (:TaoAppendOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cchar}),
               tao, p,
              )


	return nothing
end 

"""
	type::TaoBNCGType = TaoBNCGGetType(petsclib::PetscLibType, tao::AbstractTao) 
Return the type for the `TAOBNCG` solver

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `type` - `TAOBNCG` type

Level: advanced

See also: `Tao`, `TAOBNCG`, `TaoBNCGSetType()`, `TaoBNCGType`

# External Links
$(_doc_external("Tao/TaoBNCGGetType"))
"""
function TaoBNCGGetType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoBNCGGetType, (petsclib, tao)))
end

@for_petsc function TaoBNCGGetType(petsclib::$UnionPetscLib, tao::AbstractTao )
	type_ = Ref{TaoBNCGType}()

    @chk ccall(
               (:TaoBNCGGetType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoBNCGType}),
               tao, type_,
              )

	type = type_[]

	return type
end 

"""
	TaoBNCGSetType(petsclib::PetscLibType, tao::AbstractTao, type::TaoBNCGType) 
Set the type for the `TAOBNCG` solver

Input Parameters:
- `tao`  - the `Tao` solver context
- `type` - `TAOBNCG` type

Level: advanced

See also: `Tao`, `TAOBNCG`, `TaoBNCGGetType()`, `TaoBNCGType`

# External Links
$(_doc_external("Tao/TaoBNCGSetType"))
"""
function TaoBNCGSetType(petsclib::PetscLibType, tao::AbstractTao, type::TaoBNCGType)
    throw(MethodError(TaoBNCGSetType, (petsclib, tao, type)))
end

@for_petsc function TaoBNCGSetType(petsclib::$UnionPetscLib, tao::AbstractTao, type::TaoBNCGType )

    @chk ccall(
               (:TaoBNCGSetType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoBNCGType),
               tao, type,
              )


	return nothing
end 

"""
	d::PetscVec = TaoBRGNGetDampingVector(petsclib::PetscLibType, tao::AbstractTao) 
Get the damping vector \\mathrm{diag}(J^T J) from a `TAOBRGN` with `TAOBRGN_REGULARIZATION_LM` regularization

Collective

Input Parameter:
- `tao` - a `Tao` of type `TAOBRGN` with `TAOBRGN_REGULARIZATION_LM` regularization

Output Parameter:
- `d` - the damping vector

Level: developer

See also: `Tao`, `TAOBRGN`, `TaoBRGNRegularzationTypes`

# External Links
$(_doc_external("Tao/TaoBRGNGetDampingVector"))
"""
function TaoBRGNGetDampingVector(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoBRGNGetDampingVector, (petsclib, tao)))
end

@for_petsc function TaoBRGNGetDampingVector(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNGetDampingVector", "tao")
	d_ = Ref{CVec}()

    @chk ccall(
               (:TaoBRGNGetDampingVector, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}),
               tao, d_,
              )

	d = PetscVec(d_[], petsclib; own = false)

	return d
end 

"""
	type::TaoBRGNRegularizationType = TaoBRGNGetRegularizationType(petsclib::PetscLibType, tao::AbstractTao) 
Get the `TaoBRGNRegularizationType` of a `TAOBRGN`

Not collective

Input Parameter:
- `tao` - a `Tao` of type `TAOBRGN`

Output Parameter:
- `type` - the `TaoBRGNRegularizationType`

Level: advanced

See also: `Tao`, `TAOBRGN`, `TaoBRGNRegularizationType`, `TaoBRGNSetRegularizationType()`

# External Links
$(_doc_external("Tao/TaoBRGNGetRegularizationType"))
"""
function TaoBRGNGetRegularizationType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoBRGNGetRegularizationType, (petsclib, tao)))
end

@for_petsc function TaoBRGNGetRegularizationType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNGetRegularizationType", "tao")
	type_ = Ref{TaoBRGNRegularizationType}()

    @chk ccall(
               (:TaoBRGNGetRegularizationType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoBRGNRegularizationType}),
               tao, type_,
              )

	type = type_[]

	return type
end 

"""
	TaoBRGNGetSubsolver(petsclib::PetscLibType, tao::AbstractTao, subsolver::AbstractTao) 
Get the pointer to the subsolver inside a `TAOBRGN`

Collective

Input Parameters:
- `tao`       - the Tao solver context
- `subsolver` - the `Tao` sub-solver context

Level: advanced

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNGetSubsolver"))
"""
function TaoBRGNGetSubsolver(petsclib::PetscLibType, tao::AbstractTao, subsolver::AbstractTao)
    throw(MethodError(TaoBRGNGetSubsolver, (petsclib, tao, subsolver)))
end

@for_petsc function TaoBRGNGetSubsolver(petsclib::$UnionPetscLib, tao::AbstractTao, subsolver::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNGetSubsolver", "tao")
	subsolver_ = Ref(subsolver.ptr)

    @chk ccall(
               (:TaoBRGNGetSubsolver, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CTao}),
               tao, subsolver_,
              )

	subsolver.ptr = subsolver_[]

	return nothing
end 

"""
	TaoBRGNSetDictionaryMatrix(petsclib::PetscLibType, tao::AbstractTao, dict::AbstractPetscMat) 
bind the dictionary matrix from user application context to gn->D, for compressed sensing (with least-squares problem)

Input Parameters:
- `tao`  - the `Tao` context
- `dict` - the user specified dictionary matrix.  We allow to set a `NULL` dictionary, which means identity matrix by default

Level: advanced

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNSetDictionaryMatrix"))
"""
function TaoBRGNSetDictionaryMatrix(petsclib::PetscLibType, tao::AbstractTao, dict::AbstractPetscMat)
    throw(MethodError(TaoBRGNSetDictionaryMatrix, (petsclib, tao, dict)))
end

@for_petsc function TaoBRGNSetDictionaryMatrix(petsclib::$UnionPetscLib, tao::AbstractTao, dict::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNSetDictionaryMatrix", "tao")

    @chk ccall(
               (:TaoBRGNSetDictionaryMatrix, $petsc_library),
               PetscErrorCode,
               (CTao, CMat),
               tao, dict,
              )


	return nothing
end 

"""
	TaoBRGNSetL1SmoothEpsilon(petsclib::PetscLibType, tao::AbstractTao, epsilon::PetscReal) 
Set the L1-norm smooth approximation parameter for L1-regularized least-squares algorithm

Collective

Input Parameters:
- `tao`     - the `Tao` solver context
- `epsilon` - L1-norm smooth approximation parameter

Level: advanced

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNSetL1SmoothEpsilon"))
"""
function TaoBRGNSetL1SmoothEpsilon(petsclib::PetscLibType, tao::AbstractTao, epsilon::Real)
    throw(MethodError(TaoBRGNSetL1SmoothEpsilon, (petsclib, tao, epsilon)))
end

@for_petsc function TaoBRGNSetL1SmoothEpsilon(petsclib::$UnionPetscLib, tao::AbstractTao, epsilon::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNSetL1SmoothEpsilon", "tao")

    @chk ccall(
               (:TaoBRGNSetL1SmoothEpsilon, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, epsilon,
              )


	return nothing
end 

"""
	TaoBRGNSetRegularizationType(petsclib::PetscLibType, tao::AbstractTao, type::TaoBRGNRegularizationType) 
Set the `TaoBRGNRegularizationType` of a `TAOBRGN`

Logically collective

Input Parameters:
- `tao`  - a `Tao` of type `TAOBRGN`
- `type` - the `TaoBRGNRegularizationType`

Level: advanced

See also: `Tao`, `TAOBRGN`, `TaoBRGNRegularizationType`, `TaoBRGNGetRegularizationType`

# External Links
$(_doc_external("Tao/TaoBRGNSetRegularizationType"))
"""
function TaoBRGNSetRegularizationType(petsclib::PetscLibType, tao::AbstractTao, type::TaoBRGNRegularizationType)
    throw(MethodError(TaoBRGNSetRegularizationType, (petsclib, tao, type)))
end

@for_petsc function TaoBRGNSetRegularizationType(petsclib::$UnionPetscLib, tao::AbstractTao, type::TaoBRGNRegularizationType )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNSetRegularizationType", "tao")

    @chk ccall(
               (:TaoBRGNSetRegularizationType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoBRGNRegularizationType),
               tao, type,
              )


	return nothing
end 

"""
	TaoBRGNSetRegularizerHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, Hreg::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined regularizer call-back
function into the algorithm.

Input Parameters:
- `tao`  - the `Tao` context
- `Hreg` - user-created matrix for the Hessian of the regularization term
- `func` - function pointer for the regularizer Hessian evaluation
- `ctx`  - application context for the regularizer Hessian

Calling sequence:
- `tao`  - the `Tao` context
- `u`    - the location at which to compute the Hessian
- `Hreg` - user-created matrix for the Hessian of the regularization term
- `ctx`  - application context for the regularizer Hessian

Level: advanced

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNSetRegularizerHessianRoutine"))
"""
function TaoBRGNSetRegularizerHessianRoutine(petsclib::PetscLibType, tao::AbstractTao, Hreg::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoBRGNSetRegularizerHessianRoutine, (petsclib, tao, Hreg, func, ctx)))
end

@for_petsc function TaoBRGNSetRegularizerHessianRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, Hreg::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoBRGNSetRegularizerHessianRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, external, Ptr{Cvoid}),
               tao, Hreg, func, ctx,
              )


	return nothing
end 

"""
	TaoBRGNSetRegularizerObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets the user-defined regularizer call-back
function into the algorithm.

Input Parameters:
- `tao`  - the Tao context
- `func` - function pointer for the regularizer value and gradient evaluation
- `ctx`  - application context for the regularizer

Calling sequence:
- `tao` - the `Tao` context
- `u`   - the location at which to compute the objective and gradient
- `val` - location to store objective function value
- `g`   - location to store gradient
- `ctx` - application context for the regularizer Hessian

Level: advanced

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNSetRegularizerObjectiveAndGradientRoutine"))
"""
function TaoBRGNSetRegularizerObjectiveAndGradientRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoBRGNSetRegularizerObjectiveAndGradientRoutine, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoBRGNSetRegularizerObjectiveAndGradientRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoBRGNSetRegularizerObjectiveAndGradientRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	TaoBRGNSetRegularizerWeight(petsclib::PetscLibType, tao::AbstractTao, lambda::PetscReal) 
Set the regularizer weight for the Gauss-Newton least-squares algorithm

Collective

Input Parameters:
- `tao`    - the `Tao` solver context
- `lambda` - L1-norm regularizer weight

Level: beginner

See also: `Tao`, `Mat`, `TAOBRGN`

# External Links
$(_doc_external("Tao/TaoBRGNSetRegularizerWeight"))
"""
function TaoBRGNSetRegularizerWeight(petsclib::PetscLibType, tao::AbstractTao, lambda::Real)
    throw(MethodError(TaoBRGNSetRegularizerWeight, (petsclib, tao, lambda)))
end

@for_petsc function TaoBRGNSetRegularizerWeight(petsclib::$UnionPetscLib, tao::AbstractTao, lambda::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoBRGNSetRegularizerWeight", "tao")

    @chk ccall(
               (:TaoBRGNSetRegularizerWeight, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, lambda,
              )


	return nothing
end 

"""
	nDiff::PetscInt = TaoBoundSolution(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, bound_tol::PetscReal, Xout::AbstractPetscVec) 
Ensures that the solution vector is snapped into the bounds within a given tolerance.

Collective

Input Parameters:
- `X`         - solution vector
- `XL`        - lower bound vector
- `XU`        - upper bound vector
- `bound_tol` - absolute tolerance in enforcing the bound

Output Parameters:
- `nDiff` - total number of vector entries that have been bounded
- `Xout`  - modified solution vector satisfying bounds to `bound_tol`

Level: developer

See also: `TAOBNCG`, `TAOBNTL`, `TAOBNTR`, `TaoBoundStep()`

# External Links
$(_doc_external("Tao/TaoBoundSolution"))
"""
function TaoBoundSolution(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, bound_tol::Real, Xout::AbstractPetscVec)
    throw(MethodError(TaoBoundSolution, (petsclib, X, XL, XU, bound_tol, Xout)))
end

@for_petsc function TaoBoundSolution(petsclib::$UnionPetscLib, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, bound_tol::$PetscReal, Xout::AbstractPetscVec )
	X.ptr == C_NULL && throw_null_handle(X, "TaoBoundSolution", "X")
	nDiff_ = Ref{$PetscInt}()
	Xout.ptr == C_NULL && throw_null_handle(Xout, "TaoBoundSolution", "Xout")

    @chk ccall(
               (:TaoBoundSolution, $petsc_library),
               PetscErrorCode,
               (CVec, CVec, CVec, $PetscReal, Ptr{$PetscInt}, CVec),
               X, XL, XU, bound_tol, nDiff_, Xout,
              )

	nDiff = nDiff_[]

	return nDiff
end 

"""
	TaoBoundStep(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, active_lower::AbstractIS, active_upper::AbstractIS, active_fixed::AbstractIS, scale::PetscReal, S::AbstractPetscVec) 
Ensures the correct zero or adjusted step direction values for active
variables.

Input Parameters:
- `X`            - solution vector
- `XL`           - lower bound vector
- `XU`           - upper bound vector
- `active_lower` - index set for lower bounded active variables
- `active_upper` - index set for lower bounded active variables
- `active_fixed` - index set for fixed active variables
- `scale`        - amplification factor for the step that needs to be taken on actively bounded variables

Output Parameter:
- `S` - step direction to be modified

Level: developer

See also: `TAOBNCG`, `TAOBNTL`, `TAOBNTR`, `TaoBoundSolution()`

# External Links
$(_doc_external("Tao/TaoBoundStep"))
"""
function TaoBoundStep(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, active_lower::AbstractIS, active_upper::AbstractIS, active_fixed::AbstractIS, scale::Real, S::AbstractPetscVec)
    throw(MethodError(TaoBoundStep, (petsclib, X, XL, XU, active_lower, active_upper, active_fixed, scale, S)))
end

@for_petsc function TaoBoundStep(petsclib::$UnionPetscLib, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, active_lower::AbstractIS, active_upper::AbstractIS, active_fixed::AbstractIS, scale::$PetscReal, S::AbstractPetscVec )

    @chk ccall(
               (:TaoBoundStep, $petsc_library),
               PetscErrorCode,
               (CVec, CVec, CVec, CIS, CIS, CIS, $PetscReal, CVec),
               X, XL, XU, active_lower, active_upper, active_fixed, scale, S,
              )


	return nothing
end 

"""
	TaoComputeConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, C::AbstractPetscVec) 
Compute the variable bounds using the
routine set by `TaoSetConstraintsRoutine()`.

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - location to evaluate the constraints

Output Parameter:
- `C` - the constraints

Level: developer

See also: `Tao`, `TaoSetConstraintsRoutine()`, `TaoComputeJacobian()`

# External Links
$(_doc_external("Tao/TaoComputeConstraints"))
"""
function TaoComputeConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, C::AbstractPetscVec)
    throw(MethodError(TaoComputeConstraints, (petsclib, tao, X, C)))
end

@for_petsc function TaoComputeConstraints(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, C::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeConstraints", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeConstraints", "X")
	C.ptr == C_NULL && throw_null_handle(C, "TaoComputeConstraints", "C")

    @chk ccall(
               (:TaoComputeConstraints, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, X, C,
              )


	return nothing
end 

"""
	TaoComputeDualVariables(petsclib::PetscLibType, tao::AbstractTao, DL::AbstractPetscVec, DU::AbstractPetscVec) 
Computes the dual vectors corresponding to the bounds
of the variables

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `DL` - dual variable vector for the lower bounds
- `DU` - dual variable vector for the upper bounds

Level: advanced

See also: `Tao`, `TaoComputeObjective()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoComputeDualVariables"))
"""
function TaoComputeDualVariables(petsclib::PetscLibType, tao::AbstractTao, DL::AbstractPetscVec, DU::AbstractPetscVec)
    throw(MethodError(TaoComputeDualVariables, (petsclib, tao, DL, DU)))
end

@for_petsc function TaoComputeDualVariables(petsclib::$UnionPetscLib, tao::AbstractTao, DL::AbstractPetscVec, DU::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeDualVariables", "tao")
	DL.ptr == C_NULL && throw_null_handle(DL, "TaoComputeDualVariables", "DL")
	DU.ptr == C_NULL && throw_null_handle(DU, "TaoComputeDualVariables", "DU")

    @chk ccall(
               (:TaoComputeDualVariables, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, DL, DU,
              )


	return nothing
end 

"""
	TaoComputeEqualityConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, CE::AbstractPetscVec) 
Compute the variable bounds using the
routine set by `TaoSetEqualityConstraintsRoutine()`.

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `X`  - point the equality constraints were evaluated on
- `CE` - vector of equality constraints evaluated at X

Level: developer

See also: `Tao`, `TaoSetEqualityConstraintsRoutine()`, `TaoComputeJacobianEquality()`, `TaoComputeInequalityConstraints()`

# External Links
$(_doc_external("Tao/TaoComputeEqualityConstraints"))
"""
function TaoComputeEqualityConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, CE::AbstractPetscVec)
    throw(MethodError(TaoComputeEqualityConstraints, (petsclib, tao, X, CE)))
end

@for_petsc function TaoComputeEqualityConstraints(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, CE::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeEqualityConstraints", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeEqualityConstraints", "X")
	CE.ptr == C_NULL && throw_null_handle(CE, "TaoComputeEqualityConstraints", "CE")

    @chk ccall(
               (:TaoComputeEqualityConstraints, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, X, CE,
              )


	return nothing
end 

"""
	TaoComputeGradient(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec) 
Computes the gradient of the objective function

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - input vector

Output Parameter:
- `G` - gradient vector

Options Database Keys:
- `-tao_test_gradient`      - compare the user provided gradient with one compute via finite differences to check for errors
- `-tao_test_gradient_view` - display the user provided gradient, the finite difference gradient and the difference between them to help users detect the location of errors in the user provided gradient

Level: developer

See also: `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetGradient()`

# External Links
$(_doc_external("Tao/TaoComputeGradient"))
"""
function TaoComputeGradient(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec)
    throw(MethodError(TaoComputeGradient, (petsclib, tao, X, G)))
end

@for_petsc function TaoComputeGradient(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeGradient", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeGradient", "X")
	G.ptr == C_NULL && throw_null_handle(G, "TaoComputeGradient", "G")

    @chk ccall(
               (:TaoComputeGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, X, G,
              )


	return nothing
end 

"""
	TaoComputeHessian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, Hpre::AbstractPetscMat) 
Computes the Hessian matrix that has been
set with `TaoSetHessian()`.

Collective

Input Parameters:
- `tao` - the Tao solver context
- `X`   - input vector

Output Parameters:
- `H`    - Hessian matrix
- `Hpre` - matrix used to construct the preconditioner, usually the same as `H`

Options Database Keys:
- `-tao_test_hessian`                 - compare the user provided Hessian with one compute via finite differences to check for errors
- `-tao_test_hessian numerical value` - display entries in the difference between the user provided Hessian and finite difference Hessian that are greater than a certain value to help users detect errors
- `-tao_test_hessian_view`            - display the user provided Hessian, the finite difference Hessian and the difference between them to help users detect the location of errors in the user provided Hessian

Level: developer

See also: `Tao`, `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetHessian()`

# External Links
$(_doc_external("Tao/TaoComputeHessian"))
"""
function TaoComputeHessian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, Hpre::AbstractPetscMat)
    throw(MethodError(TaoComputeHessian, (petsclib, tao, X, H, Hpre)))
end

@for_petsc function TaoComputeHessian(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, Hpre::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeHessian", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeHessian", "X")

    @chk ccall(
               (:TaoComputeHessian, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat),
               tao, X, H, Hpre,
              )


	return nothing
end 

"""
	TaoComputeInequalityConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, CI::AbstractPetscVec) 
Compute the variable bounds using the
routine set by `TaoSetInequalityConstraintsRoutine()`.

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `X`  - point the inequality constraints were evaluated on
- `CI` - vector of inequality constraints evaluated at X

Level: developer

See also: `Tao`, `TaoSetInequalityConstraintsRoutine()`, `TaoComputeJacobianInequality()`, `TaoComputeEqualityConstraints()`

# External Links
$(_doc_external("Tao/TaoComputeInequalityConstraints"))
"""
function TaoComputeInequalityConstraints(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, CI::AbstractPetscVec)
    throw(MethodError(TaoComputeInequalityConstraints, (petsclib, tao, X, CI)))
end

@for_petsc function TaoComputeInequalityConstraints(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, CI::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeInequalityConstraints", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeInequalityConstraints", "X")
	CI.ptr == C_NULL && throw_null_handle(CI, "TaoComputeInequalityConstraints", "CI")

    @chk ccall(
               (:TaoComputeInequalityConstraints, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, X, CI,
              )


	return nothing
end 

"""
	TaoComputeJacobian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat) 
Computes the Jacobian matrix that has been
set with TaoSetJacobianRoutine().

Collective

Input Parameters:
- `tao` - the Tao solver context
- `X`   - input vector

Output Parameters:
- `J`    - Jacobian matrix
- `Jpre` - matrix used to compute the preconditioner, often the same as `J`

Level: developer

See also: `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetJacobianRoutine()`

# External Links
$(_doc_external("Tao/TaoComputeJacobian"))
"""
function TaoComputeJacobian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat)
    throw(MethodError(TaoComputeJacobian, (petsclib, tao, X, J, Jpre)))
end

@for_petsc function TaoComputeJacobian(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeJacobian", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeJacobian", "X")

    @chk ccall(
               (:TaoComputeJacobian, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat),
               tao, X, J, Jpre,
              )


	return nothing
end 

"""
	TaoComputeJacobianDesign(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat) 
Computes the Jacobian matrix that has been
set with `TaoSetJacobianDesignRoutine()`.

Collective

Input Parameters:
- `tao` - the Tao solver context
- `X`   - input vector

Output Parameter:
- `J` - Jacobian matrix

Level: developer

See also: `Tao`, `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetJacobianDesignRoutine()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoComputeJacobianDesign"))
"""
function TaoComputeJacobianDesign(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat)
    throw(MethodError(TaoComputeJacobianDesign, (petsclib, tao, X, J)))
end

@for_petsc function TaoComputeJacobianDesign(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeJacobianDesign", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeJacobianDesign", "X")

    @chk ccall(
               (:TaoComputeJacobianDesign, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat),
               tao, X, J,
              )


	return nothing
end 

"""
	TaoComputeJacobianEquality(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat) 
Computes the Jacobian matrix that has been
set with `TaoSetJacobianEqualityRoutine()`.

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `X`   - input vector

Output Parameters:
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, often the same as `J`

Level: developer

See also: `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetJacobianStateRoutine()`, `TaoComputeJacobianDesign()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoComputeJacobianEquality"))
"""
function TaoComputeJacobianEquality(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat)
    throw(MethodError(TaoComputeJacobianEquality, (petsclib, tao, X, J, Jpre)))
end

@for_petsc function TaoComputeJacobianEquality(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeJacobianEquality", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeJacobianEquality", "X")

    @chk ccall(
               (:TaoComputeJacobianEquality, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat),
               tao, X, J, Jpre,
              )


	return nothing
end 

"""
	TaoComputeJacobianInequality(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat) 
Computes the Jacobian matrix that has been
set with `TaoSetJacobianInequalityRoutine()`.

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `X`   - input vector

Output Parameters:
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner

Level: developer

See also: `Tao`, `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetJacobianStateRoutine()`, `TaoComputeJacobianDesign()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoComputeJacobianInequality"))
"""
function TaoComputeJacobianInequality(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat)
    throw(MethodError(TaoComputeJacobianInequality, (petsclib, tao, X, J, Jpre)))
end

@for_petsc function TaoComputeJacobianInequality(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeJacobianInequality", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeJacobianInequality", "X")

    @chk ccall(
               (:TaoComputeJacobianInequality, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat),
               tao, X, J, Jpre,
              )


	return nothing
end 

"""
	TaoComputeJacobianState(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat) 
Computes the Jacobian matrix that has been
set with `TaoSetJacobianStateRoutine()`.

Collective

Input Parameters:
- `tao` - the `Tao` solver context
- `X`   - input vector

Output Parameters:
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, often the same as `J`
- `Jinv` - unknown

Level: developer

See also: `Tao`, `TaoComputeObjective()`, `TaoComputeObjectiveAndGradient()`, `TaoSetJacobianStateRoutine()`, `TaoComputeJacobianDesign()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoComputeJacobianState"))
"""
function TaoComputeJacobianState(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat)
    throw(MethodError(TaoComputeJacobianState, (petsclib, tao, X, J, Jpre, Jinv)))
end

@for_petsc function TaoComputeJacobianState(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeJacobianState", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeJacobianState", "X")

    @chk ccall(
               (:TaoComputeJacobianState, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat, CMat),
               tao, X, J, Jpre, Jinv,
              )


	return nothing
end 

"""
	f::PetscReal = TaoComputeObjective(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec) 
Computes the objective function value at a given point

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - input vector

Output Parameter:
- `f` - Objective value at X

Level: developer

See also: `Tao`, `TaoComputeGradient()`, `TaoComputeObjectiveAndGradient()`, `TaoSetObjective()`

# External Links
$(_doc_external("Tao/TaoComputeObjective"))
"""
function TaoComputeObjective(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec)
    throw(MethodError(TaoComputeObjective, (petsclib, tao, X)))
end

@for_petsc function TaoComputeObjective(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeObjective", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeObjective", "X")
	f_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoComputeObjective, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, Ptr{$PetscReal}),
               tao, X, f_,
              )

	f = f_[]

	return f
end 

"""
	f::PetscReal = TaoComputeObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec) 
Computes the objective function value at a given point

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - input vector

Output Parameters:
- `f` - Objective value at `X`
- `G` - Gradient vector at `X`

Level: developer

See also: `TaoComputeGradient()`, `TaoSetObjective()`

# External Links
$(_doc_external("Tao/TaoComputeObjectiveAndGradient"))
"""
function TaoComputeObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec)
    throw(MethodError(TaoComputeObjectiveAndGradient, (petsclib, tao, X, G)))
end

@for_petsc function TaoComputeObjectiveAndGradient(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, G::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeObjectiveAndGradient", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeObjectiveAndGradient", "X")
	f_ = Ref{$PetscReal}()
	G.ptr == C_NULL && throw_null_handle(G, "TaoComputeObjectiveAndGradient", "G")

    @chk ccall(
               (:TaoComputeObjectiveAndGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, Ptr{$PetscReal}, CVec),
               tao, X, f_, G,
              )

	f = f_[]

	return f
end 

"""
	TaoComputeResidual(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, F::AbstractPetscVec) 
Computes a least-squares residual vector at a given point

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - input vector

Output Parameter:
- `F` - Objective vector at `X`

Level: advanced

See also: `Tao`, `TaoSetResidualRoutine()`

# External Links
$(_doc_external("Tao/TaoComputeResidual"))
"""
function TaoComputeResidual(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, F::AbstractPetscVec)
    throw(MethodError(TaoComputeResidual, (petsclib, tao, X, F)))
end

@for_petsc function TaoComputeResidual(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, F::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeResidual", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeResidual", "X")
	F.ptr == C_NULL && throw_null_handle(F, "TaoComputeResidual", "F")

    @chk ccall(
               (:TaoComputeResidual, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, X, F,
              )


	return nothing
end 

"""
	TaoComputeResidualJacobian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat) 
Computes the least-squares residual Jacobian matrix that has been
set with `TaoSetJacobianResidual()`.

Collective

Input Parameters:
- `tao` - the Tao solver context
- `X`   - input vector

Output Parameters:
- `J`    - Jacobian matrix
- `Jpre` - matrix used to compute the preconditioner, often the same as `J`

Level: developer

See also: `Tao`, `TaoComputeResidual()`, `TaoSetJacobianResidual()`

# External Links
$(_doc_external("Tao/TaoComputeResidualJacobian"))
"""
function TaoComputeResidualJacobian(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat)
    throw(MethodError(TaoComputeResidualJacobian, (petsclib, tao, X, J, Jpre)))
end

@for_petsc function TaoComputeResidualJacobian(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, J::AbstractPetscMat, Jpre::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeResidualJacobian", "tao")
	X.ptr == C_NULL && throw_null_handle(X, "TaoComputeResidualJacobian", "X")

    @chk ccall(
               (:TaoComputeResidualJacobian, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat),
               tao, X, J, Jpre,
              )


	return nothing
end 

"""
	TaoComputeVariableBounds(petsclib::PetscLibType, tao::AbstractTao) 
Compute the variable bounds using the
routine set by `TaoSetVariableBoundsRoutine()`.

Collective

Input Parameter:
- `tao` - the `Tao` context

Level: developer

See also: `Tao`, `TaoSetVariableBoundsRoutine()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoComputeVariableBounds"))
"""
function TaoComputeVariableBounds(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoComputeVariableBounds, (petsclib, tao)))
end

@for_petsc function TaoComputeVariableBounds(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoComputeVariableBounds", "tao")

    @chk ccall(
               (:TaoComputeVariableBounds, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	newtao::Tao = TaoCreate(petsclib::PetscLibType, comm::MPI_Comm) 
Creates a Tao solver

Collective

Input Parameter:
- `comm` - MPI communicator

Output Parameter:
- `newtao` - the new `Tao` context

Options Database Key:
- `-tao_type` - select which method Tao should use

Level: beginner

See also: `Tao`, `TaoSolve()`, `TaoDestroy()`, `TaoSetFromOptions()`, `TaoSetType()`

# External Links
$(_doc_external("Tao/TaoCreate"))
"""
function TaoCreate(petsclib::PetscLibType, comm::MPI_Comm)
    throw(MethodError(TaoCreate, (petsclib, comm)))
end

@for_petsc function TaoCreate(petsclib::$UnionPetscLib, comm::MPI_Comm )
	newtao_ = Ref{CTao}()

    @chk ccall(
               (:TaoCreate, $petsc_library),
               PetscErrorCode,
               (MPI_Comm, Ptr{CTao}),
               comm, newtao_,
              )

	newtao = Tao(newtao_[], petsclib)

	return newtao
end 

"""
	TaoDefaultComputeGradient(petsclib::PetscLibType, tao::AbstractTao, Xin::AbstractPetscVec, G::AbstractPetscVec, dummy::Ptr{Cvoid}) 
computes the gradient using finite differences.

Collective

Input Parameters:
- `tao`   - the Tao context
- `Xin`   - compute gradient at this point
- `dummy` - not used

Output Parameter:
- `G` - Gradient Vector

Options Database Key:
- `-tao_fd_gradient`    - activates TaoDefaultComputeGradient()
- `-tao_fd_delta delta` - change in X used to calculate finite differences

Level: advanced

See also: `Tao`, `TaoSetGradient()`, `TaoTermComputeGradientFD()`

# External Links
$(_doc_external("Tao/TaoDefaultComputeGradient"))
"""
function TaoDefaultComputeGradient(petsclib::PetscLibType, tao::AbstractTao, Xin::AbstractPetscVec, G::AbstractPetscVec, dummy::Ptr{Cvoid})
    throw(MethodError(TaoDefaultComputeGradient, (petsclib, tao, Xin, G, dummy)))
end

@for_petsc function TaoDefaultComputeGradient(petsclib::$UnionPetscLib, tao::AbstractTao, Xin::AbstractPetscVec, G::AbstractPetscVec, dummy::Ptr{Cvoid} )
	Xin.ptr == C_NULL && throw_null_handle(Xin, "TaoDefaultComputeGradient", "Xin")
	G.ptr == C_NULL && throw_null_handle(G, "TaoDefaultComputeGradient", "G")

    @chk ccall(
               (:TaoDefaultComputeGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec, Ptr{Cvoid}),
               tao, Xin, G, dummy,
              )


	return nothing
end 

"""
	TaoDefaultComputeHessian(petsclib::PetscLibType, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid}) 
Computes the Hessian using finite differences.

Collective

Input Parameters:
- `tao`   - the Tao context
- `V`     - compute Hessian at this point
- `dummy` - not used

Output Parameters:
- `H` - Hessian matrix (not altered in this routine)
- `B` - newly computed Hessian matrix to use with preconditioner (generally the same as H)

Options Database Key:
- `-tao_fd_hessian` - activates TaoDefaultComputeHessian()

Level: advanced

See also: `Tao`, `TaoSetHessian()`, `TaoDefaultComputeHessianColor()`, `SNESComputeJacobianDefault()`, `TaoSetGradient()`, `TaoDefaultComputeGradient()`

# External Links
$(_doc_external("Tao/TaoDefaultComputeHessian"))
"""
function TaoDefaultComputeHessian(petsclib::PetscLibType, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid})
    throw(MethodError(TaoDefaultComputeHessian, (petsclib, tao, V, H, B, dummy)))
end

@for_petsc function TaoDefaultComputeHessian(petsclib::$UnionPetscLib, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, dummy::Ptr{Cvoid} )
	V.ptr == C_NULL && throw_null_handle(V, "TaoDefaultComputeHessian", "V")

    @chk ccall(
               (:TaoDefaultComputeHessian, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat, Ptr{Cvoid}),
               tao, V, H, B, dummy,
              )


	return nothing
end 

"""
	TaoDefaultComputeHessianColor(petsclib::PetscLibType, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid}) 
Computes the Hessian using colored finite differences.

Collective

Input Parameters:
- `tao` - the Tao context
- `V`   - compute Hessian at this point
- `ctx` - the color object of type `MatFDColoring`

Output Parameters:
- `H` - Hessian matrix (not altered in this routine)
- `B` - newly computed Hessian matrix to use with preconditioner (generally the same as H)

Level: advanced

See also: `Tao`, `MatColoring`, `TaoSetHessian()`, `TaoDefaultComputeHessian()`, `SNESComputeJacobianDefaultColor()`, `TaoSetGradient()`

# External Links
$(_doc_external("Tao/TaoDefaultComputeHessianColor"))
"""
function TaoDefaultComputeHessianColor(petsclib::PetscLibType, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid})
    throw(MethodError(TaoDefaultComputeHessianColor, (petsclib, tao, V, H, B, ctx)))
end

@for_petsc function TaoDefaultComputeHessianColor(petsclib::$UnionPetscLib, tao::AbstractTao, V::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid} )
	V.ptr == C_NULL && throw_null_handle(V, "TaoDefaultComputeHessianColor", "V")
	B.ptr == C_NULL && throw_null_handle(B, "TaoDefaultComputeHessianColor", "B")

    @chk ccall(
               (:TaoDefaultComputeHessianColor, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat, Ptr{Cvoid}),
               tao, V, H, B, ctx,
              )


	return nothing
end 

"""
	TaoDefaultComputeHessianMFFD(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid}) 
Computes the Hessian using finite differences with `MATMFFD`.

Collective

Input Parameters:
- `tao` - the `Tao` context
- `X`   - compute Hessian at this point
- `ctx` - ignored

Output Parameters:
- `H` - Hessian matrix of type `MATMFFD`
- `B` - should be `NULL` or equal to `H`

Level: advanced

See also: `Tao`, `MATMFFD`, `MatCreateMFFD()`, `TaoTermCreateHessianMFFD()`

# External Links
$(_doc_external("Tao/TaoDefaultComputeHessianMFFD"))
"""
function TaoDefaultComputeHessianMFFD(petsclib::PetscLibType, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid})
    throw(MethodError(TaoDefaultComputeHessianMFFD, (petsclib, tao, X, H, B, ctx)))
end

@for_petsc function TaoDefaultComputeHessianMFFD(petsclib::$UnionPetscLib, tao::AbstractTao, X::AbstractPetscVec, H::AbstractPetscMat, B::AbstractPetscMat, ctx::Ptr{Cvoid} )
	X.ptr == C_NULL && throw_null_handle(X, "TaoDefaultComputeHessianMFFD", "X")
	H.ptr == C_NULL && throw_null_handle(H, "TaoDefaultComputeHessianMFFD", "H")

    @chk ccall(
               (:TaoDefaultComputeHessianMFFD, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CMat, CMat, Ptr{Cvoid}),
               tao, X, H, B, ctx,
              )


	return nothing
end 

"""
	TaoDefaultConvergenceTest(petsclib::PetscLibType, tao::AbstractTao, dummy::Ptr{Cvoid}) 
Determines whether the solver should continue iterating
or terminate.

Collective

Input Parameters:
- `tao`   - the `Tao` context
- `dummy` - unused dummy context

Level: developer

See also: `Tao`, `TaoSetTolerances()`, `TaoGetConvergedReason()`, `TaoSetConvergedReason()`

# External Links
$(_doc_external("Tao/TaoDefaultConvergenceTest"))
"""
function TaoDefaultConvergenceTest(petsclib::PetscLibType, tao::AbstractTao, dummy::Ptr{Cvoid})
    throw(MethodError(TaoDefaultConvergenceTest, (petsclib, tao, dummy)))
end

@for_petsc function TaoDefaultConvergenceTest(petsclib::$UnionPetscLib, tao::AbstractTao, dummy::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoDefaultConvergenceTest", "tao")

    @chk ccall(
               (:TaoDefaultConvergenceTest, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, dummy,
              )


	return nothing
end 

"""
	TaoDestroy(petsclib::PetscLibType, tao::AbstractTao) 
Destroys the `Tao` context that was created with `TaoCreate()`

Collective

Input Parameter:
- `tao` - the `Tao` context

Level: beginner

See also: `Tao`, `TaoCreate()`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoDestroy"))
"""
function TaoDestroy(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoDestroy, (petsclib, tao)))
end

@for_petsc function TaoDestroy(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao_ = Ref(tao.ptr)

    @chk ccall(
               (:TaoDestroy, $petsc_library),
               PetscErrorCode,
               (Ptr{CTao},),
               tao_,
              )

	tao.ptr = C_NULL

	return nothing
end 

"""
	bound_tol::PetscReal,active_lower::IS,active_upper::IS,active_fixed::IS,active::IS,inactive::IS = TaoEstimateActiveBounds(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, G::AbstractPetscVec, S::AbstractPetscVec, W::AbstractPetscVec, steplen::PetscReal) 
Generates index sets for variables at the lower and upper
bounds, as well as fixed variables where lower and upper bounds equal each other.

Input Parameters:
- `X`       - solution vector
- `XL`      - lower bound vector
- `XU`      - upper bound vector
- `G`       - unprojected gradient
- `S`       - step direction with which the active bounds will be estimated
- `W`       - work vector of type and size of `X`
- `steplen` - the step length at which the active bounds will be estimated (needs to be conservative)

Output Parameters:
- `bound_tol`    - tolerance for the bound estimation
- `active_lower` - index set for active variables at the lower bound
- `active_upper` - index set for active variables at the upper bound
- `active_fixed` - index set for fixed variables
- `active`       - index set for all active variables
- `inactive`     - complementary index set for inactive variables

Level: developer

See also: `TAOBNCG`, `TAOBNTL`, `TAOBNTR`, `TaoBoundSolution()`

# External Links
$(_doc_external("Tao/TaoEstimateActiveBounds"))
"""
function TaoEstimateActiveBounds(petsclib::PetscLibType, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, G::AbstractPetscVec, S::AbstractPetscVec, W::AbstractPetscVec, steplen::Real)
    throw(MethodError(TaoEstimateActiveBounds, (petsclib, X, XL, XU, G, S, W, steplen)))
end

@for_petsc function TaoEstimateActiveBounds(petsclib::$UnionPetscLib, X::AbstractPetscVec, XL::AbstractPetscVec, XU::AbstractPetscVec, G::AbstractPetscVec, S::AbstractPetscVec, W::AbstractPetscVec, steplen::$PetscReal )
	X.ptr == C_NULL && throw_null_handle(X, "TaoEstimateActiveBounds", "X")
	G.ptr == C_NULL && throw_null_handle(G, "TaoEstimateActiveBounds", "G")
	S.ptr == C_NULL && throw_null_handle(S, "TaoEstimateActiveBounds", "S")
	W.ptr == C_NULL && throw_null_handle(W, "TaoEstimateActiveBounds", "W")
	bound_tol_ = Ref{$PetscReal}()
	active_lower_ = Ref{CIS}()
	active_upper_ = Ref{CIS}()
	active_fixed_ = Ref{CIS}()
	active_ = Ref{CIS}()
	inactive_ = Ref{CIS}()

    @chk ccall(
               (:TaoEstimateActiveBounds, $petsc_library),
               PetscErrorCode,
               (CVec, CVec, CVec, CVec, CVec, CVec, $PetscReal, Ptr{$PetscReal}, Ptr{CIS}, Ptr{CIS}, Ptr{CIS}, Ptr{CIS}, Ptr{CIS}),
               X, XL, XU, G, S, W, steplen, bound_tol_, active_lower_, active_upper_, active_fixed_, active_, inactive_,
              )

	bound_tol = bound_tol_[]
	active_lower = IS(active_lower_[], petsclib)
	active_upper = IS(active_upper_[], petsclib)
	active_fixed = IS(active_fixed_[], petsclib)
	active = IS(active_[], petsclib)
	inactive = IS(inactive_[], petsclib)

	return bound_tol,active_lower,active_upper,active_fixed,active,inactive
end 

"""
	TaoFinalizePackage(petsclib::PetscLibType) 
This function destroys everything in the PETSc/Tao
interface to the Tao package. It is called from `PetscFinalize()`.

Level: developer

See also: `TaoInitializePackage()`, `PetscFinalize()`, `TaoRegister()`, `TaoRegisterAll()`

# External Links
$(_doc_external("Tao/TaoFinalizePackage"))
"""
function TaoFinalizePackage(petsclib::PetscLibType)
    throw(MethodError(TaoFinalizePackage, (petsclib, )))
end

@for_petsc function TaoFinalizePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:TaoFinalizePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	admm_tao::Tao = TaoGetADMMParentTao(petsclib::PetscLibType, tao::AbstractTao) 
Gets pointer to parent `TAOADMM`, used by inner subsolver.

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `admm_tao` - the parent `Tao` context

Level: advanced

See also: `TAOADMM`

# External Links
$(_doc_external("Tao/TaoGetADMMParentTao"))
"""
function TaoGetADMMParentTao(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetADMMParentTao, (petsclib, tao)))
end

@for_petsc function TaoGetADMMParentTao(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetADMMParentTao", "tao")
	admm_tao_ = Ref{CTao}()

    @chk ccall(
               (:TaoGetADMMParentTao, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CTao}),
               tao, admm_tao_,
              )

	admm_tao = Tao(admm_tao_[], petsclib; own = false)

	return admm_tao
end 

"""
	ctx::Ptr{Cvoid} = TaoGetApplicationContext(petsclib::PetscLibType, tao::AbstractTao) 
Gets the user-defined context for a `Tao` solver provided with `TaoSetApplicationContext()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `ctx` - a pointer to the application context

Level: intermediate

See also: `Tao`, `TaoSetApplicationContext()`

# External Links
$(_doc_external("Tao/TaoGetApplicationContext"))
"""
function TaoGetApplicationContext(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetApplicationContext, (petsclib, tao)))
end

@for_petsc function TaoGetApplicationContext(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetApplicationContext", "tao")
	ctx_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:TaoGetApplicationContext, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx_,
              )

	ctx = ctx_[]

	return ctx
end 

"""
	catol::PetscReal,crtol::PetscReal = TaoGetConstraintTolerances(petsclib::PetscLibType, tao::AbstractTao) 
Gets constraint tolerance parameters used in `TaoSolve()` convergence tests

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `catol` - absolute constraint tolerance, constraint norm must be less than `catol` for used for `gatol` convergence criteria
- `crtol` - relative constraint tolerance, constraint norm must be less than `crtol` for used for `gatol`, `gttol` convergence criteria

Level: intermediate

See also: `Tao`, `TaoConvergedReason`, `TaoGetTolerances()`, `TaoSetTolerances()`, `TaoSetConstraintTolerances()`

# External Links
$(_doc_external("Tao/TaoGetConstraintTolerances"))
"""
function TaoGetConstraintTolerances(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetConstraintTolerances, (petsclib, tao)))
end

@for_petsc function TaoGetConstraintTolerances(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetConstraintTolerances", "tao")
	catol_ = Ref{$PetscReal}()
	crtol_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetConstraintTolerances, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}, Ptr{$PetscReal}),
               tao, catol_, crtol_,
              )

	catol = catol_[]
	crtol = crtol_[]

	return catol,crtol
end 

"""
	reason::TaoConvergedReason = TaoGetConvergedReason(petsclib::PetscLibType, tao::AbstractTao) 
Gets the reason the `TaoSolve()` was stopped.

Not Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `reason` - value of `TaoConvergedReason`

Level: intermediate

See also: `Tao`, `TaoConvergedReason`, `TaoSetConvergenceTest()`, `TaoSetTolerances()`

# External Links
$(_doc_external("Tao/TaoGetConvergedReason"))
"""
function TaoGetConvergedReason(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetConvergedReason, (petsclib, tao)))
end

@for_petsc function TaoGetConvergedReason(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetConvergedReason", "tao")
	reason_ = Ref{TaoConvergedReason}()

    @chk ccall(
               (:TaoGetConvergedReason, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoConvergedReason}),
               tao, reason_,
              )

	reason = reason_[]

	return reason
end 

"""
	obj::Ptr{PetscReal},resid::Ptr{PetscReal},cnorm::Ptr{PetscReal},lits::Ptr{PetscInt},nhist::PetscInt = TaoGetConvergenceHistory(petsclib::PetscLibType, tao::AbstractTao) 
Gets the arrays used that hold the convergence history.

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `obj`   - array used to hold objective value history
- `resid` - array used to hold residual history
- `cnorm` - array used to hold constraint violation history
- `lits`  - integer array used to hold linear solver iteration count
- `nhist` - size of `obj`, `resid`, `cnorm`, and `lits`

Level: advanced

See also: `Tao`, `TaoSolve()`, `TaoSetConvergenceHistory()`

# External Links
$(_doc_external("Tao/TaoGetConvergenceHistory"))
"""
function TaoGetConvergenceHistory(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetConvergenceHistory, (petsclib, tao)))
end

@for_petsc function TaoGetConvergenceHistory(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetConvergenceHistory", "tao")
	obj_ = Ref{Ptr{$PetscReal}}()
	resid_ = Ref{Ptr{$PetscReal}}()
	cnorm_ = Ref{Ptr{$PetscReal}}()
	lits_ = Ref{Ptr{$PetscInt}}()
	nhist_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetConvergenceHistory, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Ptr{$PetscReal}}, Ptr{Ptr{$PetscReal}}, Ptr{Ptr{$PetscReal}}, Ptr{Ptr{$PetscInt}}, Ptr{$PetscInt}),
               tao, obj_, resid_, cnorm_, lits_, nhist_,
              )

	obj = obj_[]
	resid = resid_[]
	cnorm = cnorm_[]
	lits = lits_[]
	nhist = nhist_[]

	return obj,resid,cnorm,lits,nhist
end 

"""
	nfuncs::PetscInt = TaoGetCurrentFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao) 
Get current number of function evaluations used by a `Tao` object

Not Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `nfuncs` - the current number of function evaluations (maximum between gradient and function evaluations)

Level: intermediate

See also: `Tao`, `TaoSetMaximumFunctionEvaluations()`, `TaoGetMaximumFunctionEvaluations()`, `TaoGetMaximumIterations()`

# External Links
$(_doc_external("Tao/TaoGetCurrentFunctionEvaluations"))
"""
function TaoGetCurrentFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetCurrentFunctionEvaluations, (petsclib, tao)))
end

@for_petsc function TaoGetCurrentFunctionEvaluations(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetCurrentFunctionEvaluations", "tao")
	nfuncs_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetCurrentFunctionEvaluations, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, nfuncs_,
              )

	nfuncs = nfuncs_[]

	return nfuncs
end 

"""
	radius::PetscReal = TaoGetCurrentTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao) 
Gets the current trust region radius.

Not Collective

Input Parameter:
- `tao` - a `Tao` optimization solver

Output Parameter:
- `radius` - the trust region radius

Level: intermediate

See also: `Tao`, `TaoSetInitialTrustRegionRadius()`, `TaoGetInitialTrustRegionRadius()`, `TAONTR`

# External Links
$(_doc_external("Tao/TaoGetCurrentTrustRegionRadius"))
"""
function TaoGetCurrentTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetCurrentTrustRegionRadius, (petsclib, tao)))
end

@for_petsc function TaoGetCurrentTrustRegionRadius(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetCurrentTrustRegionRadius", "tao")
	radius_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetCurrentTrustRegionRadius, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, radius_,
              )

	radius = radius_[]

	return radius
end 

"""
	DE::PetscVec,DI::PetscVec = TaoGetDualVariables(petsclib::PetscLibType, tao::AbstractTao) 
Gets the dual vectors

Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `DE` - dual variable vector for the lower bounds
- `DI` - dual variable vector for the upper bounds

Level: advanced

See also: `Tao`, `TaoComputeDualVariables()`

# External Links
$(_doc_external("Tao/TaoGetDualVariables"))
"""
function TaoGetDualVariables(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetDualVariables, (petsclib, tao)))
end

@for_petsc function TaoGetDualVariables(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetDualVariables", "tao")
	DE_ = Ref{CVec}()
	DI_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetDualVariables, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{CVec}),
               tao, DE_, DI_,
              )

	DE = PetscVec(DE_[], petsclib; own = false)
	DI = PetscVec(DI_[], petsclib; own = false)

	return DE,DI
end 

"""
	ci::PetscVec = TaoGetEqualityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function used to compute equality constraints.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `ci`   - the vector to internally hold the constraint computation
- `func` - the bounds computation routine
- `ctx`  - the (optional) user-defined context

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `x`   - point to evaluate equality constraints
- `ci`  - vector of equality constraints evaluated at x
- `ctx` - the (optional) user-defined function context

Level: intermediate

See also: `Tao`, `TaoSolve()`, `TaoGetObjective()`, `TaoGetGradient()`, `TaoGetHessian()`, `TaoGetObjectiveAndGradient()`, `TaoGetInequalityConstraintsRoutine()`

# External Links
$(_doc_external("Tao/TaoGetEqualityConstraintsRoutine"))
"""
function TaoGetEqualityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetEqualityConstraintsRoutine, (petsclib, tao, noname)))
end

@for_petsc function TaoGetEqualityConstraintsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	ci_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetEqualityConstraintsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{Cvoid}),
               tao, ci_, noname,
              )

	ci = PetscVec(ci_[], petsclib; own = false)

	return ci
end 

"""
	fmin::PetscReal = TaoGetFunctionLowerBound(petsclib::PetscLibType, tao::AbstractTao) 
Gets the bound on the solution objective value.
When an approximate solution with an objective value below this number
has been found, the solver will terminate.

Not Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `fmin` - the minimum function value

Level: intermediate

See also: `Tao`, `TaoConvergedReason`, `TaoSetFunctionLowerBound()`

# External Links
$(_doc_external("Tao/TaoGetFunctionLowerBound"))
"""
function TaoGetFunctionLowerBound(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetFunctionLowerBound, (petsclib, tao)))
end

@for_petsc function TaoGetFunctionLowerBound(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetFunctionLowerBound", "tao")
	fmin_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetFunctionLowerBound, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, fmin_,
              )

	fmin = fmin_[]

	return fmin
end 

"""
	g::PetscVec = TaoGetGradient(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the gradient evaluation routine for the function being optimized

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `g`    - the vector to internally hold the gradient computation
- `func` - the gradient function
- `ctx`  - user-defined context for private data for the gradient evaluation routine

Calling sequence of `func`:
- `tao` - the optimizer
- `x`   - input vector
- `g`   - gradient value (output)
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetGradient()`

# External Links
$(_doc_external("Tao/TaoGetGradient"))
"""
function TaoGetGradient(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetGradient, (petsclib, tao, noname)))
end

@for_petsc function TaoGetGradient(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	g_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetGradient, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{Cvoid}),
               tao, g_, noname,
              )

	g = PetscVec(g_[], petsclib; own = false)

	return g
end 

"""
	M::PetscMat = TaoGetGradientNorm(petsclib::PetscLibType, tao::AbstractTao) 
Returns the matrix used to define the norm used for measuring the size of the gradient in some of the `Tao` algorithms

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `M` - gradient norm

Level: beginner

See also: `Tao`, `TaoSetGradientNorm()`, `TaoGradientNorm()`

# External Links
$(_doc_external("Tao/TaoGetGradientNorm"))
"""
function TaoGetGradientNorm(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetGradientNorm, (petsclib, tao)))
end

@for_petsc function TaoGetGradientNorm(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetGradientNorm", "tao")
	M_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetGradientNorm, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}),
               tao, M_,
              )

	M = PetscMat(M_[], petsclib; own = false)

	return M
end 

"""
	H::PetscMat,Hpre::PetscMat = TaoGetHessian(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function to compute the Hessian as well as the location to store the matrix.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `H`    - Matrix used for the hessian
- `Hpre` - Matrix that will be used to construct the preconditioner, can be the same as `H`
- `func` - Hessian evaluation routine
- `ctx`  - user-defined context for private data for the Hessian evaluation routine

Calling sequence of `func`:
- `tao`  - the `Tao`  context
- `x`    - input vector
- `H`    - Hessian matrix
- `Hpre` - matrix used to construct the preconditioner, usually the same as `H`
- `ctx`  - [optional] user-defined Hessian context

Level: beginner

See also: `Tao`, `TaoType`, `TaoGetObjective()`, `TaoGetGradient()`, `TaoGetObjectiveAndGradient()`, `TaoSetHessian()`, `TaoGetHessianMatrices()`

# External Links
$(_doc_external("Tao/TaoGetHessian"))
"""
function TaoGetHessian(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetHessian, (petsclib, tao, noname)))
end

@for_petsc function TaoGetHessian(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	H_ = Ref{CMat}()
	Hpre_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetHessian, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}, Ptr{CMat}, Ptr{Cvoid}),
               tao, H_, Hpre_, noname,
              )

	H = PetscMat(H_[], petsclib; own = false)
	Hpre = PetscMat(Hpre_[], petsclib; own = false)

	return H,Hpre
end 

"""
	H::PetscMat,Hpre::PetscMat = TaoGetHessianMatrices(petsclib::PetscLibType, tao::AbstractTao) 
Get the matrices that store the Hessian matrix and its (optional) approximation that is used to construct the preconditioner

Not collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `H`    - the Hessian matrix
- `Hpre` - approximation to the Hessian matrix used to construct the preconditioner (often `H`)

Level: intermediate

See also: `Tao`, `TaoType`, `TaoGetObjective()`, `TaoGetGradient()`, `TaoGetObjectiveAndGradient()`, `TaoSetHessian()`, `TaoGetHessian()`

# External Links
$(_doc_external("Tao/TaoGetHessianMatrices"))
"""
function TaoGetHessianMatrices(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetHessianMatrices, (petsclib, tao)))
end

@for_petsc function TaoGetHessianMatrices(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetHessianMatrices", "tao")
	H_ = Ref{CMat}()
	Hpre_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetHessianMatrices, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}, Ptr{CMat}),
               tao, H_, Hpre_,
              )

	H = PetscMat(H_[], petsclib; own = false)
	Hpre = PetscMat(Hpre_[], petsclib; own = false)

	return H,Hpre
end 

"""
	IL::PetscVec,IU::PetscVec = TaoGetInequalityBounds(petsclib::PetscLibType, tao::AbstractTao) 
Gets the upper and lower bounds set via `TaoSetInequalityBounds()`

Logically Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `IL` - vector of lower bounds
- `IU` - vector of upper bounds

Level: beginner

See also: `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetInequalityBounds()`

# External Links
$(_doc_external("Tao/TaoGetInequalityBounds"))
"""
function TaoGetInequalityBounds(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetInequalityBounds, (petsclib, tao)))
end

@for_petsc function TaoGetInequalityBounds(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetInequalityBounds", "tao")
	IL_ = Ref{CVec}()
	IU_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetInequalityBounds, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{CVec}),
               tao, IL_, IU_,
              )

	IL = PetscVec(IL_[], petsclib; own = false)
	IU = PetscVec(IU_[], petsclib; own = false)

	return IL,IU
end 

"""
	ci::PetscVec = TaoGetInequalityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function used to compute inequality constraints.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `ci`   - the vector to internally hold the constraint computation
- `func` - the bounds computation routine
- `ctx`  - the (optional) user-defined context

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `x`   - point to evaluate inequality constraints
- `ci`  - vector of inequality constraints evaluated at x
- `ctx` - the (optional) user-defined function context

Level: intermediate

See also: `Tao`, `TaoSolve()`, `TaoGetObjective()`, `TaoGetGradient()`, `TaoGetHessian()`, `TaoGetObjectiveAndGradient()`, `TaoGetEqualityConstraintsRoutine()`

# External Links
$(_doc_external("Tao/TaoGetInequalityConstraintsRoutine"))
"""
function TaoGetInequalityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetInequalityConstraintsRoutine, (petsclib, tao, noname)))
end

@for_petsc function TaoGetInequalityConstraintsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	ci_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetInequalityConstraintsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{Cvoid}),
               tao, ci_, noname,
              )

	ci = PetscVec(ci_[], petsclib; own = false)

	return ci
end 

"""
	radius::PetscReal = TaoGetInitialTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao) 
Gets the initial trust region radius.

Not Collective

Input Parameter:
- `tao` - a `Tao` optimization solver

Output Parameter:
- `radius` - the trust region radius

Level: intermediate

See also: `Tao`, `TaoSetInitialTrustRegionRadius()`, `TaoGetCurrentTrustRegionRadius()`, `TAONTR`

# External Links
$(_doc_external("Tao/TaoGetInitialTrustRegionRadius"))
"""
function TaoGetInitialTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetInitialTrustRegionRadius, (petsclib, tao)))
end

@for_petsc function TaoGetInitialTrustRegionRadius(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetInitialTrustRegionRadius", "tao")
	radius_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetInitialTrustRegionRadius, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, radius_,
              )

	radius = radius_[]

	return radius
end 

"""
	iter::PetscInt = TaoGetIterationNumber(petsclib::PetscLibType, tao::AbstractTao) 
Gets the number of `TaoSolve()` iterations completed
at this time.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `iter` - iteration number

See also: `Tao`, `TaoGetLinearSolveIterations()`, `TaoGetResidualNorm()`, `TaoGetObjective()`

# External Links
$(_doc_external("Tao/TaoGetIterationNumber"))
"""
function TaoGetIterationNumber(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetIterationNumber, (petsclib, tao)))
end

@for_petsc function TaoGetIterationNumber(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetIterationNumber", "tao")
	iter_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetIterationNumber, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, iter_,
              )

	iter = iter_[]

	return iter
end 

"""
	J::PetscMat,Jpre::PetscMat = TaoGetJacobianEqualityRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function used to compute equality constraint Jacobian.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `J`    - the matrix to internally hold the constraint computation
- `Jpre` - the matrix used to construct the preconditioner
- `func` - Jacobian evaluation routine
- `ctx`  - the (optional) user-defined context

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianEquality()`, `TaoSetJacobianEqualityRoutine()`

# External Links
$(_doc_external("Tao/TaoGetJacobianEqualityRoutine"))
"""
function TaoGetJacobianEqualityRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetJacobianEqualityRoutine, (petsclib, tao, noname)))
end

@for_petsc function TaoGetJacobianEqualityRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	J_ = Ref{CMat}()
	Jpre_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetJacobianEqualityRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}, Ptr{CMat}, Ptr{Cvoid}),
               tao, J_, Jpre_, noname,
              )

	J = PetscMat(J_[], petsclib; own = false)
	Jpre = PetscMat(Jpre_[], petsclib; own = false)

	return J,Jpre
end 

"""
	J::PetscMat,Jpre::PetscMat = TaoGetJacobianInequalityRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function used to compute inequality constraint Jacobian.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `J`    - the matrix to internally hold the constraint computation
- `Jpre` - the matrix used to construct the preconditioner
- `func` - Jacobian evaluation routine
- `ctx`  - the (optional) user-defined context

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianInequality()`, `TaoSetJacobianInequalityRoutine()`

# External Links
$(_doc_external("Tao/TaoGetJacobianInequalityRoutine"))
"""
function TaoGetJacobianInequalityRoutine(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetJacobianInequalityRoutine, (petsclib, tao, noname)))
end

@for_petsc function TaoGetJacobianInequalityRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	J_ = Ref{CMat}()
	Jpre_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetJacobianInequalityRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}, Ptr{CMat}, Ptr{Cvoid}),
               tao, J_, Jpre_, noname,
              )

	J = PetscMat(J_[], petsclib; own = false)
	Jpre = PetscMat(Jpre_[], petsclib; own = false)

	return J,Jpre
end 

"""
	ksp::KSP = TaoGetKSP(petsclib::PetscLibType, tao::AbstractTao) 
Gets the linear solver used by the optimization solver.

Not Collective

Input Parameter:
- `tao` - the `Tao` solver

Output Parameter:
- `ksp` - the `KSP` linear solver used in the optimization solver

Level: intermediate

See also: `Tao`, `KSP`

# External Links
$(_doc_external("Tao/TaoGetKSP"))
"""
function TaoGetKSP(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetKSP, (petsclib, tao)))
end

@for_petsc function TaoGetKSP(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetKSP", "tao")
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:TaoGetKSP, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CKSP}),
               tao, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	B::PetscMat = TaoGetLMVMMatrix(petsclib::PetscLibType, tao::AbstractTao) 
Returns a pointer to the internal LMVM matrix. Valid
only for quasi-Newton family of methods.

Input Parameter:
- `tao` - `Tao` solver context

Output Parameter:
- `B` - LMVM matrix

Level: advanced

See also: `TAOBQNLS`, `TAOBQNKLS`, `TAOBQNKTL`, `TAOBQNKTR`, `MATLMVM`, `TaoSetLMVMMatrix()`

# External Links
$(_doc_external("Tao/TaoGetLMVMMatrix"))
"""
function TaoGetLMVMMatrix(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetLMVMMatrix, (petsclib, tao)))
end

@for_petsc function TaoGetLMVMMatrix(petsclib::$UnionPetscLib, tao::AbstractTao )
	B_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetLMVMMatrix, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}),
               tao, B_,
              )

	B = PetscMat(B_[], petsclib; own = false)

	return B
end 

"""
	ls::TaoLineSearch = TaoGetLineSearch(petsclib::PetscLibType, tao::AbstractTao) 
Gets the line search used by the optimization solver.

Not Collective

Input Parameter:
- `tao` - the `Tao` solver

Output Parameter:
- `ls` - the line search used in the optimization solver

Level: intermediate

See also: `Tao`, `TaoLineSearch`, `TaoLineSearchType`

# External Links
$(_doc_external("Tao/TaoGetLineSearch"))
"""
function TaoGetLineSearch(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetLineSearch, (petsclib, tao)))
end

@for_petsc function TaoGetLineSearch(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetLineSearch", "tao")
	ls_ = Ref{TaoLineSearch}()

    @chk ccall(
               (:TaoGetLineSearch, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoLineSearch}),
               tao, ls_,
              )

	ls = ls_[]

	return ls
end 

"""
	lits::PetscInt = TaoGetLinearSolveIterations(petsclib::PetscLibType, tao::AbstractTao) 
Gets the total number of linear iterations
used by the `Tao` solver

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `lits` - number of linear iterations

Level: intermediate

See also: `Tao`, `TaoGetKSP()`

# External Links
$(_doc_external("Tao/TaoGetLinearSolveIterations"))
"""
function TaoGetLinearSolveIterations(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetLinearSolveIterations, (petsclib, tao)))
end

@for_petsc function TaoGetLinearSolveIterations(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetLinearSolveIterations", "tao")
	lits_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetLinearSolveIterations, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, lits_,
              )

	lits = lits_[]

	return lits
end 

"""
	nfcn::PetscInt = TaoGetMaximumFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao) 
Gets a maximum number of function evaluations allowed for a `TaoSolve()`

Logically Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `nfcn` - the maximum number of function evaluations

Level: intermediate

See also: `Tao`, `TaoSetMaximumFunctionEvaluations()`, `TaoGetMaximumIterations()`

# External Links
$(_doc_external("Tao/TaoGetMaximumFunctionEvaluations"))
"""
function TaoGetMaximumFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetMaximumFunctionEvaluations, (petsclib, tao)))
end

@for_petsc function TaoGetMaximumFunctionEvaluations(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetMaximumFunctionEvaluations", "tao")
	nfcn_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetMaximumFunctionEvaluations, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, nfcn_,
              )

	nfcn = nfcn_[]

	return nfcn
end 

"""
	maxits::PetscInt = TaoGetMaximumIterations(petsclib::PetscLibType, tao::AbstractTao) 
Gets a maximum number of iterates that will be used

Not Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `maxits` - the maximum number of iterates

Level: intermediate

See also: `Tao`, `TaoSetMaximumIterations()`, `TaoGetMaximumFunctionEvaluations()`

# External Links
$(_doc_external("Tao/TaoGetMaximumIterations"))
"""
function TaoGetMaximumIterations(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetMaximumIterations, (petsclib, tao)))
end

@for_petsc function TaoGetMaximumIterations(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetMaximumIterations", "tao")
	maxits_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetMaximumIterations, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, maxits_,
              )

	maxits = maxits_[]

	return maxits
end 

"""
	TaoGetObjective(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the function evaluation routine for the function to be minimized

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `func` - the objective function
- `ctx`  - the user-defined context for private data for the function evaluation

Calling sequence of `func`:
- `tao` - the optimizer
- `x`   - input vector
- `f`   - function value
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSetGradient()`, `TaoSetHessian()`, `TaoSetObjective()`

# External Links
$(_doc_external("Tao/TaoGetObjective"))
"""
function TaoGetObjective(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetObjective, (petsclib, tao, noname)))
end

@for_petsc function TaoGetObjective(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )

    @chk ccall(
               (:TaoGetObjective, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, noname,
              )


	return nothing
end 

"""
	g::PetscVec = TaoGetObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid}) 
Gets the combined objective function and gradient evaluation routine for the function to be optimized

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `g`    - the vector to internally hold the gradient computation
- `func` - the gradient function
- `ctx`  - user-defined context for private data for the gradient evaluation routine

Calling sequence of `func`:
- `tao` - the optimizer
- `x`   - input vector
- `f`   - objective value (output)
- `g`   - gradient value (output)
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSolve()`, `TaoSetObjective()`, `TaoSetGradient()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`

# External Links
$(_doc_external("Tao/TaoGetObjectiveAndGradient"))
"""
function TaoGetObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, noname::Ptr{Cvoid})
    throw(MethodError(TaoGetObjectiveAndGradient, (petsclib, tao, noname)))
end

@for_petsc function TaoGetObjectiveAndGradient(petsclib::$UnionPetscLib, tao::AbstractTao, noname::Ptr{Cvoid} )
	g_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetObjectiveAndGradient, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{Cvoid}),
               tao, g_, noname,
              )

	g = PetscVec(g_[], petsclib; own = false)

	return g
end 

"""
	p::String = TaoGetOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao) 
Gets the prefix used for searching for all
Tao options in the database

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `p` - pointer to the prefix string used is returned

Level: advanced

See also: `Tao`, `TaoSetFromOptions()`, `TaoSetOptionsPrefix()`, `TaoAppendOptionsPrefix()`

# External Links
$(_doc_external("Tao/TaoGetOptionsPrefix"))
"""
function TaoGetOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetOptionsPrefix, (petsclib, tao)))
end

@for_petsc function TaoGetOptionsPrefix(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetOptionsPrefix", "tao")
	p_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:TaoGetOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Ptr{Cchar}}),
               tao, p_,
              )

	p = p_[] == C_NULL ? "" : unsafe_string(p_[])

	return p
end 

"""
	recycle::PetscBool = TaoGetRecycleHistory(petsclib::PetscLibType, tao::AbstractTao) 
Retrieve the boolean flag for re-using iterate information
from the previous `TaoSolve()`. This feature is disabled by default.

Logically Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `recycle` - boolean flag

Level: intermediate

See also: `Tao`, `TaoSetRecycleHistory()`, `TAOBNCG`, `TAOBQNLS`, `TAOBQNKLS`, `TAOBQNKTR`, `TAOBQNKTL`

# External Links
$(_doc_external("Tao/TaoGetRecycleHistory"))
"""
function TaoGetRecycleHistory(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetRecycleHistory, (petsclib, tao)))
end

@for_petsc function TaoGetRecycleHistory(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetRecycleHistory", "tao")
	recycle_ = Ref{PetscBool}()

    @chk ccall(
               (:TaoGetRecycleHistory, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscBool}),
               tao, recycle_,
              )

	recycle = recycle_[]

	return recycle
end 

"""
	value::PetscReal = TaoGetResidualNorm(petsclib::PetscLibType, tao::AbstractTao) 
Gets the current value of the norm of the residual (gradient)
at this time.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `value` - the current value

Level: intermediate

See also: `Tao`, `TaoGetLinearSolveIterations()`, `TaoGetIterationNumber()`, `TaoGetObjective()`

# External Links
$(_doc_external("Tao/TaoGetResidualNorm"))
"""
function TaoGetResidualNorm(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetResidualNorm, (petsclib, tao)))
end

@for_petsc function TaoGetResidualNorm(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetResidualNorm", "tao")
	value_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetResidualNorm, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}),
               tao, value_,
              )

	value = value_[]

	return value
end 

"""
	X::PetscVec = TaoGetSolution(petsclib::PetscLibType, tao::AbstractTao) 
Returns the vector with the current solution from the `Tao` object

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `X` - the current solution

Level: intermediate

See also: `Tao`, `TaoSetSolution()`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoGetSolution"))
"""
function TaoGetSolution(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetSolution, (petsclib, tao)))
end

@for_petsc function TaoGetSolution(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetSolution", "tao")
	X_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetSolution, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}),
               tao, X_,
              )

	X = PetscVec(X_[], petsclib; own = false)

	return X
end 

"""
	its::PetscInt,f::PetscReal,gnorm::PetscReal,cnorm::PetscReal,xdiff::PetscReal,reason::TaoConvergedReason = TaoGetSolutionStatus(petsclib::PetscLibType, tao::AbstractTao) 
Get the current iterate, objective value,
residual, infeasibility, and termination from a `Tao` object

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `its`    - the current iterate number (>=0)
- `f`      - the current function value
- `gnorm`  - the square of the gradient norm, duality gap, or other measure indicating distance from optimality.
- `cnorm`  - the infeasibility of the current solution with regard to the constraints.
- `xdiff`  - the step length or trust region radius of the most recent iterate.
- `reason` - The termination reason, which can equal `TAO_CONTINUE_ITERATING`

Level: intermediate

See also: `TaoMonitor()`, `TaoGetConvergedReason()`

# External Links
$(_doc_external("Tao/TaoGetSolutionStatus"))
"""
function TaoGetSolutionStatus(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetSolutionStatus, (petsclib, tao)))
end

@for_petsc function TaoGetSolutionStatus(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetSolutionStatus", "tao")
	its_ = Ref{$PetscInt}()
	f_ = Ref{$PetscReal}()
	gnorm_ = Ref{$PetscReal}()
	cnorm_ = Ref{$PetscReal}()
	xdiff_ = Ref{$PetscReal}()
	reason_ = Ref{TaoConvergedReason}()

    @chk ccall(
               (:TaoGetSolutionStatus, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{TaoConvergedReason}),
               tao, its_, f_, gnorm_, cnorm_, xdiff_, reason_,
              )

	its = its_[]
	f = f_[]
	gnorm = gnorm_[]
	cnorm = cnorm_[]
	xdiff = xdiff_[]
	reason = reason_[]

	return its,f,gnorm,cnorm,xdiff,reason
end 

"""
	scale::PetscReal,term::TaoTerm,params::PetscVec,map::PetscMat = TaoGetTerm(petsclib::PetscLibType, tao::AbstractTao) 
Get the entire objective function of the `Tao` as a
single `TaoTerm` in the form \\alpha f(Ax; p), where \\alpha is a scaling
coefficient, f is a `TaoTerm`, A is an (optional) map and p are the parameters of f.

Not collective

Input Parameter:
- `tao` - a `Tao` context

Output Parameters:
- `scale`  - the scale of the term
- `term`   - a `TaoTerm` for the real-valued function defining the objective
- `params` - the vector of parameters for `term`, or `NULL` if no parameters were specified for `term`
- `map`    - a map from the solution space of `tao` to the solution space of `term`, if `NULL` then the map is the identity

Level: intermediate

See also: `Tao`, `TaoTerm`, `TAOTERMSUM`, `TaoAddTerm()`

# External Links
$(_doc_external("Tao/TaoGetTerm"))
"""
function TaoGetTerm(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetTerm, (petsclib, tao)))
end

@for_petsc function TaoGetTerm(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetTerm", "tao")
	scale_ = Ref{$PetscReal}()
	term_ = Ref{TaoTerm}()
	params_ = Ref{CVec}()
	map_ = Ref{CMat}()

    @chk ccall(
               (:TaoGetTerm, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}, Ptr{TaoTerm}, Ptr{CVec}, Ptr{CMat}),
               tao, scale_, term_, params_, map_,
              )

	scale = scale_[]
	term = term_[]
	params = PetscVec(params_[], petsclib; own = false)
	map = PetscMat(map_[], petsclib; own = false)

	return scale,term,params,map
end 

"""
	gatol::PetscReal,grtol::PetscReal,gttol::PetscReal = TaoGetTolerances(petsclib::PetscLibType, tao::AbstractTao) 
gets the current values of some tolerances used for the convergence testing of `TaoSolve()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `gatol` - stop if norm of gradient is less than this
- `grtol` - stop if relative norm of gradient is less than this
- `gttol` - stop if norm of gradient is reduced by a this factor

Level: intermediate

See also: `Tao`, `TaoSetTolerances()`

# External Links
$(_doc_external("Tao/TaoGetTolerances"))
"""
function TaoGetTolerances(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetTolerances, (petsclib, tao)))
end

@for_petsc function TaoGetTolerances(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetTolerances", "tao")
	gatol_ = Ref{$PetscReal}()
	grtol_ = Ref{$PetscReal}()
	gttol_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGetTolerances, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{$PetscReal}),
               tao, gatol_, grtol_, gttol_,
              )

	gatol = gatol_[]
	grtol = grtol_[]
	gttol = gttol_[]

	return gatol,grtol,gttol
end 

"""
	iter::PetscInt = TaoGetTotalIterationNumber(petsclib::PetscLibType, tao::AbstractTao) 
Gets the total number of `TaoSolve()` iterations
completed. This number keeps accumulating if multiple solves
are called with the `Tao` object.

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `iter` - number of iterations

Level: intermediate

See also: `Tao`, `TaoGetLinearSolveIterations()`

# External Links
$(_doc_external("Tao/TaoGetTotalIterationNumber"))
"""
function TaoGetTotalIterationNumber(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetTotalIterationNumber, (petsclib, tao)))
end

@for_petsc function TaoGetTotalIterationNumber(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetTotalIterationNumber", "tao")
	iter_ = Ref{$PetscInt}()

    @chk ccall(
               (:TaoGetTotalIterationNumber, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscInt}),
               tao, iter_,
              )

	iter = iter_[]

	return iter
end 

"""
	type::String = TaoGetType(petsclib::PetscLibType, tao::AbstractTao) 
Gets the current `TaoType` being used in the `Tao` object

Not Collective

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `type` - the `TaoType`

Level: intermediate

See also: `Tao`, `TaoType`, `TaoSetType()`, `PetscObjectTypeCompare()`, `PetscObjectTypeCompareAny()`

# External Links
$(_doc_external("Tao/TaoGetType"))
"""
function TaoGetType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetType, (petsclib, tao)))
end

@for_petsc function TaoGetType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetType", "tao")
	type_ = Ref{TaoType}()

    @chk ccall(
               (:TaoGetType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{TaoType}),
               tao, type_,
              )

	type = type_[] == C_NULL ? "" : unsafe_string(type_[])

	return type
end 

"""
	XL::PetscVec,XU::PetscVec = TaoGetVariableBounds(petsclib::PetscLibType, tao::AbstractTao) 
Gets the upper and lower bounds vectors set with `TaoSetVariableBounds()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameters:
- `XL` - vector of lower bounds
- `XU` - vector of upper bounds

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoGetVariableBounds"))
"""
function TaoGetVariableBounds(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoGetVariableBounds, (petsclib, tao)))
end

@for_petsc function TaoGetVariableBounds(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGetVariableBounds", "tao")
	XL_ = Ref{CVec}()
	XU_ = Ref{CVec}()

    @chk ccall(
               (:TaoGetVariableBounds, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CVec}, Ptr{CVec}),
               tao, XL_, XU_,
              )

	XL = PetscVec(XL_[], petsclib; own = false)
	XU = PetscVec(XU_[], petsclib; own = false)

	return XL,XU
end 

"""
	gnorm::PetscReal = TaoGradientNorm(petsclib::PetscLibType, tao::AbstractTao, gradient::AbstractPetscVec, type::NormType) 
Compute the norm using the `NormType`, the user has selected

Collective

Input Parameters:
- `tao`      - the `Tao` context
- `gradient` - the gradient
- `type`     - the norm type

Output Parameter:
- `gnorm` - the gradient norm

Level: advanced

See also: `Tao`, `TaoSetGradientNorm()`, `TaoGetGradientNorm()`

# External Links
$(_doc_external("Tao/TaoGradientNorm"))
"""
function TaoGradientNorm(petsclib::PetscLibType, tao::AbstractTao, gradient::AbstractPetscVec, type::NormType)
    throw(MethodError(TaoGradientNorm, (petsclib, tao, gradient, type)))
end

@for_petsc function TaoGradientNorm(petsclib::$UnionPetscLib, tao::AbstractTao, gradient::AbstractPetscVec, type::NormType )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoGradientNorm", "tao")
	gradient.ptr == C_NULL && throw_null_handle(gradient, "TaoGradientNorm", "gradient")
	gnorm_ = Ref{$PetscReal}()

    @chk ccall(
               (:TaoGradientNorm, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, NormType, Ptr{$PetscReal}),
               tao, gradient, type, gnorm_,
              )

	gnorm = gnorm_[]

	return gnorm
end 

"""
	TaoInitializePackage(petsclib::PetscLibType) 
This function sets up PETSc to use the Tao
package.  When using static or shared libraries, this function is called from the
first entry to `TaoCreate()`; when using shared or static libraries, it is called
from PetscDLLibraryRegister_tao()

Level: developer

See also: `TaoCreate()`, `TaoFinalizePackage()`, `TaoRegister()`, `TaoRegisterAll()`

# External Links
$(_doc_external("Sys/TaoInitializePackage"))
"""
function TaoInitializePackage(petsclib::PetscLibType)
    throw(MethodError(TaoInitializePackage, (petsclib, )))
end

@for_petsc function TaoInitializePackage(petsclib::$UnionPetscLib)

    @chk ccall(
               (:TaoInitializePackage, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	flg::PetscBool = TaoIsGradientDefined(petsclib::PetscLibType, tao::AbstractTao) 
Checks to see if the user has
declared a gradient-only routine.  Useful for determining when
it is appropriate to call `TaoComputeGradient()` or
`TaoComputeObjectiveAndGradient()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `flg` - `PETSC_TRUE` if the objective `TaoTerm` has this routine, `PETSC_FALSE` otherwise

Level: developer

See also: `TaoSetGradient()`, `TaoIsObjectiveDefined()`, `TaoIsObjectiveAndGradientDefined()`

# External Links
$(_doc_external("Tao/TaoIsGradientDefined"))
"""
function TaoIsGradientDefined(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoIsGradientDefined, (petsclib, tao)))
end

@for_petsc function TaoIsGradientDefined(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoIsGradientDefined", "tao")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:TaoIsGradientDefined, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscBool}),
               tao, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = TaoIsObjectiveAndGradientDefined(petsclib::PetscLibType, tao::AbstractTao) 
Checks to see if the user has
declared a joint objective/gradient routine.  Useful for determining when
it is appropriate to call `TaoComputeObjectiveAndGradient()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `flg` - `PETSC_TRUE` if the objective `TaoTerm` has this routine `PETSC_FALSE` otherwise

Level: developer

See also: `TaoSetObjectiveAndGradient()`, `TaoIsObjectiveDefined()`, `TaoIsGradientDefined()`

# External Links
$(_doc_external("Tao/TaoIsObjectiveAndGradientDefined"))
"""
function TaoIsObjectiveAndGradientDefined(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoIsObjectiveAndGradientDefined, (petsclib, tao)))
end

@for_petsc function TaoIsObjectiveAndGradientDefined(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoIsObjectiveAndGradientDefined", "tao")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:TaoIsObjectiveAndGradientDefined, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscBool}),
               tao, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	flg::PetscBool = TaoIsObjectiveDefined(petsclib::PetscLibType, tao::AbstractTao) 
Checks to see if the user has
declared an objective-only routine.  Useful for determining when
it is appropriate to call `TaoComputeObjective()` or
`TaoComputeObjectiveAndGradient()`

Not Collective

Input Parameter:
- `tao` - the `Tao` context

Output Parameter:
- `flg` - `PETSC_TRUE` if the `Tao` has this routine `PETSC_FALSE` otherwise

Level: developer

See also: `Tao`, `TaoSetObjective()`, `TaoIsGradientDefined()`, `TaoIsObjectiveAndGradientDefined()`

# External Links
$(_doc_external("Tao/TaoIsObjectiveDefined"))
"""
function TaoIsObjectiveDefined(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoIsObjectiveDefined, (petsclib, tao)))
end

@for_petsc function TaoIsObjectiveDefined(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoIsObjectiveDefined", "tao")
	flg_ = Ref{PetscBool}()

    @chk ccall(
               (:TaoIsObjectiveDefined, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscBool}),
               tao, flg_,
              )

	flg = flg_[]

	return flg
end 

"""
	TaoKSPSetUseEW(petsclib::PetscLibType, tao::AbstractTao, flag::PetscBool) 
Sets `SNES` to use Eisenstat-Walker method {cite}`ew96` for computing relative tolerance for linear solvers.

Logically Collective

Input Parameters:
- `tao`  - Tao context
- `flag` - `PETSC_TRUE` or `PETSC_FALSE`

Level: advanced

See also: `Tao`, `SNESKSPSetUseEW()`

# External Links
$(_doc_external("Tao/TaoKSPSetUseEW"))
"""
function TaoKSPSetUseEW(petsclib::PetscLibType, tao::AbstractTao, flag::PetscBool)
    throw(MethodError(TaoKSPSetUseEW, (petsclib, tao, flag)))
end

@for_petsc function TaoKSPSetUseEW(petsclib::$UnionPetscLib, tao::AbstractTao, flag::PetscBool )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoKSPSetUseEW", "tao")

    @chk ccall(
               (:TaoKSPSetUseEW, $petsc_library),
               PetscErrorCode,
               (CTao, PetscBool),
               tao, flag,
              )


	return nothing
end 

"""
	H0::PetscMat = TaoLMVMGetH0(petsclib::PetscLibType, tao::AbstractTao) 
Get the matrix object for the QN initial Hessian

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `H0` - `Mat` object for the initial Hessian

Level: advanced

See also: `Tao`, `TAOLMVM`, `TAOBLMVM`, `TaoLMVMSetH0()`, `TaoLMVMGetH0KSP()`

# External Links
$(_doc_external("Tao/TaoLMVMGetH0"))
"""
function TaoLMVMGetH0(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoLMVMGetH0, (petsclib, tao)))
end

@for_petsc function TaoLMVMGetH0(petsclib::$UnionPetscLib, tao::AbstractTao )
	H0_ = Ref{CMat}()

    @chk ccall(
               (:TaoLMVMGetH0, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CMat}),
               tao, H0_,
              )

	H0 = PetscMat(H0_[], petsclib; own = false)

	return H0
end 

"""
	ksp::KSP = TaoLMVMGetH0KSP(petsclib::PetscLibType, tao::AbstractTao) 
Get the iterative solver for applying the inverse of the QN initial Hessian

Input Parameter:
- `tao` - the `Tao` solver context

Output Parameter:
- `ksp` - `KSP` solver context for the initial Hessian

Level: advanced

See also: `Tao`, `TAOLMVM`, `TAOBLMVM`, `TaoLMVMGetH0()`

# External Links
$(_doc_external("Tao/TaoLMVMGetH0KSP"))
"""
function TaoLMVMGetH0KSP(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoLMVMGetH0KSP, (petsclib, tao)))
end

@for_petsc function TaoLMVMGetH0KSP(petsclib::$UnionPetscLib, tao::AbstractTao )
	ksp_ = Ref{CKSP}()

    @chk ccall(
               (:TaoLMVMGetH0KSP, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{CKSP}),
               tao, ksp_,
              )

	ksp = KSP(ksp_[], petsclib; own = false)

	return ksp
end 

"""
	TaoLMVMRecycle(petsclib::PetscLibType, tao::AbstractTao, flg::PetscBool) 
Enable/disable recycling of the QN history between subsequent `TaoSolve()` calls.

Input Parameters:
- `tao` - the `Tao` solver context
- `flg` - Boolean flag for recycling (`PETSC_TRUE` or `PETSC_FALSE`)

Level: intermediate

See also: `Tao`, `TAOLMVM`, `TAOBLMVM`

# External Links
$(_doc_external("Tao/TaoLMVMRecycle"))
"""
function TaoLMVMRecycle(petsclib::PetscLibType, tao::AbstractTao, flg::PetscBool)
    throw(MethodError(TaoLMVMRecycle, (petsclib, tao, flg)))
end

@for_petsc function TaoLMVMRecycle(petsclib::$UnionPetscLib, tao::AbstractTao, flg::PetscBool )

    @chk ccall(
               (:TaoLMVMRecycle, $petsc_library),
               PetscErrorCode,
               (CTao, PetscBool),
               tao, flg,
              )


	return nothing
end 

"""
	TaoLMVMSetH0(petsclib::PetscLibType, tao::AbstractTao, H0::AbstractPetscMat) 
Set the initial Hessian for the QN approximation

Input Parameters:
- `tao` - the `Tao` solver context
- `H0`  - `Mat` object for the initial Hessian

Level: advanced

See also: `Tao`, `TAOLMVM`, `TAOBLMVM`, `TaoLMVMGetH0()`, `TaoLMVMGetH0KSP()`

# External Links
$(_doc_external("Tao/TaoLMVMSetH0"))
"""
function TaoLMVMSetH0(petsclib::PetscLibType, tao::AbstractTao, H0::AbstractPetscMat)
    throw(MethodError(TaoLMVMSetH0, (petsclib, tao, H0)))
end

@for_petsc function TaoLMVMSetH0(petsclib::$UnionPetscLib, tao::AbstractTao, H0::AbstractPetscMat )

    @chk ccall(
               (:TaoLMVMSetH0, $petsc_library),
               PetscErrorCode,
               (CTao, CMat),
               tao, H0,
              )


	return nothing
end 

"""
	Msub::PetscMat = TaoMatGetSubMat(petsclib::PetscLibType, M::AbstractPetscMat, is::AbstractIS, v1::AbstractPetscVec, subset_type::TaoSubsetType) 
Gets a submatrix using the `IS`

Input Parameters:
- `M`           - the full matrix (`n x n`)
- `is`          - the index set for the submatrix (both row and column index sets need to be the same)
- `v1`          - work vector of dimension n, needed for `TAO_SUBSET_MASK` option
- `subset_type` - the method `Tao` is using for subsetting

Output Parameter:
- `Msub` - the submatrix

Level: developer

See also: `TaoVecGetSubVec()`, `TaoSubsetType`

# External Links
$(_doc_external("Tao/TaoMatGetSubMat"))
"""
function TaoMatGetSubMat(petsclib::PetscLibType, M::AbstractPetscMat, is::AbstractIS, v1::AbstractPetscVec, subset_type::TaoSubsetType)
    throw(MethodError(TaoMatGetSubMat, (petsclib, M, is, v1, subset_type)))
end

@for_petsc function TaoMatGetSubMat(petsclib::$UnionPetscLib, M::AbstractPetscMat, is::AbstractIS, v1::AbstractPetscVec, subset_type::TaoSubsetType )
	M.ptr == C_NULL && throw_null_handle(M, "TaoMatGetSubMat", "M")
	is.ptr == C_NULL && throw_null_handle(is, "TaoMatGetSubMat", "is")
	Msub_ = Ref{CMat}()

    @chk ccall(
               (:TaoMatGetSubMat, $petsc_library),
               PetscErrorCode,
               (CMat, CIS, CVec, TaoSubsetType, Ptr{CMat}),
               M, is, v1, subset_type, Msub_,
              )

	Msub = PetscMat(Msub_[], petsclib)

	return Msub
end 

"""
	TaoMonitor(petsclib::PetscLibType, tao::AbstractTao, its::PetscInt, f::PetscReal, res::PetscReal, cnorm::PetscReal, steplength::PetscReal) 
Monitor the solver and the current solution.  This
routine will record the iteration number and residual statistics,
and call any monitors specified by the user.

Input Parameters:
- `tao`        - the `Tao` context
- `its`        - the current iterate number (>=0)
- `f`          - the current objective function value
- `res`        - the gradient norm, square root of the duality gap, or other measure indicating distance from optimality.  This measure will be recorded and
used for some termination tests.
- `cnorm`      - the infeasibility of the current solution with regard to the constraints.
- `steplength` - multiple of the step direction added to the previous iterate.

Options Database Key:
- `-tao_monitor` - Use the default monitor, which prints statistics to standard output

Level: developer

See also: `Tao`, `TaoGetConvergedReason()`, `TaoMonitorDefault()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitor"))
"""
function TaoMonitor(petsclib::PetscLibType, tao::AbstractTao, its::Integer, f::Real, res::Real, cnorm::Real, steplength::Real)
    throw(MethodError(TaoMonitor, (petsclib, tao, its, f, res, cnorm, steplength)))
end

@for_petsc function TaoMonitor(petsclib::$UnionPetscLib, tao::AbstractTao, its::$PetscInt, f::$PetscReal, res::$PetscReal, cnorm::$PetscReal, steplength::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitor", "tao")

    @chk ccall(
               (:TaoMonitor, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscInt, $PetscReal, $PetscReal, $PetscReal, $PetscReal),
               tao, its, f, res, cnorm, steplength,
              )


	return nothing
end 

"""
	TaoMonitorCancel(petsclib::PetscLibType, tao::AbstractTao) 
Clears all the monitor functions for a `Tao` object.

Logically Collective

Input Parameter:
- `tao` - the `Tao` solver context

Options Database Key:
- `-tao_monitor_cancel` - cancels all monitors that have been hardwired
into a code by calls to `TaoMonitorSet()`, but does not cancel those
set via the options database

Level: advanced

See also: `Tao`, `TaoMonitorDefault()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorCancel"))
"""
function TaoMonitorCancel(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoMonitorCancel, (petsclib, tao)))
end

@for_petsc function TaoMonitorCancel(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorCancel", "tao")

    @chk ccall(
               (:TaoMonitorCancel, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoMonitorConstraintNorm(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
same as `TaoMonitorDefault()` except
it prints the norm of the constraint function.

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_constraint_norm` - monitor the constraints

Level: advanced

See also: `Tao`, `TaoMonitorDefault()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorConstraintNorm"))
"""
function TaoMonitorConstraintNorm(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorConstraintNorm, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorConstraintNorm(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorConstraintNorm", "tao")

    @chk ccall(
               (:TaoMonitorConstraintNorm, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorDefault(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Default routine for monitoring progress of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor` - turn on default monitoring

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorDefault"))
"""
function TaoMonitorDefault(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorDefault, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorDefault(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorDefault", "tao")

    @chk ccall(
               (:TaoMonitorDefault, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorDefaultShort(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Routine for monitoring progress of `TaoSolve()` that displays fewer digits than `TaoMonitorDefault()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_short` - turn on default short monitoring

Level: advanced

See also: `Tao`, `TaoMonitorDefault()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorDefaultShort"))
"""
function TaoMonitorDefaultShort(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorDefaultShort, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorDefaultShort(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorDefaultShort", "tao")

    @chk ccall(
               (:TaoMonitorDefaultShort, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorGlobalization(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Default routine for monitoring progress of `TaoSolve()` with extra detail on the globalization method.

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_globalization` - turn on monitoring with globalization information

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorGlobalization"))
"""
function TaoMonitorGlobalization(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorGlobalization, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorGlobalization(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorGlobalization", "tao")

    @chk ccall(
               (:TaoMonitorGlobalization, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorGradient(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Views the gradient at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_gradient` - view the gradient at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorGradient"))
"""
function TaoMonitorGradient(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorGradient, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorGradient(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorGradient", "tao")

    @chk ccall(
               (:TaoMonitorGradient, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorGradientDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid}) 
Plots the gradient at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `ctx` - `PetscViewer` context

Options Database Key:
- `-tao_monitor_gradient_draw` - draw the gradient at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorGradient()`, `TaoMonitorSet()`, `TaoMonitorSolutionDraw()`

# External Links
$(_doc_external("Tao/TaoMonitorGradientDraw"))
"""
function TaoMonitorGradientDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid})
    throw(MethodError(TaoMonitorGradientDraw, (petsclib, tao, ctx)))
end

@for_petsc function TaoMonitorGradientDraw(petsclib::$UnionPetscLib, tao::AbstractTao, ctx::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorGradientDraw", "tao")

    @chk ccall(
               (:TaoMonitorGradientDraw, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx,
              )


	return nothing
end 

"""
	TaoMonitorResidual(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Views the least-squares residual at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_ls_residual` - view the residual at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorResidual"))
"""
function TaoMonitorResidual(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorResidual, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorResidual(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorResidual", "tao")

    @chk ccall(
               (:TaoMonitorResidual, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorSet(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}, dest::Ptr{Cvoid}) 
Sets an additional function that is to be used at every
iteration of the solver to display the iteration's
progress.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` solver context
- `func` - monitoring routine
- `ctx`  - [optional] user-defined context for private data for the monitor routine (may be `NULL`)
- `dest` - [optional] function to destroy the context when the `Tao` is destroyed, see `PetscCtxDestroyFn` for the calling sequence

Calling sequence of `func`:
- `tao` - the `Tao` solver context
- `ctx` - [optional] monitoring context

Level: intermediate

See also: `Tao`, `TaoSolve()`, `TaoMonitorDefault()`, `TaoMonitorCancel()`, `TaoView()`, `PetscCtxDestroyFn`

# External Links
$(_doc_external("Tao/TaoMonitorSet"))
"""
function TaoMonitorSet(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}, dest::Ptr{Cvoid})
    throw(MethodError(TaoMonitorSet, (petsclib, tao, func, ctx, dest)))
end

@for_petsc function TaoMonitorSet(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}, dest::Ptr{Cvoid} )

    @chk ccall(
               (:TaoMonitorSet, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}, Ptr{Cvoid}),
               tao, func, ctx, dest,
              )


	return nothing
end 

"""
	TaoMonitorSetFromOptions(petsclib::PetscLibType, tao::AbstractTao, name::String, help::String, manual::String, monitor::external) 
Sets a monitor function and viewer appropriate for the type indicated by the user

Collective

Input Parameters:
- `tao`     - `Tao` object you wish to monitor
- `name`    - the monitor type one is seeking
- `help`    - message indicating what monitoring is done
- `manual`  - manual page for the monitor
- `monitor` - the monitor function, this must use a `PetscViewerFormat` as its context

Level: developer

See also: `Tao`, `TaoMonitorSet()`, `PetscOptionsCreateViewer()`, `PetscOptionsGetReal()`, `PetscOptionsHasName()`, `PetscOptionsGetString()`,
`PetscOptionsGetIntArray()`, `PetscOptionsGetRealArray()`, `PetscOptionsBool()`,
`PetscOptionsInt()`, `PetscOptionsString()`, `PetscOptionsReal()`,
`PetscOptionsName()`, `PetscOptionsBegin()`, `PetscOptionsEnd()`, `PetscOptionsHeadBegin()`,
`PetscOptionsStringArray()`, `PetscOptionsRealArray()`, `PetscOptionsScalar()`,
`PetscOptionsBoolGroupBegin()`, `PetscOptionsBoolGroup()`, `PetscOptionsBoolGroupEnd()`,
`PetscOptionsFList()`, `PetscOptionsEList()`

# External Links
$(_doc_external("Tao/TaoMonitorSetFromOptions"))
"""
function TaoMonitorSetFromOptions(petsclib::PetscLibType, tao::AbstractTao, name::String, help::String, manual::String, monitor::external)
    throw(MethodError(TaoMonitorSetFromOptions, (petsclib, tao, name, help, manual, monitor)))
end

@for_petsc function TaoMonitorSetFromOptions(petsclib::$UnionPetscLib, tao::AbstractTao, name::String, help::String, manual::String, monitor::external )

    @chk ccall(
               (:TaoMonitorSetFromOptions, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cchar}, Ptr{Cchar}, Ptr{Cchar}, external),
               tao, name, help, manual, monitor,
              )


	return nothing
end 

"""
	TaoMonitorSolution(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Views the solution at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_solution` - view the solution

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorSolution"))
"""
function TaoMonitorSolution(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorSolution, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorSolution(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorSolution", "tao")

    @chk ccall(
               (:TaoMonitorSolution, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorSolutionDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid}) 
Plots the solution at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `ctx` - `TaoMonitorDraw` context

Options Database Key:
- `-tao_monitor_solution_draw` - draw the solution at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorSolution()`, `TaoMonitorSet()`, `TaoMonitorGradientDraw()`, `TaoMonitorDrawCtxCreate()`,
`TaoMonitorDrawCtxDestroy()`

# External Links
$(_doc_external("Tao/TaoMonitorSolutionDraw"))
"""
function TaoMonitorSolutionDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid})
    throw(MethodError(TaoMonitorSolutionDraw, (petsclib, tao, ctx)))
end

@for_petsc function TaoMonitorSolutionDraw(petsclib::$UnionPetscLib, tao::AbstractTao, ctx::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorSolutionDraw", "tao")

    @chk ccall(
               (:TaoMonitorSolutionDraw, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx,
              )


	return nothing
end 

"""
	TaoMonitorStep(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat}) 
Views the step-direction at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `vf`  - `PetscViewerAndFormat` context

Options Database Key:
- `-tao_monitor_step` - view the step vector at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorDefaultShort()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoMonitorStep"))
"""
function TaoMonitorStep(petsclib::PetscLibType, tao::AbstractTao, vf::Vector{PetscViewerAndFormat})
    throw(MethodError(TaoMonitorStep, (petsclib, tao, vf)))
end

@for_petsc function TaoMonitorStep(petsclib::$UnionPetscLib, tao::AbstractTao, vf::Vector{PetscViewerAndFormat} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorStep", "tao")

    @chk ccall(
               (:TaoMonitorStep, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{PetscViewerAndFormat}),
               tao, vf,
              )


	return nothing
end 

"""
	TaoMonitorStepDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid}) 
Plots the step direction at each iteration of `TaoSolve()`

Collective

Input Parameters:
- `tao` - the `Tao` context
- `ctx` - the `PetscViewer` context

Options Database Key:
- `-tao_monitor_step_draw` - draw the step direction at each iteration

Level: advanced

See also: `Tao`, `TaoMonitorSet()`, `TaoMonitorSolutionDraw`

# External Links
$(_doc_external("Tao/TaoMonitorStepDraw"))
"""
function TaoMonitorStepDraw(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid})
    throw(MethodError(TaoMonitorStepDraw, (petsclib, tao, ctx)))
end

@for_petsc function TaoMonitorStepDraw(petsclib::$UnionPetscLib, tao::AbstractTao, ctx::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoMonitorStepDraw", "tao")

    @chk ccall(
               (:TaoMonitorStepDraw, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx,
              )


	return nothing
end 

"""
	TaoParametersInitialize(petsclib::PetscLibType, tao::AbstractTao) 
Sets all the parameters in `tao` to their default value (when `TaoCreate()` was called) if they
currently contain default values. Default values are the parameter values when the object's type is set.

Collective

Input Parameter:
- `tao` - the `Tao` object

Level: developer

See also: `Tao`, `TaoSolve()`, `TaoDestroy()`,
`PetscObjectParameterSetDefault()`

# External Links
$(_doc_external("Tao/TaoParametersInitialize"))
"""
function TaoParametersInitialize(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoParametersInitialize, (petsclib, tao)))
end

@for_petsc function TaoParametersInitialize(petsclib::$UnionPetscLib, tao::AbstractTao )

    @chk ccall(
               (:TaoParametersInitialize, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	pyname::String = TaoPythonGetType(petsclib::PetscLibType, tao::AbstractTao) 
Get the type of a `Tao` object implemented in Python.

Not Collective

Input Parameter:
- `tao`  - the optimization solver (`Tao`) context.

Output Parameter:
- `pyname`  - full dotted Python name [package].module[.{class|function}]

Level: intermediate

See also: `TaoCreate()`, `TaoSetType()`, `TAOPYTHON`, `PetscPythonInitialize()`, `TaoPythonSetType()`

# External Links
$(_doc_external("Tao/TaoPythonGetType"))
"""
function TaoPythonGetType(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoPythonGetType, (petsclib, tao)))
end

@for_petsc function TaoPythonGetType(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoPythonGetType", "tao")
	pyname_ = Ref{Ptr{Cchar}}()

    @chk ccall(
               (:TaoPythonGetType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Ptr{Cchar}}),
               tao, pyname_,
              )

	pyname = pyname_[] == C_NULL ? "" : unsafe_string(pyname_[])

	return pyname
end 

"""
	TaoPythonSetType(petsclib::PetscLibType, tao::AbstractTao, pyname::String) 
Initialize a `Tao` object implemented in Python.

Collective

Input Parameters:
- `tao`  - the optimization solver (`Tao`) context.
- `pyname`  - full dotted Python name [package].module[.{class|function}]

Options Database Key:
- `-tao_python_type pyname`  - python class

Level: intermediate

See also: `TaoCreate()`, `TaoSetType()`, `TAOPYTHON`, `PetscPythonInitialize()`

# External Links
$(_doc_external("Tao/TaoPythonSetType"))
"""
function TaoPythonSetType(petsclib::PetscLibType, tao::AbstractTao, pyname::String)
    throw(MethodError(TaoPythonSetType, (petsclib, tao, pyname)))
end

@for_petsc function TaoPythonSetType(petsclib::$UnionPetscLib, tao::AbstractTao, pyname::String )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoPythonSetType", "tao")

    @chk ccall(
               (:TaoPythonSetType, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cchar}),
               tao, pyname,
              )


	return nothing
end 

"""
	TaoRegister(petsclib::PetscLibType, sname::String, func::external) 
Adds a method to the Tao package for minimization.

Not Collective, No Fortran Support

Input Parameters:
- `sname` - name of a new user-defined solver
- `func`  - routine to create `TaoType` specific method context

Calling sequence of `func`:
- `tao` - the `Tao` object to be created

See also: `Tao`, `TaoSetType()`, `TaoRegisterAll()`, `TaoRegisterDestroy()`

# External Links
$(_doc_external("Tao/TaoRegister"))
"""
function TaoRegister(petsclib::PetscLibType, sname::String, func::external)
    throw(MethodError(TaoRegister, (petsclib, sname, func)))
end

@for_petsc function TaoRegister(petsclib::$UnionPetscLib, sname::String, func::external )

    @chk ccall(
               (:TaoRegister, $petsc_library),
               PetscErrorCode,
               (Ptr{Cchar}, external),
               sname, func,
              )


	return nothing
end 

"""
	TaoRegisterDestroy(petsclib::PetscLibType) 
Frees the list of minimization solvers that were
registered by `TaoRegister()`.

Not Collective

Level: advanced

See also: `Tao`, `TaoRegisterAll()`, `TaoRegister()`

# External Links
$(_doc_external("Tao/TaoRegisterDestroy"))
"""
function TaoRegisterDestroy(petsclib::PetscLibType)
    throw(MethodError(TaoRegisterDestroy, (petsclib, )))
end

@for_petsc function TaoRegisterDestroy(petsclib::$UnionPetscLib)

    @chk ccall(
               (:TaoRegisterDestroy, $petsc_library),
               PetscErrorCode,
               (),
              )


	return nothing
end 

"""
	TaoResetStatistics(petsclib::PetscLibType, tao::AbstractTao) 
Initialize the statistics collected by the `Tao` object.
These statistics include the iteration number, residual norms, and convergence status.
This routine gets called before solving each optimization problem.

Collective

Input Parameter:
- `tao` - the `Tao` context

Level: developer

See also: `Tao`, `TaoCreate()`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoResetStatistics"))
"""
function TaoResetStatistics(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoResetStatistics, (petsclib, tao)))
end

@for_petsc function TaoResetStatistics(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoResetStatistics", "tao")

    @chk ccall(
               (:TaoResetStatistics, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoSetApplicationContext(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid}) 
Sets the optional user-defined context for a `Tao` solver that can be accessed later, for example in the
`Tao` callback functions with `TaoGetApplicationContext()`

Logically Collective

Input Parameters:
- `tao` - the `Tao` context
- `ctx` - the application context

Level: intermediate

See also: `Tao`, `TaoGetApplicationContext()`

# External Links
$(_doc_external("Tao/TaoSetApplicationContext"))
"""
function TaoSetApplicationContext(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetApplicationContext, (petsclib, tao, ctx)))
end

@for_petsc function TaoSetApplicationContext(petsclib::$UnionPetscLib, tao::AbstractTao, ctx::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetApplicationContext", "tao")

    @chk ccall(
               (:TaoSetApplicationContext, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx,
              )


	return nothing
end 

"""
	TaoSetConstraintTolerances(petsclib::PetscLibType, tao::AbstractTao, catol::PetscReal, crtol::PetscReal) 
Sets constraint tolerance parameters used in `TaoSolve()` convergence tests

Logically Collective

Input Parameters:
- `tao`   - the `Tao` context
- `catol` - absolute constraint tolerance, constraint norm must be less than `catol` for used for `gatol` convergence criteria
- `crtol` - relative constraint tolerance, constraint norm must be less than `crtol` for used for `gatol`, `gttol` convergence criteria

Options Database Keys:
- `-tao_catol catol` - Sets catol
- `-tao_crtol crtol` - Sets crtol

Level: intermediate

See also: `Tao`, `TaoConvergedReason`, `TaoGetTolerances()`, `TaoGetConstraintTolerances()`, `TaoSetTolerances()`

# External Links
$(_doc_external("Tao/TaoSetConstraintTolerances"))
"""
function TaoSetConstraintTolerances(petsclib::PetscLibType, tao::AbstractTao, catol::Real, crtol::Real)
    throw(MethodError(TaoSetConstraintTolerances, (petsclib, tao, catol, crtol)))
end

@for_petsc function TaoSetConstraintTolerances(petsclib::$UnionPetscLib, tao::AbstractTao, catol::$PetscReal, crtol::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetConstraintTolerances", "tao")

    @chk ccall(
               (:TaoSetConstraintTolerances, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal, $PetscReal),
               tao, catol, crtol,
              )


	return nothing
end 

"""
	TaoSetConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, c::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets a function to be used to compute constraints.  Tao only handles constraints under certain conditions, see for details

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `c`    - A vector that will be used to store constraint evaluation
- `func` - the bounds computation routine
- `ctx`  - [optional] user-defined context for private data for the constraints computation (may be `NULL`)

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `x`   - point to evaluate constraints
- `c`   - vector constraints evaluated at `x`
- `ctx` - the (optional) user-defined function context

Level: intermediate

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetVariablevBounds()`

# External Links
$(_doc_external("Tao/TaoSetConstraintsRoutine"))
"""
function TaoSetConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, c::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetConstraintsRoutine, (petsclib, tao, c, func, ctx)))
end

@for_petsc function TaoSetConstraintsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, c::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetConstraintsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, c, func, ctx,
              )


	return nothing
end 

"""
	TaoSetConvergedReason(petsclib::PetscLibType, tao::AbstractTao, reason::TaoConvergedReason) 
Sets the termination flag on a `Tao` object

Logically Collective

Input Parameters:
- `tao`    - the `Tao` context
- `reason` - the `TaoConvergedReason`

Level: intermediate

See also: `Tao`, `TaoConvergedReason`

# External Links
$(_doc_external("Tao/TaoSetConvergedReason"))
"""
function TaoSetConvergedReason(petsclib::PetscLibType, tao::AbstractTao, reason::TaoConvergedReason)
    throw(MethodError(TaoSetConvergedReason, (petsclib, tao, reason)))
end

@for_petsc function TaoSetConvergedReason(petsclib::$UnionPetscLib, tao::AbstractTao, reason::TaoConvergedReason )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetConvergedReason", "tao")

    @chk ccall(
               (:TaoSetConvergedReason, $petsc_library),
               PetscErrorCode,
               (CTao, TaoConvergedReason),
               tao, reason,
              )


	return nothing
end 

"""
	TaoSetConvergenceHistory(petsclib::PetscLibType, tao::AbstractTao, obj::Vector{PetscReal}, resid::Vector{PetscReal}, cnorm::Vector{PetscReal}, lits::Vector{PetscInt}, na::PetscInt, reset::PetscBool) 
Sets the array used to hold the convergence history.

Logically Collective

Input Parameters:
- `tao`   - the `Tao` solver context
- `obj`   - array to hold objective value history
- `resid` - array to hold residual history
- `cnorm` - array to hold constraint violation history
- `lits`  - integer array holds the number of linear iterations for each Tao iteration
- `na`    - size of `obj`, `resid`, and `cnorm`
- `reset` - `PETSC_TRUE` indicates each new minimization resets the history counter to zero,
else it continues storing new values for new minimizations after the old ones

Level: intermediate

See also: `TaoGetConvergenceHistory()`

# External Links
$(_doc_external("Tao/TaoSetConvergenceHistory"))
"""
function TaoSetConvergenceHistory(petsclib::PetscLibType, tao::AbstractTao, obj::AbstractVector{<:Number}, resid::AbstractVector{<:Number}, cnorm::AbstractVector{<:Number}, lits::AbstractVector{<:Number}, na::Integer, reset::PetscBool)
    throw(MethodError(TaoSetConvergenceHistory, (petsclib, tao, obj, resid, cnorm, lits, na, reset)))
end

@for_petsc function TaoSetConvergenceHistory(petsclib::$UnionPetscLib, tao::AbstractTao, obj::Vector{$PetscReal}, resid::Vector{$PetscReal}, cnorm::Vector{$PetscReal}, lits::Vector{$PetscInt}, na::$PetscInt, reset::PetscBool )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetConvergenceHistory", "tao")

    @chk ccall(
               (:TaoSetConvergenceHistory, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{$PetscReal}, Ptr{$PetscInt}, $PetscInt, PetscBool),
               tao, obj, resid, cnorm, lits, na, reset,
              )


	return nothing
end 

"""
	TaoSetConvergenceTest(petsclib::PetscLibType, tao::AbstractTao, conv::external, ctx::Ptr{Cvoid}) 
Sets the function that is to be used to test
for convergence of the iterative minimization solution.  The new convergence
testing routine will replace Tao's default convergence test.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` object
- `conv` - the routine to test for convergence
- `ctx`  - [optional] context for private data for the convergence routine (may be `NULL`)

Calling sequence of `conv`:
- `tao` - the `Tao` object
- `ctx` - [optional] convergence context

Level: advanced

See also: `Tao`, `TaoSolve()`, `TaoSetConvergedReason()`, `TaoGetSolutionStatus()`, `TaoGetTolerances()`, `TaoMonitorSet()`

# External Links
$(_doc_external("Tao/TaoSetConvergenceTest"))
"""
function TaoSetConvergenceTest(petsclib::PetscLibType, tao::AbstractTao, conv::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetConvergenceTest, (petsclib, tao, conv, ctx)))
end

@for_petsc function TaoSetConvergenceTest(petsclib::$UnionPetscLib, tao::AbstractTao, conv::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetConvergenceTest, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, conv, ctx,
              )


	return nothing
end 

"""
	TaoSetEqualityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, ce::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets a function to be used to compute constraints.  Tao only handles constraints under certain conditions, see for details

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `ce`   - A vector that will be used to store equality constraint evaluation
- `func` - the bounds computation routine
- `ctx`  - [optional] user-defined context for private data for the equality constraints computation (may be `NULL`)

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `x`   - point to evaluate equality constraints
- `ce`  - vector of equality constraints evaluated at x
- `ctx` - the (optional) user-defined function context

Level: intermediate

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoSetEqualityConstraintsRoutine"))
"""
function TaoSetEqualityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, ce::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetEqualityConstraintsRoutine, (petsclib, tao, ce, func, ctx)))
end

@for_petsc function TaoSetEqualityConstraintsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, ce::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetEqualityConstraintsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, ce, func, ctx,
              )


	return nothing
end 

"""
	TaoSetFromOptions(petsclib::PetscLibType, tao::AbstractTao) 
Sets various Tao parameters from the options database

Collective

Input Parameter:
- `tao` - the `Tao` solver context

Options Database Keys:
- `-tao_type type`               - The algorithm that Tao uses (lmvm, nls, etc.). See `TAOType`
- `-tao_gatol gatol`             - absolute error tolerance for ||gradient||
- `-tao_grtol grtol`             - relative error tolerance for ||gradient||
- `-tao_gttol gttol`             - reduction of ||gradient|| relative to initial gradient
- `-tao_max_it max`              - sets maximum number of iterations
- `-tao_max_funcs max`           - sets maximum number of function evaluations
- `-tao_fmin fmin`               - stop if function value reaches fmin
- `-tao_steptol tol`             - stop if trust region radius less than `tol`
- `-tao_trust0 radius`           - initial trust region radius
- `-tao_view_solution`           - view the solution at the end of the optimization process
- `-tao_monitor`                 - prints function value and residual norm at each iteration
- `-tao_monitor_short`           - same as `-tao_monitor`, but truncates very small values
- `-tao_monitor_constraint_norm` - prints objective value, gradient, and constraint norm at each iteration
- `-tao_monitor_globalization`   - prints information about the globalization at each iteration
- `-tao_monitor_solution`        - prints solution vector at each iteration
- `-tao_monitor_ls_residual`     - prints least-squares residual vector at each iteration
- `-tao_monitor_step`            - prints step vector at each iteration
- `-tao_monitor_gradient`        - prints gradient vector at each iteration
- `-tao_monitor_solution_draw`   - graphically view solution vector at each iteration
- `-tao_monitor_step_draw`       - graphically view step vector at each iteration
- `-tao_monitor_gradient_draw`   - graphically view gradient at each iteration
- `-tao_monitor_cancel`          - cancels all monitors (except those set with command line)
- `-tao_fd_gradient`             - use gradient computed with finite differences
- `-tao_fd_hessian`              - use hessian computed with finite differences
- `-tao_mf_hessian`              - use matrix-free Hessian computed with finite differences. No `TaoTerm` support
- `-tao_view`                    - prints information about the Tao after solving
- `-tao_converged_reason`        - prints the reason Tao stopped iterating
- `-tao_add_terms`               - takes a comma-separated list of up to 16 options prefixes, a `TaoTerm` will be created for each and added to the objective function

Level: beginner

See also: `Tao`, `TaoCreate()`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoSetFromOptions"))
"""
function TaoSetFromOptions(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoSetFromOptions, (petsclib, tao)))
end

@for_petsc function TaoSetFromOptions(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetFromOptions", "tao")

    @chk ccall(
               (:TaoSetFromOptions, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoSetFunctionLowerBound(petsclib::PetscLibType, tao::AbstractTao, fmin::PetscReal) 
Sets a bound on the solution objective value.
When an approximate solution with an objective value below this number
has been found, the solver will terminate.

Logically Collective

Input Parameters:
- `tao`  - the Tao solver context
- `fmin` - the tolerance

Options Database Key:
- `-tao_fmin fmin` - sets the minimum function value

Level: intermediate

See also: `Tao`, `TaoConvergedReason`, `TaoSetTolerances()`

# External Links
$(_doc_external("Tao/TaoSetFunctionLowerBound"))
"""
function TaoSetFunctionLowerBound(petsclib::PetscLibType, tao::AbstractTao, fmin::Real)
    throw(MethodError(TaoSetFunctionLowerBound, (petsclib, tao, fmin)))
end

@for_petsc function TaoSetFunctionLowerBound(petsclib::$UnionPetscLib, tao::AbstractTao, fmin::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetFunctionLowerBound", "tao")

    @chk ccall(
               (:TaoSetFunctionLowerBound, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, fmin,
              )


	return nothing
end 

"""
	TaoSetGradient(petsclib::PetscLibType, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets the gradient evaluation routine for the function to be optimized

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `g`    - [optional] the vector to internally hold the gradient computation
- `func` - the gradient function
- `ctx`  - [optional] user-defined context for private data for the gradient evaluation
routine (may be `NULL`)

Calling sequence of `func`:
- `tao` - the optimization solver
- `x`   - input vector
- `g`   - gradient value (output)
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSolve()`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoGetGradient()`

# External Links
$(_doc_external("Tao/TaoSetGradient"))
"""
function TaoSetGradient(petsclib::PetscLibType, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetGradient, (petsclib, tao, g, func, ctx)))
end

@for_petsc function TaoSetGradient(petsclib::$UnionPetscLib, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, g, func, ctx,
              )


	return nothing
end 

"""
	TaoSetGradientNorm(petsclib::PetscLibType, tao::AbstractTao, M::AbstractPetscMat) 
Sets the matrix used to define the norm that measures the size of the gradient in some of the `Tao` algorithms

Collective

Input Parameters:
- `tao` - the `Tao` context
- `M`   - matrix that defines the norm

Level: beginner

See also: `Tao`, `TaoGetGradientNorm()`, `TaoGradientNorm()`

# External Links
$(_doc_external("Tao/TaoSetGradientNorm"))
"""
function TaoSetGradientNorm(petsclib::PetscLibType, tao::AbstractTao, M::AbstractPetscMat)
    throw(MethodError(TaoSetGradientNorm, (petsclib, tao, M)))
end

@for_petsc function TaoSetGradientNorm(petsclib::$UnionPetscLib, tao::AbstractTao, M::AbstractPetscMat )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetGradientNorm", "tao")
	M.ptr == C_NULL && throw_null_handle(M, "TaoSetGradientNorm", "M")

    @chk ccall(
               (:TaoSetGradientNorm, $petsc_library),
               PetscErrorCode,
               (CTao, CMat),
               tao, M,
              )


	return nothing
end 

"""
	TaoSetHessian(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Hessian as well as the location to store the matrix.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `H`    - Matrix used for the hessian
- `Hpre` - Matrix that will be used to construct the preconditioner, can be same as `H`
- `func` - Hessian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Hessian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao`  context
- `x`    - input vector
- `H`    - Hessian matrix
- `Hpre` - matrix used to construct the preconditioner, usually the same as `H`
- `ctx`  - [optional] user-defined Hessian context

Level: beginner

See also: `Tao`, `TaoType`, `TaoSetObjective()`, `TaoSetGradient()`, `TaoSetObjectiveAndGradient()`, `TaoGetHessian()`

# External Links
$(_doc_external("Tao/TaoSetHessian"))
"""
function TaoSetHessian(petsclib::PetscLibType, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetHessian, (petsclib, tao, H, Hpre, func, ctx)))
end

@for_petsc function TaoSetHessian(petsclib::$UnionPetscLib, tao::AbstractTao, H::AbstractPetscMat, Hpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetHessian, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, H, Hpre, func, ctx,
              )


	return nothing
end 

"""
	TaoSetInequalityBounds(petsclib::PetscLibType, tao::AbstractTao, IL::AbstractPetscVec, IU::AbstractPetscVec) 
Sets the upper and lower bounds

Logically Collective

Input Parameters:
- `tao` - the `Tao` context
- `IL`  - vector of lower bounds
- `IU`  - vector of upper bounds

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoGetInequalityBounds()`

# External Links
$(_doc_external("Tao/TaoSetInequalityBounds"))
"""
function TaoSetInequalityBounds(petsclib::PetscLibType, tao::AbstractTao, IL::AbstractPetscVec, IU::AbstractPetscVec)
    throw(MethodError(TaoSetInequalityBounds, (petsclib, tao, IL, IU)))
end

@for_petsc function TaoSetInequalityBounds(petsclib::$UnionPetscLib, tao::AbstractTao, IL::AbstractPetscVec, IU::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetInequalityBounds", "tao")

    @chk ccall(
               (:TaoSetInequalityBounds, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, IL, IU,
              )


	return nothing
end 

"""
	TaoSetInequalityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, ci::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets a function to be used to compute constraints.  Tao only handles constraints under certain conditions, see for details

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `ci`   - A vector that will be used to store inequality constraint evaluation
- `func` - the bounds computation routine
- `ctx`  - [optional] user-defined context for private data for the inequality constraints computation (may be `NULL`)

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `x`   - point to evaluate inequality constraints
- `ci`  - vector of inequality constraints evaluated at x
- `ctx` - the (optional) user-defined function context

Level: intermediate

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoSetInequalityConstraintsRoutine"))
"""
function TaoSetInequalityConstraintsRoutine(petsclib::PetscLibType, tao::AbstractTao, ci::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetInequalityConstraintsRoutine, (petsclib, tao, ci, func, ctx)))
end

@for_petsc function TaoSetInequalityConstraintsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, ci::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetInequalityConstraintsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, ci, func, ctx,
              )


	return nothing
end 

"""
	TaoSetInitialTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao, radius::PetscReal) 
Sets the initial trust region radius.

Logically Collective

Input Parameters:
- `tao`    - a `Tao` optimization solver
- `radius` - the trust region radius

Options Database Key:
- `-tao_trust0 radius` - sets initial trust region radius

Level: intermediate

See also: `Tao`, `TaoGetTrustRegionRadius()`, `TaoSetTrustRegionTolerance()`, `TAONTR`

# External Links
$(_doc_external("Tao/TaoSetInitialTrustRegionRadius"))
"""
function TaoSetInitialTrustRegionRadius(petsclib::PetscLibType, tao::AbstractTao, radius::Real)
    throw(MethodError(TaoSetInitialTrustRegionRadius, (petsclib, tao, radius)))
end

@for_petsc function TaoSetInitialTrustRegionRadius(petsclib::$UnionPetscLib, tao::AbstractTao, radius::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetInitialTrustRegionRadius", "tao")

    @chk ccall(
               (:TaoSetInitialTrustRegionRadius, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal),
               tao, radius,
              )


	return nothing
end 

"""
	TaoSetIterationNumber(petsclib::PetscLibType, tao::AbstractTao, iter::PetscInt) 
Sets the current iteration number.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `iter` - iteration number

Level: developer

See also: `Tao`, `TaoGetLinearSolveIterations()`

# External Links
$(_doc_external("Tao/TaoSetIterationNumber"))
"""
function TaoSetIterationNumber(petsclib::PetscLibType, tao::AbstractTao, iter::Integer)
    throw(MethodError(TaoSetIterationNumber, (petsclib, tao, iter)))
end

@for_petsc function TaoSetIterationNumber(petsclib::$UnionPetscLib, tao::AbstractTao, iter::$PetscInt )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetIterationNumber", "tao")

    @chk ccall(
               (:TaoSetIterationNumber, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscInt),
               tao, iter,
              )


	return nothing
end 

"""
	TaoSetJacobianDesignRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Jacobian of
the constraint function with respect to the design variables.  Used only for
PDE-constrained optimization.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the Jacobian
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao` - the `Tao` context
- `x`   - input vector
- `J`   - Jacobian matrix
- `ctx` - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianDesign()`, `TaoSetJacobianStateRoutine()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoSetJacobianDesignRoutine"))
"""
function TaoSetJacobianDesignRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianDesignRoutine, (petsclib, tao, J, func, ctx)))
end

@for_petsc function TaoSetJacobianDesignRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianDesignRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, external, Ptr{Cvoid}),
               tao, J, func, ctx,
              )


	return nothing
end 

"""
	TaoSetJacobianEqualityRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Jacobian
(and its inverse) of the constraint function with respect to the equality variables.
Used only for PDE-constrained optimization.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the Jacobian
- `Jpre` - Matrix that will be used to construct the preconditioner, can be same as `J`.
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianEquality()`, `TaoSetJacobianDesignRoutine()`, `TaoSetEqualityDesignIS()`

# External Links
$(_doc_external("Tao/TaoSetJacobianEqualityRoutine"))
"""
function TaoSetJacobianEqualityRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianEqualityRoutine, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoSetJacobianEqualityRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianEqualityRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoSetJacobianInequalityRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Jacobian
(and its inverse) of the constraint function with respect to the inequality variables.
Used only for PDE-constrained optimization.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the Jacobian
- `Jpre` - Matrix that will be used to construct the preconditioner, can be same as `J`.
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianInequality()`, `TaoSetJacobianDesignRoutine()`, `TaoSetInequalityDesignIS()`

# External Links
$(_doc_external("Tao/TaoSetJacobianInequalityRoutine"))
"""
function TaoSetJacobianInequalityRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianInequalityRoutine, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoSetJacobianInequalityRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianInequalityRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoSetJacobianResidualRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the least-squares residual Jacobian as well as the
location to store the matrix.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the jacobian
- `Jpre` - Matrix that will be used to construct the preconditioner, can be same as `J`
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao`  context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoSetGradient()`, `TaoSetObjective()`

# External Links
$(_doc_external("Tao/TaoSetJacobianResidualRoutine"))
"""
function TaoSetJacobianResidualRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianResidualRoutine, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoSetJacobianResidualRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianResidualRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoSetJacobianRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Jacobian as well as the location to store the matrix.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the Jacobian
- `Jpre` - Matrix that will be used to construct the preconditioner, can be same as `J`
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoSetGradient()`, `TaoSetObjective()`

# External Links
$(_doc_external("Tao/TaoSetJacobianRoutine"))
"""
function TaoSetJacobianRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianRoutine, (petsclib, tao, J, Jpre, func, ctx)))
end

@for_petsc function TaoSetJacobianRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, func, ctx,
              )


	return nothing
end 

"""
	TaoSetJacobianStateRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat, func::external, ctx::Ptr{Cvoid}) 
Sets the function to compute the Jacobian
(and its inverse) of the constraint function with respect to the state variables.
Used only for PDE-constrained optimization.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `J`    - Matrix used for the Jacobian
- `Jpre` - Matrix that will be used to construct the preconditioner, can be same as `J`.  Only used if `Jinv` is `NULL`
- `Jinv` - [optional] Matrix used to apply the inverse of the state Jacobian. Use `NULL` to default to PETSc `KSP` solvers to apply the inverse.
- `func` - Jacobian evaluation routine
- `ctx`  - [optional] user-defined context for private data for the
Jacobian evaluation routine (may be `NULL`)

Calling sequence of `func`:
- `tao`  - the `Tao` context
- `x`    - input vector
- `J`    - Jacobian matrix
- `Jpre` - matrix used to construct the preconditioner, usually the same as `J`
- `Jinv` - inverse of `J`
- `ctx`  - [optional] user-defined Jacobian context

Level: intermediate

See also: `Tao`, `TaoComputeJacobianState()`, `TaoSetJacobianDesignRoutine()`, `TaoSetStateDesignIS()`

# External Links
$(_doc_external("Tao/TaoSetJacobianStateRoutine"))
"""
function TaoSetJacobianStateRoutine(petsclib::PetscLibType, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetJacobianStateRoutine, (petsclib, tao, J, Jpre, Jinv, func, ctx)))
end

@for_petsc function TaoSetJacobianStateRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, J::AbstractPetscMat, Jpre::AbstractPetscMat, Jinv::AbstractPetscMat, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetJacobianStateRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CMat, CMat, CMat, external, Ptr{Cvoid}),
               tao, J, Jpre, Jinv, func, ctx,
              )


	return nothing
end 

"""
	TaoSetLMVMMatrix(petsclib::PetscLibType, tao::AbstractTao, B::AbstractPetscMat) 
Sets an external LMVM matrix into the Tao solver. Valid
only for quasi-Newton family of methods.

QN family of methods create their own LMVM matrices and users who wish to
manipulate this matrix should use TaoGetLMVMMatrix() instead.

Input Parameters:
- `tao` - Tao solver context
- `B`   - LMVM matrix

Level: advanced

See also: `TAOBQNLS`, `TAOBQNKLS`, `TAOBQNKTL`, `TAOBQNKTR`, `MATLMVM`, `TaoGetLMVMMatrix()`

# External Links
$(_doc_external("Tao/TaoSetLMVMMatrix"))
"""
function TaoSetLMVMMatrix(petsclib::PetscLibType, tao::AbstractTao, B::AbstractPetscMat)
    throw(MethodError(TaoSetLMVMMatrix, (petsclib, tao, B)))
end

@for_petsc function TaoSetLMVMMatrix(petsclib::$UnionPetscLib, tao::AbstractTao, B::AbstractPetscMat )

    @chk ccall(
               (:TaoSetLMVMMatrix, $petsc_library),
               PetscErrorCode,
               (CTao, CMat),
               tao, B,
              )


	return nothing
end 

"""
	TaoSetMaximumFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao, nfcn::PetscInt) 
Sets a maximum number of function evaluations allowed for a `TaoSolve()`.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` solver context
- `nfcn` - the maximum number of function evaluations (>=0), use `PETSC_UNLIMITED` to have no bound

Options Database Key:
- `-tao_max_funcs nfcn` - sets the maximum number of function evaluations

Level: intermediate

See also: `Tao`, `TaoSetTolerances()`, `TaoSetMaximumIterations()`

# External Links
$(_doc_external("Tao/TaoSetMaximumFunctionEvaluations"))
"""
function TaoSetMaximumFunctionEvaluations(petsclib::PetscLibType, tao::AbstractTao, nfcn::Integer)
    throw(MethodError(TaoSetMaximumFunctionEvaluations, (petsclib, tao, nfcn)))
end

@for_petsc function TaoSetMaximumFunctionEvaluations(petsclib::$UnionPetscLib, tao::AbstractTao, nfcn::$PetscInt )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetMaximumFunctionEvaluations", "tao")

    @chk ccall(
               (:TaoSetMaximumFunctionEvaluations, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscInt),
               tao, nfcn,
              )


	return nothing
end 

"""
	TaoSetMaximumIterations(petsclib::PetscLibType, tao::AbstractTao, maxits::PetscInt) 
Sets a maximum number of iterates to be used in `TaoSolve()`

Logically Collective

Input Parameters:
- `tao`    - the `Tao` solver context
- `maxits` - the maximum number of iterates (>=0), use `PETSC_UNLIMITED` to have no bound

Options Database Key:
- `-tao_max_it its` - sets the maximum number of iterations

Level: intermediate

See also: `Tao`, `TaoSetTolerances()`, `TaoSetMaximumFunctionEvaluations()`

# External Links
$(_doc_external("Tao/TaoSetMaximumIterations"))
"""
function TaoSetMaximumIterations(petsclib::PetscLibType, tao::AbstractTao, maxits::Integer)
    throw(MethodError(TaoSetMaximumIterations, (petsclib, tao, maxits)))
end

@for_petsc function TaoSetMaximumIterations(petsclib::$UnionPetscLib, tao::AbstractTao, maxits::$PetscInt )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetMaximumIterations", "tao")

    @chk ccall(
               (:TaoSetMaximumIterations, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscInt),
               tao, maxits,
              )


	return nothing
end 

"""
	TaoSetObjective(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets the function evaluation routine for minimization

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `func` - the objective function
- `ctx`  - [optional] user-defined context for private data for the function evaluation
routine (may be `NULL`)

Calling sequence of `func`:
- `tao` - the optimizer
- `x`   - input vector
- `f`   - function value
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `TaoSetGradient()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoGetObjective()`

# External Links
$(_doc_external("Tao/TaoSetObjective"))
"""
function TaoSetObjective(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetObjective, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoSetObjective(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetObjective, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	TaoSetObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets a combined objective function and gradient evaluation routine for the function to be optimized

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `g`    - [optional] the vector to internally hold the gradient computation
- `func` - the gradient function
- `ctx`  - [optional] user-defined context for private data for the gradient evaluation
routine (may be `NULL`)

Calling sequence of `func`:
- `tao` - the optimization object
- `x`   - input vector
- `f`   - objective value (output)
- `g`   - gradient value (output)
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSolve()`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetGradient()`, `TaoGetObjectiveAndGradient()`

# External Links
$(_doc_external("Tao/TaoSetObjectiveAndGradient"))
"""
function TaoSetObjectiveAndGradient(petsclib::PetscLibType, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetObjectiveAndGradient, (petsclib, tao, g, func, ctx)))
end

@for_petsc function TaoSetObjectiveAndGradient(petsclib::$UnionPetscLib, tao::AbstractTao, g::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetObjectiveAndGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, g, func, ctx,
              )


	return nothing
end 

"""
	TaoSetOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao, p::String) 
Sets the prefix used for searching for all
Tao options in the database.

Logically Collective

Input Parameters:
- `tao` - the `Tao` context
- `p`   - the prefix string to prepend to all Tao option requests

Level: advanced

See also: `Tao`, `TaoSetFromOptions()`, `TaoAppendOptionsPrefix()`, `TaoGetOptionsPrefix()`

# External Links
$(_doc_external("Tao/TaoSetOptionsPrefix"))
"""
function TaoSetOptionsPrefix(petsclib::PetscLibType, tao::AbstractTao, p::String)
    throw(MethodError(TaoSetOptionsPrefix, (petsclib, tao, p)))
end

@for_petsc function TaoSetOptionsPrefix(petsclib::$UnionPetscLib, tao::AbstractTao, p::String )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetOptionsPrefix", "tao")

    @chk ccall(
               (:TaoSetOptionsPrefix, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cchar}),
               tao, p,
              )


	return nothing
end 

"""
	TaoSetRecycleHistory(petsclib::PetscLibType, tao::AbstractTao, recycle::PetscBool) 
Sets the boolean flag to enable/disable re-using
iterate information from the previous `TaoSolve()`. This feature is disabled by
default.

Logically Collective

Input Parameters:
- `tao`     - the `Tao` context
- `recycle` - boolean flag

Options Database Key:
- `-tao_recycle_history (true|false)` - reuse the history

Level: intermediate

See also: `Tao`, `TaoGetRecycleHistory()`, `TAOBNCG`, `TAOBQNLS`, `TAOBQNKLS`, `TAOBQNKTR`, `TAOBQNKTL`

# External Links
$(_doc_external("Tao/TaoSetRecycleHistory"))
"""
function TaoSetRecycleHistory(petsclib::PetscLibType, tao::AbstractTao, recycle::PetscBool)
    throw(MethodError(TaoSetRecycleHistory, (petsclib, tao, recycle)))
end

@for_petsc function TaoSetRecycleHistory(petsclib::$UnionPetscLib, tao::AbstractTao, recycle::PetscBool )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetRecycleHistory", "tao")

    @chk ccall(
               (:TaoSetRecycleHistory, $petsc_library),
               PetscErrorCode,
               (CTao, PetscBool),
               tao, recycle,
              )


	return nothing
end 

"""
	TaoSetResidualRoutine(petsclib::PetscLibType, tao::AbstractTao, res::AbstractPetscVec, func::external, ctx::Ptr{Cvoid}) 
Sets the residual evaluation routine for least-square applications

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `res`  - the residual vector
- `func` - the residual evaluation routine
- `ctx`  - [optional] user-defined context for private data for the function evaluation
routine (may be `NULL`)

Calling sequence of `func`:
- `tao` - the optimizer
- `x`   - input vector
- `res` - function value vector
- `ctx` - [optional] user-defined function context

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetJacobianRoutine()`

# External Links
$(_doc_external("Tao/TaoSetResidualRoutine"))
"""
function TaoSetResidualRoutine(petsclib::PetscLibType, tao::AbstractTao, res::AbstractPetscVec, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetResidualRoutine, (petsclib, tao, res, func, ctx)))
end

@for_petsc function TaoSetResidualRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, res::AbstractPetscVec, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetResidualRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, external, Ptr{Cvoid}),
               tao, res, func, ctx,
              )


	return nothing
end 

"""
	TaoSetResidualWeights(petsclib::PetscLibType, tao::AbstractTao, sigma_v::AbstractPetscVec, n::PetscInt, rows::Vector{PetscInt}, cols::Vector{PetscInt}, vals::Vector{PetscReal}) 
Give weights for the residual values. A vector can be used if only diagonal terms are used, otherwise a matrix can be give.

Collective

Input Parameters:
- `tao`     - the `Tao` context
- `sigma_v` - vector of weights (diagonal terms only)
- `n`       - the number of weights (if using off-diagonal)
- `rows`    - index list of rows for `sigma_v`
- `cols`    - index list of columns for `sigma_v`
- `vals`    - array of weights

Level: intermediate

See also: `Tao`, `TaoSetResidualRoutine()`

# External Links
$(_doc_external("Tao/TaoSetResidualWeights"))
"""
function TaoSetResidualWeights(petsclib::PetscLibType, tao::AbstractTao, sigma_v::AbstractPetscVec, n::Integer, rows::AbstractVector{<:Number}, cols::AbstractVector{<:Number}, vals::AbstractVector{<:Number})
    throw(MethodError(TaoSetResidualWeights, (petsclib, tao, sigma_v, n, rows, cols, vals)))
end

@for_petsc function TaoSetResidualWeights(petsclib::$UnionPetscLib, tao::AbstractTao, sigma_v::AbstractPetscVec, n::$PetscInt, rows::Vector{$PetscInt}, cols::Vector{$PetscInt}, vals::Vector{$PetscReal} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetResidualWeights", "tao")

    @chk ccall(
               (:TaoSetResidualWeights, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, $PetscInt, Ptr{$PetscInt}, Ptr{$PetscInt}, Ptr{$PetscReal}),
               tao, sigma_v, n, rows, cols, vals,
              )


	return nothing
end 

"""
	TaoSetSolution(petsclib::PetscLibType, tao::AbstractTao, x0::AbstractPetscVec) 
Sets the vector holding the initial guess for the solve

Logically Collective

Input Parameters:
- `tao` - the `Tao` context
- `x0`  - the initial guess

Level: beginner

See also: `Tao`, `TaoCreate()`, `TaoSolve()`, `TaoGetSolution()`

# External Links
$(_doc_external("Tao/TaoSetSolution"))
"""
function TaoSetSolution(petsclib::PetscLibType, tao::AbstractTao, x0::AbstractPetscVec)
    throw(MethodError(TaoSetSolution, (petsclib, tao, x0)))
end

@for_petsc function TaoSetSolution(petsclib::$UnionPetscLib, tao::AbstractTao, x0::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetSolution", "tao")

    @chk ccall(
               (:TaoSetSolution, $petsc_library),
               PetscErrorCode,
               (CTao, CVec),
               tao, x0,
              )


	return nothing
end 

"""
	TaoSetStateDesignIS(petsclib::PetscLibType, tao::AbstractTao, s_is::AbstractIS, d_is::AbstractIS) 
Indicate to the `Tao` object which variables in the
solution vector are state variables and which are design.  Only applies to
PDE-constrained optimization.

Logically Collective

Input Parameters:
- `tao`  - The `Tao` context
- `s_is` - the index set corresponding to the state variables
- `d_is` - the index set corresponding to the design variables

Level: intermediate

See also: `Tao`, `TaoSetJacobianStateRoutine()`, `TaoSetJacobianDesignRoutine()`

# External Links
$(_doc_external("Tao/TaoSetStateDesignIS"))
"""
function TaoSetStateDesignIS(petsclib::PetscLibType, tao::AbstractTao, s_is::AbstractIS, d_is::AbstractIS)
    throw(MethodError(TaoSetStateDesignIS, (petsclib, tao, s_is, d_is)))
end

@for_petsc function TaoSetStateDesignIS(petsclib::$UnionPetscLib, tao::AbstractTao, s_is::AbstractIS, d_is::AbstractIS )

    @chk ccall(
               (:TaoSetStateDesignIS, $petsc_library),
               PetscErrorCode,
               (CTao, CIS, CIS),
               tao, s_is, d_is,
              )


	return nothing
end 

"""
	TaoSetTolerances(petsclib::PetscLibType, tao::AbstractTao, gatol::PetscReal, grtol::PetscReal, gttol::PetscReal) 
Sets parameters used in `TaoSolve()` convergence tests

Logically Collective

Input Parameters:
- `tao`   - the `Tao` context
- `gatol` - stop if norm of gradient is less than this
- `grtol` - stop if relative norm of gradient is less than this
- `gttol` - stop if norm of gradient is reduced by this factor

Options Database Keys:
- `-tao_gatol gatol` - Sets gatol
- `-tao_grtol grtol` - Sets grtol
- `-tao_gttol gttol` - Sets gttol

Stopping Criteria:
``
||g(X)||                            <= gatol
||g(X)|| / |f(X)|                   <= grtol
||g(X)|| / ||g(X0)||                <= gttol
``

Level: beginner

See also: `Tao`, `TaoConvergedReason`, `TaoGetTolerances()`

# External Links
$(_doc_external("Tao/TaoSetTolerances"))
"""
function TaoSetTolerances(petsclib::PetscLibType, tao::AbstractTao, gatol::Real, grtol::Real, gttol::Real)
    throw(MethodError(TaoSetTolerances, (petsclib, tao, gatol, grtol, gttol)))
end

@for_petsc function TaoSetTolerances(petsclib::$UnionPetscLib, tao::AbstractTao, gatol::$PetscReal, grtol::$PetscReal, gttol::$PetscReal )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetTolerances", "tao")

    @chk ccall(
               (:TaoSetTolerances, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscReal, $PetscReal, $PetscReal),
               tao, gatol, grtol, gttol,
              )


	return nothing
end 

"""
	TaoSetTotalIterationNumber(petsclib::PetscLibType, tao::AbstractTao, iter::PetscInt) 
Sets the current total iteration number.

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `iter` - the iteration number

Level: developer

See also: `Tao`, `TaoGetLinearSolveIterations()`

# External Links
$(_doc_external("Tao/TaoSetTotalIterationNumber"))
"""
function TaoSetTotalIterationNumber(petsclib::PetscLibType, tao::AbstractTao, iter::Integer)
    throw(MethodError(TaoSetTotalIterationNumber, (petsclib, tao, iter)))
end

@for_petsc function TaoSetTotalIterationNumber(petsclib::$UnionPetscLib, tao::AbstractTao, iter::$PetscInt )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetTotalIterationNumber", "tao")

    @chk ccall(
               (:TaoSetTotalIterationNumber, $petsc_library),
               PetscErrorCode,
               (CTao, $PetscInt),
               tao, iter,
              )


	return nothing
end 

"""
	TaoSetType(petsclib::PetscLibType, tao::AbstractTao, type::String) 
Sets the `TaoType` for the minimization solver.

Collective

Input Parameters:
- `tao`  - the `Tao` solver context
- `type` - a known method

Options Database Key:
- `-tao_type type` - Sets the method; see `TaoType`

Level: intermediate

See also: `Tao`, `TaoCreate()`, `TaoGetType()`, `TaoType`

# External Links
$(_doc_external("Tao/TaoSetType"))
"""
function TaoSetType(petsclib::PetscLibType, tao::AbstractTao, type::String)
    throw(MethodError(TaoSetType, (petsclib, tao, type)))
end

@for_petsc function TaoSetType(petsclib::$UnionPetscLib, tao::AbstractTao, type::String )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetType", "tao")

    @chk ccall(
               (:TaoSetType, $petsc_library),
               PetscErrorCode,
               (CTao, TaoType),
               tao, type,
              )


	return nothing
end 

"""
	TaoSetUp(petsclib::PetscLibType, tao::AbstractTao) 
Sets up the internal data structures for the later use
of a Tao solver

Collective

Input Parameter:
- `tao` - the `Tao` context

Level: advanced

See also: `Tao`, `TaoCreate()`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoSetUp"))
"""
function TaoSetUp(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoSetUp, (petsclib, tao)))
end

@for_petsc function TaoSetUp(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetUp", "tao")

    @chk ccall(
               (:TaoSetUp, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoSetUpdate(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets the general-purpose update function called
at the beginning of every iteration of the optimization algorithm. Called after the new solution and the gradient
is determined, but before the Hessian is computed (if applicable).

Logically Collective

Input Parameters:
- `tao`  - The `Tao` solver
- `func` - The function
- `ctx`  - The update function context

Calling sequence of `func`:
- `tao` - The optimizer context
- `it`  - The current iteration index
- `ctx` - The update context

Level: advanced

See also: `Tao`, `TaoSolve()`

# External Links
$(_doc_external("Tao/TaoSetUpdate"))
"""
function TaoSetUpdate(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetUpdate, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoSetUpdate(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetUpdate, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	TaoSetVariableBounds(petsclib::PetscLibType, tao::AbstractTao, XL::AbstractPetscVec, XU::AbstractPetscVec) 
Sets the upper and lower bounds for the optimization problem

Logically Collective

Input Parameters:
- `tao` - the `Tao` context
- `XL`  - vector of lower bounds
- `XU`  - vector of upper bounds

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoGetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoSetVariableBounds"))
"""
function TaoSetVariableBounds(petsclib::PetscLibType, tao::AbstractTao, XL::AbstractPetscVec, XU::AbstractPetscVec)
    throw(MethodError(TaoSetVariableBounds, (petsclib, tao, XL, XU)))
end

@for_petsc function TaoSetVariableBounds(petsclib::$UnionPetscLib, tao::AbstractTao, XL::AbstractPetscVec, XU::AbstractPetscVec )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSetVariableBounds", "tao")

    @chk ccall(
               (:TaoSetVariableBounds, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, XL, XU,
              )


	return nothing
end 

"""
	TaoSetVariableBoundsRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid}) 
Sets a function to be used to compute lower and upper variable bounds for the optimization

Logically Collective

Input Parameters:
- `tao`  - the `Tao` context
- `func` - the bounds computation routine
- `ctx`  - [optional] user-defined context for private data for the bounds computation (may be `NULL`)

Calling sequence of `func`:
- `tao` - the `Tao` solver
- `xl`  - vector of lower bounds
- `xu`  - vector of upper bounds
- `ctx` - the (optional) user-defined function context

Level: beginner

See also: `Tao`, `TaoSetObjective()`, `TaoSetHessian()`, `TaoSetObjectiveAndGradient()`, `TaoSetVariableBounds()`

# External Links
$(_doc_external("Tao/TaoSetVariableBoundsRoutine"))
"""
function TaoSetVariableBoundsRoutine(petsclib::PetscLibType, tao::AbstractTao, func::external, ctx::Ptr{Cvoid})
    throw(MethodError(TaoSetVariableBoundsRoutine, (petsclib, tao, func, ctx)))
end

@for_petsc function TaoSetVariableBoundsRoutine(petsclib::$UnionPetscLib, tao::AbstractTao, func::external, ctx::Ptr{Cvoid} )

    @chk ccall(
               (:TaoSetVariableBoundsRoutine, $petsc_library),
               PetscErrorCode,
               (CTao, external, Ptr{Cvoid}),
               tao, func, ctx,
              )


	return nothing
end 

"""
	ctx::Ptr{Cvoid} = TaoShellGetContext(petsclib::PetscLibType, tao::AbstractTao) 
Returns the user-provided context associated with a `TAOSHELL`

Not Collective

Input Parameter:
- `tao` - should have been created with `TaoSetType`(tao,`TAOSHELL`);

Output Parameter:
- `ctx` - the user provided context

Level: advanced

See also: `Tao`, `TAOSHELL`, `TaoShellSetContext()`

# External Links
$(_doc_external("Tao/TaoShellGetContext"))
"""
function TaoShellGetContext(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoShellGetContext, (petsclib, tao)))
end

@for_petsc function TaoShellGetContext(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoShellGetContext", "tao")
	ctx_ = Ref{Ptr{Cvoid}}()

    @chk ccall(
               (:TaoShellGetContext, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx_,
              )

	ctx = ctx_[]

	return ctx
end 

"""
	TaoShellSetContext(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid}) 
sets the context for a `TAOSHELL`

Logically Collective

Input Parameters:
- `tao` - the shell Tao
- `ctx` - the context

Level: advanced

See also: `Tao`, `TAOSHELL`, `TaoShellGetContext()`

# External Links
$(_doc_external("Tao/TaoShellSetContext"))
"""
function TaoShellSetContext(petsclib::PetscLibType, tao::AbstractTao, ctx::Ptr{Cvoid})
    throw(MethodError(TaoShellSetContext, (petsclib, tao, ctx)))
end

@for_petsc function TaoShellSetContext(petsclib::$UnionPetscLib, tao::AbstractTao, ctx::Ptr{Cvoid} )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoShellSetContext", "tao")

    @chk ccall(
               (:TaoShellSetContext, $petsc_library),
               PetscErrorCode,
               (CTao, Ptr{Cvoid}),
               tao, ctx,
              )


	return nothing
end 

"""
	TaoShellSetSolve(petsclib::PetscLibType, tao::AbstractTao, solve::external) 
Sets routine to apply as solver

Logically Collective

Input Parameters:
- `tao`   - the nonlinear solver context
- `solve` - the application-provided solver routine

Calling sequence of `solve`:
- `tao` - the optimizer, get the application context with `TaoShellGetContext()`

Level: advanced

See also: `Tao`, `TAOSHELL`, `TaoShellSetContext()`, `TaoShellGetContext()`

# External Links
$(_doc_external("Tao/TaoShellSetSolve"))
"""
function TaoShellSetSolve(petsclib::PetscLibType, tao::AbstractTao, solve::external)
    throw(MethodError(TaoShellSetSolve, (petsclib, tao, solve)))
end

@for_petsc function TaoShellSetSolve(petsclib::$UnionPetscLib, tao::AbstractTao, solve::external )

    @chk ccall(
               (:TaoShellSetSolve, $petsc_library),
               PetscErrorCode,
               (CTao, external),
               tao, solve,
              )


	return nothing
end 

"""
	TaoSoftThreshold(petsclib::PetscLibType, in::AbstractPetscVec, lb::PetscReal, ub::PetscReal, out::AbstractPetscVec) 
Calculates soft thresholding routine with input vector
and given lower and upper bound and returns it to output vector.

Collective

Input Parameters:
- `in` - input vector to be thresholded
- `lb` - lower bound
- `ub` - upper bound

Output Parameter:
- `out` - Soft thresholded output vector

See also: `Tao`, `Vec`

# External Links
$(_doc_external("Tao/TaoSoftThreshold"))
"""
function TaoSoftThreshold(petsclib::PetscLibType, in::AbstractPetscVec, lb::Real, ub::Real, out::AbstractPetscVec)
    throw(MethodError(TaoSoftThreshold, (petsclib, in, lb, ub, out)))
end

@for_petsc function TaoSoftThreshold(petsclib::$UnionPetscLib, in::AbstractPetscVec, lb::$PetscReal, ub::$PetscReal, out::AbstractPetscVec )
	in.ptr == C_NULL && throw_null_handle(in, "TaoSoftThreshold", "in")
	out.ptr == C_NULL && throw_null_handle(out, "TaoSoftThreshold", "out")

    @chk ccall(
               (:TaoSoftThreshold, $petsc_library),
               PetscErrorCode,
               (CVec, $PetscReal, $PetscReal, CVec),
               in, lb, ub, out,
              )


	return nothing
end 

"""
	TaoSolve(petsclib::PetscLibType, tao::AbstractTao) 
Solves an optimization problem min F(x) s.t. l <= x <= u

Collective

Input Parameter:
- `tao` - the `Tao` context

Level: beginner

See also: `Tao`, `TaoCreate()`, `TaoSetObjective()`, `TaoSetGradient()`, `TaoSetHessian()`, `TaoGetConvergedReason()`, `TaoSetUp()`

# External Links
$(_doc_external("Tao/TaoSolve"))
"""
function TaoSolve(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoSolve, (petsclib, tao)))
end

@for_petsc function TaoSolve(petsclib::$UnionPetscLib, tao::AbstractTao )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoSolve", "tao")

    @chk ccall(
               (:TaoSolve, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	TaoTestGradient(petsclib::PetscLibType, tao::AbstractTao, x::AbstractPetscVec, g1::AbstractPetscVec) 
Compare the user-supplied gradient with a finite-difference approximation, when requested via
the options database, and print the difference.

Collective

Input Parameters:
- `tao` - the `Tao` context
- `x`   - the point at which to evaluate the gradient
- `g1`  - the user-supplied gradient at `x`

Options Database Keys:
- `-tao_test_gradient`      - enable the comparison
- `-tao_test_gradient_view` - display the user-supplied gradient, the finite-difference gradient, and their difference

Level: intermediate

See also: `Tao`, `TaoTestHessian()`, `TaoComputeGradient()`

# External Links
$(_doc_external("Tao/TaoTestGradient"))
"""
function TaoTestGradient(petsclib::PetscLibType, tao::AbstractTao, x::AbstractPetscVec, g1::AbstractPetscVec)
    throw(MethodError(TaoTestGradient, (petsclib, tao, x, g1)))
end

@for_petsc function TaoTestGradient(petsclib::$UnionPetscLib, tao::AbstractTao, x::AbstractPetscVec, g1::AbstractPetscVec )

    @chk ccall(
               (:TaoTestGradient, $petsc_library),
               PetscErrorCode,
               (CTao, CVec, CVec),
               tao, x, g1,
              )


	return nothing
end 

"""
	TaoTestHessian(petsclib::PetscLibType, tao::AbstractTao) 
Compare the user-supplied Hessian with a finite-difference approximation, when requested via
the options database, and print the difference.

Collective

Input Parameter:
- `tao` - the `Tao` context

Options Database Keys:
- `-tao_test_hessian threshold` - enable the comparison, optionally overriding the reporting threshold (default `1e-5`)
- `-tao_test_hessian_view`      - display the user-supplied Hessian, the finite-difference Hessian, and their difference

Level: intermediate

See also: `Tao`, `TaoTestGradient()`, `TaoComputeHessian()`

# External Links
$(_doc_external("Tao/TaoTestHessian"))
"""
function TaoTestHessian(petsclib::PetscLibType, tao::AbstractTao)
    throw(MethodError(TaoTestHessian, (petsclib, tao)))
end

@for_petsc function TaoTestHessian(petsclib::$UnionPetscLib, tao::AbstractTao )

    @chk ccall(
               (:TaoTestHessian, $petsc_library),
               PetscErrorCode,
               (CTao,),
               tao,
              )


	return nothing
end 

"""
	vreduced::PetscVec = TaoVecGetSubVec(petsclib::PetscLibType, vfull::AbstractPetscVec, is::AbstractIS, reduced_type::TaoSubsetType, maskvalue::PetscReal) 
Gets a subvector using the `IS`

Input Parameters:
- `vfull`        - the full matrix
- `is`           - the index set for the subvector
- `reduced_type` - the method `Tao` is using for subsetting
- `maskvalue`    - the value to set the unused vector elements to (for `TAO_SUBSET_MASK` or `TAO_SUBSET_MATRIXFREE`)

Output Parameter:
- `vreduced` - the subvector

Level: developer

See also: `TaoMatGetSubMat()`, `TaoSubsetType`

# External Links
$(_doc_external("Tao/TaoVecGetSubVec"))
"""
function TaoVecGetSubVec(petsclib::PetscLibType, vfull::AbstractPetscVec, is::AbstractIS, reduced_type::TaoSubsetType, maskvalue::Real)
    throw(MethodError(TaoVecGetSubVec, (petsclib, vfull, is, reduced_type, maskvalue)))
end

@for_petsc function TaoVecGetSubVec(petsclib::$UnionPetscLib, vfull::AbstractPetscVec, is::AbstractIS, reduced_type::TaoSubsetType, maskvalue::$PetscReal )
	vfull.ptr == C_NULL && throw_null_handle(vfull, "TaoVecGetSubVec", "vfull")
	is.ptr == C_NULL && throw_null_handle(is, "TaoVecGetSubVec", "is")
	vreduced_ = Ref{CVec}()

    @chk ccall(
               (:TaoVecGetSubVec, $petsc_library),
               PetscErrorCode,
               (CVec, CIS, TaoSubsetType, $PetscReal, Ptr{CVec}),
               vfull, is, reduced_type, maskvalue, vreduced_,
              )

	vreduced = PetscVec(vreduced_[], petsclib)

	return vreduced
end 

"""
	TaoView(petsclib::PetscLibType, tao::AbstractTao, viewer::PetscViewer) 
Prints information about the `Tao` object

Collective

Input Parameters:
- `tao`    - the `Tao` context
- `viewer` - visualization context

Options Database Key:
- `-tao_view` - Calls `TaoView()` at the end of `TaoSolve()`

Level: beginner

See also: `Tao`, `PetscViewerASCIIOpen()`

# External Links
$(_doc_external("Tao/TaoView"))
"""
function TaoView(petsclib::PetscLibType, tao::AbstractTao, viewer::PetscViewer)
    throw(MethodError(TaoView, (petsclib, tao, viewer)))
end

@for_petsc function TaoView(petsclib::$UnionPetscLib, tao::AbstractTao, viewer::PetscViewer )
	tao.ptr == C_NULL && throw_null_handle(tao, "TaoView", "tao")

    @chk ccall(
               (:TaoView, $petsc_library),
               PetscErrorCode,
               (CTao, PetscViewer),
               tao, viewer,
              )


	return nothing
end 

"""
	TaoViewFromOptions(petsclib::PetscLibType, A::AbstractTao, obj, name::String) 
View a `Tao` object based on values in the options database

Collective

Input Parameters:
- `A`    - the  `Tao` context
- `obj`  - Optional object that provides the prefix for the options database
- `name` - command line option

Options Database Key:
- `-name [viewertype][:...]` - option name and values. See `PetscObjectViewFromOptions()` for the possible arguments

Level: intermediate

See also: `Tao`, `TaoView`, `PetscObjectViewFromOptions()`, `TaoCreate()`

# External Links
$(_doc_external("Tao/TaoViewFromOptions"))
"""
function TaoViewFromOptions(petsclib::PetscLibType, A::AbstractTao, obj, name::String)
    throw(MethodError(TaoViewFromOptions, (petsclib, A, obj, name)))
end

@for_petsc function TaoViewFromOptions(petsclib::$UnionPetscLib, A::AbstractTao, obj, name::String )
	A.ptr == C_NULL && throw_null_handle(A, "TaoViewFromOptions", "A")

    @chk ccall(
               (:TaoViewFromOptions, $petsc_library),
               PetscErrorCode,
               (CTao, PetscObject, Ptr{Cchar}),
               A, obj, name,
              )


	return nothing
end 

