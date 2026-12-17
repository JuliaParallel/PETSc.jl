# Argument classification and the per-argument code fragments

struct FArg
    name::String          # Julia-side name
    name_ccall::String    # expression passed to ccall
    typename::String      # Julia type in the signature / docs (concrete handle names)
    ccall_str::String     # type in the ccall tuple
    output::Bool
    init::String
    extract::String
    isarray::Bool
    stars::Int
    isfunction::Bool
    inout::Bool           # passed in by pointer and handed back: in the signature and in the return list
end
FArg(name, name_ccall, typename, ccall_str, output, init, extract, isarray, stars, isfunction) =
    FArg(name, name_ccall, typename, ccall_str, output, init, extract, isarray, stars, isfunction, false)

const SIMPLE_TYPES = ("PetscScalar", "PetscBool", "PetscReal", "PetscComplex", "PetscInt")

"""
Is the argument an output? The manual page's `Input Parameters` / `Output Parameters` sections
decide when they mention the argument; otherwise a pointer is guessed to be an output, with the
original generator's heuristics restricting that guess.
"""
# Type parameters of an empty `Vector` of this handle type inside a `@for_petsc` body: a Vec
# and a Mat also carry the library's scalar type (see templates/prologue.jl). The bare `PetscScalar`
# becomes `$PetscScalar` when the body is assembled.
handle_params(h) = h.julia in ("PetscVec", "PetscMat") ? "\$PetscLib, PetscScalar" : "\$PetscLib"

function is_output(r::Rules, fn::String, name::String, typename::String, stars::Int, isarray::Bool, isconst::Bool, output_vars, input_vars)
    # a non-const `T *x` with scalar T is an output whatever the manual page says (PETSc docs
    # occasionally list one under Input Parameters, e.g. TSIRKGetNumStages), except in Restore*
    occursin("Restore", fn) && return false        # Restore* hands everything back to PETSc
    # `XCreate(..., X *x)`: the created object, even if the manual page lists it as an input
    if occursin("Create", fn) && stars == 1 && !isarray && !isconst && !is_simple(r, typename) &&
       !(typename in r.struct_types) && !(typename in r.string_types) && typename != "Cvoid" && typename != "Cchar"
        return true
    end
    if stars == 1 && !isarray && !isconst && is_simple(r, typename)
        return true
    end
    name in input_vars && return false
    name in output_vars && return stars >= 1 || isarray
    output = stars == 1
    if output
        simple = typename in SIMPLE_TYPES || typename in r.enum_types || typename in r.string_types ||
                 typename == "MPI_Comm"
        if (!occursin("Create", fn) && !occursin("Duplicate", fn) && !occursin("Type", fn) && !simple) ||
           occursin("Restore", fn) || occursin("Copy", fn)
            output = false
        end
    end
    return output
end

is_simple(r::Rules, t) = t in SIMPLE_TYPES || t in r.enum_types || t == "MPI_Comm" || t in ("Cint", "Csize_t", "Cdouble", "Cfloat", "Bool", "Cchar", "Int32", "PetscInt64", "PetscInt32", "PetscMPIInt", "PetscCount", "PetscLogDouble", "PetscObjectId", "PetscObjectState", "PetscClassId")

function init_extract(r::Rules, fn::String, typename::String, name::String, isarray::Bool, isoutput::Bool, stars::Int)
    init, extract, name_ccall = "", "", name
    if !isarray && isoutput && is_handle(r, typename)
        h = r.handles[typename]
        name_ccall = "$(name)_"
        init = "$name_ccall = Ref{$(h.c)}()"
        extract = "$name = $(h.julia)($(name_ccall)[], petsclib$(own_kwarg(r, fn)))"
    elseif !isarray && !isoutput && stars == 1 && is_handle(r, typename)
        name_ccall = "$(name)_"
        init = "$name_ccall = Ref($(name).ptr)"
        extract = "$(name).ptr = C_NULL"
    elseif isarray && isoutput && stars > 0
        # a PETSc-owned array; without a size rule the raw pointer is returned rather than a guess
        name_ccall = "$(name)_"
        elt = is_handle(r, typename) ? r.handles[typename].c : typename
        init = "$name_ccall = Ref{" * "Ptr{"^stars * elt * "}"^stars * "}()"
        extract = "$name = $name_ccall[]"
    elseif isarray && isoutput && stars == 0
        init = "$name = Vector{$typename}(undef, ni)"   # only reached when the function has an `ni` argument
    elseif isarray && !isoutput && stars == 1
        name_ccall = "$(name)_"
        elt = is_handle(r, typename) ? r.handles[typename].c : typename
        init = is_handle(r, typename) ? "$name_ccall = Ref{Ptr{$elt}}($name)" :   # the raw pointer PETSc handed out
               "$name_ccall = Ref{Ptr{$elt}}($name isa Ptr ? $name : pointer($name))"   # array or the raw pointer a Get returned
    elseif !isarray && isoutput && typename in r.string_types
        name_ccall = "$(name)_"
        init = "$name_ccall = Ref{$typename}()"
        extract = "$name = $(name_ccall)[] == C_NULL ? \"\" : unsafe_string($(name_ccall)[])"
    elseif !isarray && isoutput && typename == "MPI_Comm"
        name_ccall = "$(name)_"
        init = "$name_ccall = Ref{MPI.MPI_Comm}()"       # MPI.Comm is a mutable struct: hold the C handle
        extract = "$name = MPI.Comm($(name_ccall)[])"
    elseif !isarray && isoutput
        name_ccall = "$(name)_"
        init = "$name_ccall = Ref{$typename}()"
        extract = "$name = $(name_ccall)[]"
    end
    return init, extract, name_ccall
end

is_destroy(fn::Fn) = endswith(fn.name, "Destroy")

function classify(r::Rules, fn::Fn, a::Arg, input_vars, output_vars)
    if a.typename in ("PetscCtxRt", "PetscCtx")     # PETSc >= 3.25: `typedef void *PetscCtx[Rt]`
        a = Arg(a.name, "void", a.stars + 1, a.array, a.isconst, a.optional, a.isfunction, a.stringlen)
    end
    stars = a.stars
    typename = map_type(r, a.typename)
    name = rename_arg(r, a.name)
    isarray = a.array
    isoutput = is_output(r, fn.name, name, typename, stars, isarray, a.isconst, output_vars, input_vars)
    ov = get(get(r.args, fn.name, Dict{String,Dict{String,Any}}()), name, Dict{String,Any}())
    inout = get(ov, "direction", "") == "inout"
    if haskey(ov, "direction")
        isoutput = ov["direction"] == "out" || inout
    end
    # `T *n` read and then overwritten by PETSc (PetscSplitOwnership, PetscSortRemoveDupsInt, ...)
    if inout && stars == 1 && !isarray && is_simple(r, typename)
        return FArg(name, "$(name)_", typename, "Ptr{$typename}", true,
                    "$(name)_ = Ref{$typename}($name)", "$name = $(name)_[]", false, stars, false, true)
    end
    # --- function pointers and void pointers -----------------------------------------
    # A function pointer is passed as a Ptr{Cvoid} (from @cfunction); `Fn **out` returns one.
    isfnptr = a.isfunction || typename == "Ptr{Cvoid}" || (endswith(typename, "Fn") && !isarray)
    if typename == "Ptr{Cvoid}"                      # inline `void (*f)(...)`: name may sit in the C type
        isempty(name) && (name = rename_arg(r, String(match(r"\(\**(\w+)", a.typename).captures[1])))
        return FArg(name, name, typename, typename, false, "", "", false, stars, true)
    end
    if isfnptr || typename == "Cvoid"
        if stars >= 2 && !isarray
            if name in input_vars || (!(name in output_vars) && !occursin("Get", fn.name))
                # an array of function pointers (or a `void **` buffer) passed in
                return FArg(name, name, "Ptr{Ptr{Cvoid}}", "Ptr{Ptr{Cvoid}}", false, "", "", false, stars, isfnptr)
            end
            return FArg(name, "$(name)_", "Ptr{Cvoid}", "Ptr{Ptr{Cvoid}}", true,
                        "$(name)_ = Ref{Ptr{Cvoid}}()", "$name = $(name)_[]", false, stars, isfnptr)
        elseif !isarray
            if typename == "Cvoid" && stars == 1 && name in output_vars
                # `void *ctx` documented as an output: PETSc writes a pointer through it
                return FArg(name, "$(name)_", "Ptr{Cvoid}", "Ptr{Cvoid}", true,
                            "$(name)_ = Ref{Ptr{Cvoid}}()", "$name = $(name)_[]", false, stars, false)
            end
            return FArg(name, name, "Ptr{Cvoid}", "Ptr{Cvoid}", false, "", "", false, stars, isfnptr)
        end
    end
    # caller-allocated output arrays are only allocated when their length is known
    if isarray && isoutput && stars == 0 && !haskey(ov, "len") && !any(x.name == "ni" for x in fn.args)
        isoutput = false
    end
    # `char **name` / `const char *name[]` output: a C string PETSc owns (a non-const `char *x[]` output
    # is a caller-allocated array of strings and keeps the raw pointer)
    if typename == "Cchar" && isoutput && ((stars == 2 && !isarray) || (stars == 1 && isarray && a.isconst))
        return FArg(name, "$(name)_", "String", "Ptr{Ptr{Cchar}}", true,
                    "$(name)_ = Ref{Ptr{Cchar}}()", "$name = $(name)_[] == C_NULL ? \"\" : unsafe_string($(name)_[])", false, stars, false)
    end
    # `T **out` output that is not marked as an array: hand back the raw pointer
    if stars == 2 && !isarray && isoutput && !is_handle(r, typename)
        return FArg(name, "$(name)_", "Ptr{$typename}", "Ptr{Ptr{$typename}}", true,
                    "$(name)_ = Ref{Ptr{$typename}}()", "$name = $(name)_[]", false, stars, false)
    end
    # `T *x` as an input: in Restore functions a scalar handed back by reference, elsewhere an array
    if stars == 1 && !isarray && !isoutput && !is_handle(r, typename) && typename != "Ptr{Cvoid}"
        if occursin("Restore", fn.name) && is_simple(r, typename)
            sigt = typename == "PetscBool" ? "Union{PetscBool, Bool}" : typename
            return FArg(name, "$(name)_", sigt, "Ptr{$typename}", false,
                        "$(name)_ = Ref{$typename}($name)", "", false, stars, false)
        elseif is_simple(r, typename) || typename in r.struct_types
            t = get(ov, "nullable", false) ? "Union{Ptr, Vector{$typename}}" : "Vector{$typename}"
            return FArg(name, name, t, "Ptr{$typename}", false, "", "", true, stars, false)
        end
    end
    if typename == "PetscObject" && stars == 0 && !isarray
        return FArg(name, name, "", "PetscObject", false, "", "", false, 0, false)   # any handle converts to Ptr{Cvoid}
    end
    typename_ccall = is_handle(r, typename) ? r.handles[typename].c : typename
    init, extract, name_ccall = init_extract(r, fn.name, typename, name, isarray, isoutput, stars)
    ccall_str = "Ptr{"^stars * typename_ccall * "}"^stars
    typename == "MPI_Comm" && isoutput && !isarray && (ccall_str = "Ptr{MPI.MPI_Comm}")
    # a PETSc string enum (`typedef const char *PCType`): a Julia `String` converts in the ccall
    # (input), and `XGetType` hands back a `String` (output)
    if typename in r.string_types && !isarray && ((stars == 0 && !isoutput) || (stars == 1 && isoutput))
        typename = "String"
    end
    if isarray
        ccall_str = "Ptr{$ccall_str}"
        if !isoutput
            # `X *x[]` of handles is an array PETSc allocated and gets back to free or check, so
            # only the pointer it handed out is valid; a Julia array of wrappers never is
            typename = typename == "Cchar" ? "String" :
                       stars == 1 ? (is_handle(r, typename) ? "Ptr" : "Union{Ptr, AbstractArray{$typename}}") :
                       "Vector{$typename}"
        elseif stars > 0 && !haskey(ov, "size")
            # raw pointer to a PETSc-owned array (C handle type for arrays of PETSc objects)
            typename = "Ptr{"^stars * (is_handle(r, typename) ? r.handles[typename].c : typename) * "}"^stars
        else
            typename = "Vector{$typename}"
        end
    end
    if isarray && !isoutput && stars == 0 && is_handle(r, typename)
        h = r.handles[typename]
        name_ccall = "$(name)_"
        init = "$name_ccall = $(h.c)[v.ptr for v in $name]"
        typename = "Vector{$typename}"      # abstract_arg_type turns this into Vector{<:AbstractX}
    end
    # --- generic rules beyond the original heuristics ---------------------------------
    if !isarray && stars == 1 && is_handle(r, typename) && !isoutput && !is_destroy(fn)
        # a handle written back into a caller-supplied object (Get*, Duplicate into existing, ...)
        extract = "$(name).ptr = $(name_ccall)[]"
    end
    byref = get(ov, "byref", false) || (is_destroy(fn) && !isarray && stars == 1 && !is_handle(r, typename) &&
                                         !isoutput && typename != "Ptr{Cvoid}" && !a.isfunction &&
                                         !endswith(typename, "Fn") && typename != "Cvoid")
    if byref
        # opaque handle passed by reference: accept the handle or a Ref to it
        typename = "Union{$typename, Ref{$typename}}"
        name_ccall = "$(name)_"
        init = "$name_ccall = $name isa Base.RefValue ? $name : Ref{$(a.typename == typename ? typename : map_type(r, a.typename))}($name)"
        extract = ""
    end
    # a PETSc-owned PetscScalar array handed out by a Vec function has the vector's local size
    if isarray && isoutput && stars > 0 && !haskey(ov, "size") && fn.class == "Vec" && occursin("GetArray", fn.name) &&
       replace(typename, r"^(Vector|Ptr)\{" => "", "}" => "") == "PetscScalar"
        vecarg = findfirst(x -> map_type(r, x.typename) == "PetscVec" && x.stars == 0, fn.args)
        if vecarg !== nothing
            ov = copy(ov); ov["size"] = "VecGetLocalSize(petsclib, $(rename_arg(r, fn.args[vecarg].name)))"
        end
    end
    if isarray && isoutput && stars > 0 && (haskey(ov, "size") || get(ov, "nullinit", false))
        elt0 = replace(typename, r"^(Vector|Ptr)\{" => "", "}" => "")   # element type before decoration
        ishandle = is_handle(r, elt0)
        base = "Ptr{"^stars * (ishandle ? r.handles[elt0].c : elt0) * "}"^stars
        init = get(ov, "nullinit", false) ? "$name_ccall = Ref{$base}(C_NULL)" : "$name_ccall = Ref{$base}()"
        if haskey(ov, "size")
            pre = get(ov, "prelude", "")
            wrap = "unsafe_wrap(Array, $name_ccall[], $(ov["size"]); own = false)"
            if ishandle                     # array of PETSc handles -> Vector of Julia handles
                h = r.handles[elt0]
                body = "$name = $name_ccall[] == C_NULL ? $(h.julia){$(handle_params(h))}[] : [$(h.julia)(p, petsclib$(own_kwarg(r, fn.name))) for p in $wrap]"
                # an array of new references is the caller's: free it once the handles are copied
                borrows(r, fn.name) || (body *= "\n\t$name_ccall[] == C_NULL || PetscFree(petsclib, $name_ccall[])")
                typename = "Vector{$(h.julia)}"
            elseif elt0 == "Ptr{Cchar}" || (stars == 2 && elt0 == "Cchar")   # char** -> strings
                wrap = "unsafe_wrap(Array, $name_ccall[], $(ov["size"]); own = false)"
                body = "$name = $name_ccall[] == C_NULL ? String[] : [unsafe_string(p) for p in $wrap]"
                typename = "Vector{String}"
            else
                velt = "Ptr{"^(stars - 1) * elt0 * "}"^(stars - 1)      # element type of the wrapped array
                sz = strip(String(ov["size"]))
                nd = startswith(sz, "(") ? count(",", sz) + 1 : 1       # a tuple size gives an N-d array
                empty = nd == 1 ? "$velt[]" : "Array{$velt,$nd}(undef, $(join(fill("0", nd), ", ")))"
                body = "$name = $name_ccall[] == C_NULL ? $empty : $wrap"
                typename = nd == 1 ? "Vector{$velt}" : "Array{$velt,$nd}"
            end
            extract = (isempty(pre) ? "" : pre * "\n\t") * body
        end
    end
    if isarray && isoutput && stars == 0 && haskey(ov, "len")
        init = "$name = Vector{$(replace(typename, "Vector{" => "", "}" => ""))}(undef, $(ov["len"]))"
    end
    if !isarray && stars == 1 && haskey(ov, "len") && is_simple(r, typename)
        # `T *x` that PETSc fills with `len` values: a caller-allocated output array
        return FArg(name, name, "Vector{$typename}", "Ptr{$typename}", true,
                    "$name = Vector{$typename}(undef, $(ov["len"]))", "", true, stars, false)
    end
    if get(ov, "nullable", false) && !isoutput
        typename = startswith(typename, "Union{") ? typename : "Union{Ptr, $typename}"
    elseif get(ov, "required", false) && !isoutput && !isarray && stars == 0 && is_handle(r, typename) && isempty(init)
        # PETSc checks this argument for NULL only in a debug build; an optimized one crashes
        init = "$name.ptr == C_NULL && throw_null_handle($name, \"$(fn.name)\", \"$name\")"
    end
    # a guard emitted before the ccall, for an argument value the C function would mishandle
    haskey(ov, "check") && (init = isempty(init) ? String(ov["check"]) : String(ov["check"]) * "\n\t" * init)
    FArg(name, name_ccall, typename, ccall_str, isoutput, init, extract, isarray, stars, a.isfunction)
end

function classify_all(r::Rules, fn::Fn, input_vars, output_vars)
    args = FArg[classify(r, fn, a, input_vars, output_vars) for a in fn.args]
    # make argument names unique and non-empty (getAPI.py mis-parses e.g. `unsigned char R[]`)
    seen = Set{String}()
    for (i, a) in enumerate(args)
        name = isempty(a.name) ? "arg$i" : a.name
        base = name; k = 2
        while name in seen
            name = "$(base)_$k"; k += 1
        end
        push!(seen, name)
        if name != a.name
            sub(x) = replace(x, Regex("\\b" * a.name * "\\b") => name)
            args[i] = FArg(name, isempty(a.name) ? (a.name_ccall == a.name ? name : a.name_ccall) : sub(a.name_ccall),
                           a.typename, a.ccall_str, a.output, isempty(a.name) ? a.init : sub(a.init),
                           isempty(a.name) ? a.extract : sub(a.extract), a.isarray, a.stars, a.isfunction, a.inout)
        end
    end
    return args
end
