

"""
PEP stands for *p*artially *e*valuated (linear) *p*olynomial

f(V...,U...)

where f has already been evaluated at V.
f(V...,---) is stored as a vector of coefficients of the variables U,
with key V.

coefficients of the U polynomial are stored in order, with the constant term first,
i.e. 1 + 2U_1 + 3U_3 would be the vector [1,2,0,2]

coefficients of the U polynomials are of type T

The PEP interface
-----------------

PEP types are expected to implement the following methods

Base.getindex(V::Vector{Int})
allpoints()
allcomponents()
"""
abstract type AbstractPEP{T} end

"""
An EagerPEP{T} is a PEP with coefficients of type T.

An eager PEP computes all of its entries when it is created, and
is does not compute after that.

In the constructor, one may use threads to faster compute all
of the values.
"""
struct EagerPEP{T} <: AbstractPEP{T}
    Vs::Vector{Vector{Int}}
    # first term is constant, then each variable term
    Ucomponent::Dict{Vector{Int},Vector{T}}

    function EagerPEP{T}(Vs, compute; usethreads = false) where {T}
        #Ucomponent = Dict{Vector{Int},Vector{T}}()
        l = ReentrantLock()
        Ucomponent = Dict{Vector{Int},Vector{T}}()
        if usethreads
            Threads.@threads for V in Vs
                # println("Making R_u,$V")
                coeffs = compute(V)
                @lock l Ucomponent[V] = coeffs #TODO: make thread safe?
            end
        else
            # Ucomponent = Dict{Vector{Int},Vector{T}}()
            for V in Vs
                # println("Making R_u,$V")
                coeffs = compute(V)
                Ucomponent[V] = coeffs
            end
        end

        new{T}(Vs, Ucomponent)
    end
end

Base.getindex(P::EagerPEP, V::Vector{Int}) = P.Ucomponent[V] # catch error?

allpoints(P::EagerPEP) = P.Vs
allcomponents(P::EagerPEP) = P.Ucomponent


"""
A LazyPEP{T} is a PEP with coefficients of type T.

It computes entries on demand and shares the first published value for each
point. Concurrent misses may compute the same entry before it is published.
Cache inspection returns shallow snapshots. Treat point and coefficient vectors
as read-only.

Optionally, you may specify some Vs to be computed at creation time.
"""
struct LazyPEP{T} <: AbstractPEP{T}
    Vs::Vector{Vector{Int}}
    Ucomponent::Dict{Vector{Int},Vector{T}}
    compute::Function
    cache_lock::ReentrantLock

    function LazyPEP{T}(
        compute;
        eagerVs = Vector{Vector{Int}}(),
        usethreads = false,
    ) where {T}
        Vs = copy(eagerVs)
        Ucomponent = Dict{Vector{Int},Vector{T}}()
        cache_lock = ReentrantLock()

        if usethreads && !isempty(Vs)
            Threads.@threads for V in Vs
                coeffs = compute(V)
                @lock cache_lock Ucomponent[V] = coeffs
            end
        else
            for V in Vs
                coeffs = compute(V)
                Ucomponent[V] = coeffs
            end
        end

        new{T}(Vs, Ucomponent, compute, cache_lock)
    end
end

allpoints(P::LazyPEP) = @lock P.cache_lock copy(P.Vs)
allcomponents(P::LazyPEP) = @lock P.cache_lock copy(P.Ucomponent)

function Base.getindex(P::LazyPEP{T}, V::Vector{Int}) where {T}
    cached = @lock P.cache_lock get(P.Ucomponent, V, nothing)
    cached !== nothing && return cached

    coeffs = convert(Vector{T}, P.compute(V))
    return @lock P.cache_lock get!(P.Ucomponent, V) do
        push!(P.Vs, V)
        coeffs
    end
end

"""
An CachePEP is a PEP with coefficients of type S.

We assume that due to resource constraints we
cannot have very many terms of type S.
However, we can readily have things available in type T,
and we can convert between the two by taking S(t) for t
some term of type T.

The main example (for which this was designed) is when
S is a type that lives on the GPU and T is a corresponding
type that lives on the CPU.
Due to memory constraints we might not be able to have everything
allocated on the GPU at once, so we need to manage swapping over.

This cache takes a lazy loading approach, putting elements into
the cache when they are first accessed.

The cache also keeps data in place

Ucomponent - the cache
backing - the AbstractPEP{T} which is the backing
create - create an S for the very first time
convert - function that converts a T to an S
"""
struct CachePEP{T,S} <: AbstractPEP{S}
    Ucomponent::LRU{Vector{Int},Vector{S}}
    backing::AbstractPEP{T}
    create::Function
    convert::Function
    temp::Base.RefValue{Union{Vector{S},Nothing}}
    tempV::Base.RefValue{Union{Vector{Int},Nothing}}
    stale::Set{Tuple}

    function CachePEP{T,S}(backing, create, convert_entry, maxsize) where {T,S}
        temp = Ref{Union{Vector{S},Nothing}}(nothing)
        tempV = Ref{Union{Vector{Int},Nothing}}(nothing)
        recover = (key, value) -> recover!(tempV, temp, key, value)
        Ucomponent = LRU{Vector{Int},Vector{S}}(maxsize = maxsize, finalizer = recover)
        # Ucomponent = LFUDA{Vector{Int},Vector{S}}(maxsize=maxsize)

        new{T,S}(Ucomponent, backing, create, convert_entry, temp, tempV, Set{Tuple}())
    end
end

allpoints(P::CachePEP) = allpoints(P.backing)
cachedpoints(P::CachePEP) = keys(P.Ucomponent)

allcomponents(P::CachePEP) = allcomponents(P.backing)
cachedcomponents(P::CachePEP) = P.Ucomponent

function recover!(keyref::Ref, valueref::Ref, key::Vector, value::Vector)
    println("Recovering $key")
    keyref[] = key
    valueref[] = value
end

function Base.getindex(P::CachePEP, V::Vector{Int})
    key = Tuple(V)
    cache_hit = haskey(P.Ucomponent, V)
    temp_hit = V == P.tempV[]
    default = () -> begin
        # cache miss!
        if V == P.tempV[]
            println("re-adding CachePEP entry at $V")
            t = P.temp[]
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        elseif P.tempV[] == nothing
            println("creating CachePEP entry at $V")
            P.create(P.backing[V])
        else
            println("copying CachePEP entry at $V")
            # in this case, tempV is already initialized
            P.convert(P.temp[], P.backing[V])
            t = P.temp[]
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        end
    end

    component = get!(default, P.Ucomponent, V)
    if key in P.stale
        if cache_hit || temp_hit
            P.convert(component, P.backing[V])
        end
        delete!(P.stale, key)
    end
    return component
end

"""
An LFUDACachePEP is a PEP with coefficients of type S.

We assume that due to resource constraints we
cannot have very many terms of type S.
However, we can readily have things available in type T,
and we can convert between the two by taking S(t) for t
some term of type T.

The main example (for which this was designed) is when
S is a type that lives on the GPU and T is a corresponding
type that lives on the CPU.
Due to memory constraints we might not be able to have everything
allocated on the GPU at once, so we need to manage swapping over.

This cache takes a lazy loading approach, putting elements into
the cache when they are first accessed.

The cache also keeps data in place

Ucomponent - the cache
backing - the AbstractPEP{T} which is the backing
create - create an S for the very first time
convert - function that converts a T to an S
"""
struct LFUDACachePEP{T,S} <: AbstractPEP{S}
    Ucomponent::LFUDA{Vector{Int},Vector{S}}
    backing::AbstractPEP{T}
    create::Function
    convert::Function
    temp::Base.RefValue{Union{Vector{S},Nothing}}
    tempV::Base.RefValue{Union{Vector{Int},Nothing}}

    function LFUDACachePEP{T,S}(backing, create, convert_entry, maxsize) where {T,S}
        temp = Ref{Union{Vector{S},Nothing}}(nothing)
        tempV = Ref{Union{Vector{Int},Nothing}}(nothing)
        recover = (key, value) -> lfuda_recover!(tempV, temp, key, value)
        Ucomponent = LFUDA{Vector{Int},Vector{S}}(maxsize = maxsize, finalizer = recover)
        # Ucomponent = LFUDA{Vector{Int},Vector{S}}(maxsize=maxsize)

        new{T,S}(Ucomponent, backing, create, convert_entry, temp, tempV)
    end
end

allpoints(P::LFUDACachePEP) = allpoints(P.backing)
cachedpoints(P::LFUDACachePEP) = keys(P.Ucomponent)

allcomponents(P::LFUDACachePEP) = allcomponents(P.backing)
cachedcomponents(P::LFUDACachePEP) = P.Ucomponent

function lfuda_recover!(keyref::Ref, valueref::Ref, key::Vector, value::Vector)
    println("Recovering $key")
    keyref[] = key
    valueref[] = value
end

function Base.getindex(P::LFUDACachePEP, V::Vector{Int})
    default = () -> begin
        # cache miss!
        if V == P.tempV[]
            # println("re-adding LFUDACachePEP entry at $V")
            t = P.temp[]
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        elseif P.tempV[] == nothing
            # println("creating LFUDACachePEP entry at $V")
            P.create(P.backing[V])
        else
            # println("copying LFUDACachePEP entry at $V")
            # in this case, tempV is already initialized
            P.convert(P.temp[], P.backing[V])
            t = P.temp[]
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        end
    end

    get!(default, P.Ucomponent, V)
end

"""
PregenLazyPEP{T}

This isn't documented yet, but presumably it allows for pregeneration
"""
mutable struct PregenLazyPEP{T} <: AbstractPEP{T}
    Vs::Vector{Vector{Int}}
    Ucomponent::Dict{Vector{Int},Vector{T}}
    compute::Union{Function,Nothing}
    stale::Set{Tuple}

    function PregenLazyPEP{T}(compute; Vs = Vector{Vector{Int}}()) where {T}
        Ucomponent = Dict{Vector{Int},Vector{T}}()
        new{T}(Vs, Ucomponent, compute, Set{Tuple}())
    end
end

allpoints(P::PregenLazyPEP) = P.Vs
allcomponents(P::PregenLazyPEP) = P.Ucomponent

function Base.getindex(P::PregenLazyPEP, V::Vector{Int})
    if haskey(P.Ucomponent, V)
        coeffs = P.Ucomponent[V]
        key = Tuple(V)
        if key in P.stale
            _copy_ruv_component!(coeffs, P.compute(V))
            delete!(P.stale, key)
        end
        return coeffs
    end

    coeffs = P.compute(V)

    push!(P.Vs, V)
    P.Ucomponent[V] = coeffs

    return coeffs
end

function _copy_ruv_matrix!(destination::CuModArray, source)
    copyto!(destination, source)
    return destination
end

function _copy_ruv_matrix!(destination::KaratsubaArray, source)
    Karatsuba_copyto!(destination, source)
    return destination
end

function _copy_ruv_matrix!(destination, source)
    copyto!(destination, source)
    return destination
end

function _copy_ruv_component!(destination, source)
    length(destination) == length(source) ||
        throw(DimensionMismatch("the R_uv component count changed"))
    for i in eachindex(destination, source)
        _copy_ruv_matrix!(destination[i], source[i])
    end
    return destination
end

"""
    bind_ruv_function!(pep, compute)

Rebind a preconfigured PEP to a polynomial-specific R_uv function while
marking cached components stale so they refresh in their existing matrix
allocations when next accessed.
"""
function bind_ruv_function!(pep::PregenLazyPEP, compute)
    for V in pep.Vs
        push!(pep.stale, Tuple(V))
    end
    pep.compute = compute
    return pep
end

function bind_ruv_function!(pep::CachePEP, compute)
    bind_ruv_function!(pep.backing, compute)
    for V in cachedpoints(pep)
        push!(pep.stale, Tuple(V))
    end
    if pep.tempV[] !== nothing
        push!(pep.stale, Tuple(pep.tempV[]))
    end
    return pep
end


"""
A LRULazyPEP{T} is a PEP with coefficients of type T.

It computes each entry the first time it gets accessed, like a LazyPEP.

Optionally, you may specify some Vs to be computed at creation time.

It only keeps maxsize entries, overwriting them each after the cache is full.

Like a (LRU) CachePEP, it keeps an extra entry so that no allocation is required.

the `compute` function here must have an extra optional parameter for the array which
the computed thing will be copied into.
"""
struct LRULazyPEP{T} <: AbstractPEP{T}
    Vs::Vector{Vector{Int}}
    Ucomponent::LRU{Vector{Int},Vector{T}}
    compute::Function
    temp::Base.RefValue{Union{Vector{T},Nothing}}
    tempV::Base.RefValue{Union{Vector{Int},Nothing}}

    function LRULazyPEP{T}(
        compute,
        maxsize;
        eagerVs = Vector{Vector{Int}}(),
        usethreads = false,
    ) where {T}
        recover = (key, value) -> recover!(tempV, temp, key, value) # reuse the one from (LRU) CachePEP
        Ucomponent = LRU{Vector{Int},Vector{T}}(maxsize = maxsize, finalizer = recover)
        temp = Ref{Union{Vector{T},Nothing}}(nothing)
        tempV = Ref{Union{Vector{Int},Nothing}}(nothing)

        if usethreads && 0 < length(eagerVs)
            #OhMyThreads.tforeach(eagerVs) do V
            Threads.@threads for V in eagerVs
                coeffs = compute(V)
                Ucomponent[V] = coeffs #TODO: make thread safe?
            end
        else
            for V in eagerVs
                coeffs = compute(V)
                Ucomponent[V] = coeffs
            end
        end

        new{T}(eagerVs, Ucomponent, compute, temp, tempV)
    end
end

allpoints(P::LRULazyPEP) = P.Vs
allcomponents(P::LRULazyPEP) = P.Ucomponent

function Base.getindex(P::LRULazyPEP, V::Vector{Int})
    default = () -> begin
        # cache miss!
        if V == P.tempV[]
            println("re-adding LRULazyPEP entry at $V")
            t = P.temp[]
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        elseif P.tempV[] == nothing
            println("creating LRULazyPEP entry at $V")
            P.Ucomponent[V] = P.compute(V)
            # P.create(P.backing[V])
        else
            println("copying LRULazyPEP entry at $V")
            # in this case, tempV is already initialized
            # P.convert(P.temp[],P.backing[V])
            t = P.temp[]
            P.Ucomponent[V] = P.compute(V, copyto = t)
            P.temp[] = nothing
            P.tempV[] = nothing
            t
        end
    end

    get!(default, P.Ucomponent, V)
end
