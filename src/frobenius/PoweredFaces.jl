# Powered representatives for the experimental projective operator.
function _sv_powered_scalar(f, p, hmin, digits; short = false)
    # A splitting layer k costs >= k digits below p, >= p-2 thereafter.
    # The input supplies h additional digits. No factorial guards for k < p.
    digits-hmin<=p-2 || throw(ArgumentError("tail beyond integral small layers"))
    count=max(0, digits-hmin-1)
    count<p || throw(ArgumentError("factorial guard required"))
    R=base_ring(parent(f))
    q=BigInt(modulus(R))
    F=one(f)
    step=F
    if short
        for _ = 1:(count>0 ? p : 0)
            step*=f
        end
    elseif count>0
        step=f^p
    end
    offset=ntuple(_->p, nvars(parent(f))) # cancel the upstream -1
    unit=_sperber_voight_factorial_units(Set(p*j for j = 0:count), p, q)
    S=[zero(f) for i = 0:count]
    for i = 0:count
        C=if short && i==2 && count==2
            _sv_powered_pairs(step, p, Val(nvars(parent(f))))
        else
            i==0 ? F : _sperber_voight_cartier(F, offset, p)
        end
        t=C*R(invmod(unit[p*i], q))
        for j = 0:(count-i)
            S[1+i+j]+=t*R((-1)^(i+j)*invmod(factorial(big(j)), q))
            j<count-i && (t*=f)
        end
        if i<count && !(short && count==2 && i==1)
            if short && i>0
                for _ = 1:p
                    F*=f
                end
            else
                F*=step
            end
        end
    end
    for (k, s) in enumerate(S), c in coefficients(s)
        iszero(mod(lift(ZZ, c), p^(k-1))) || error("splitting divisibility")
    end
    S
end

function _sv_powered_single(setup, exponent::NTuple{N,Int}) where {N}
    h=div(sum(exponent)+N, setup.degree)
    layers=[Dict{NTuple{N,Int},BigInt}() for k = 1:h]
    layers[h][exponent]=big(1)
    dense_reduce(setup, layers, h, :basis, (;))
end

function _sv_powered_images(setup, S, p, R, ::Val{N}; unscaled = false) where {N}
    r=length(setup.basis)
    B=zero_matrix(R, r, r)
    for (i, mu) in enumerate(setup.basis)
        h=div(sum(mu), setup.degree)
        layers=[Dict{NTuple{N,Int},BigInt}() for k = 1:(h+length(S)-1)]
        for (j, s) in enumerate(S), k = 1:length(s)
            m=exponent_vector(s, k)
            e=ntuple(a->m[a]+mu[a]-1, Val(N))
            value=BigInt(lift(ZZ, coeff(s, k)*R(unscaled ? 1 : (-big(p))^h)))
            iszero(value) || (layers[h+j-1][e]=value)
        end
        _sperber_voight_reduce_column!(B, i, setup, layers)
    end
    B
end

function _sv_powered_direct(T, setup, f, p, digits)
    for (i, mu) in enumerate(setup.basis)
        v=_sv_powered_single(setup, map(x->p*x-1, mu))
        for j in eachindex(v)
            T[j, i]=v[j]
        end
    end
    T
end

function _sv_powered_solve(
    f,
    digits,
    method = _sv_powered_direct;
    prepare = _sperber_voight_reduction,
    scalar = _sv_powered_scalar,
    series_precision = nothing,
)
    series_precision===nothing || throw(ArgumentError("requires the full tail"))
    p=Int(characteristic(base_ring(parent(f))))
    n=nvars(parent(f))
    is_homogeneous(f) &&
    !iszero(f) &&
    p>total_degree(f)>=2 &&
    digits>0 &&
    Oscar.degree(base_ring(parent(f)))==1 || throw(ArgumentError("unsupported input"))
    L=_sperber_voight_lift(f, p, digits)
    setup=prepare(L, p, digits, Val(n))
    basis=setup.basis
    r=length(basis)
    R=base_ring(parent(L))
    S=scalar(L, p, div(sum(first(basis)), setup.degree), digits)
    B=_sv_powered_images(setup, S, p, R, Val(n))
    T=method(zero_matrix(R, r, r), setup, L, p, digits)
    detT=BigInt(lift(ZZ, Oscar.det(T)))
    detT%p!=0 || throw(ArgumentError("singular powered basis"))
    A=B*inv(T)
    A*T==B || error("residual")
    (; matrix = A, basis)
end

# Use Oscar's word-size residue ring only for the polynomial powers,
# and convert the small scalar layers back to upstream's coefficient ring.
function _sv_change_modulus(P, f)
    ctx=MPolyBuildCtx(P)
    for i = 1:length(f)
        push_term!(ctx, base_ring(P)(lift(ZZ, coeff(f, i))), exponent_vector(f, i))
    end
    finish(ctx)
end
function _sv_powered_word(f, p, h, digits)
    q=big(p)^digits
    q<=typemax(Int) || throw(ArgumentError("word modulus"))
    R, _=residue_ring(ZZ, Int(q))
    P, _=polynomial_ring(R, string.(gens(parent(f))); cached = false)
    S=_sv_powered_scalar(_sv_change_modulus(P, f), p, h, digits; short = true)
    [_sv_change_modulus(parent(f), s) for s in S]
end

# The p-section of step^2 needs only complementary residue buckets.
function _sv_powered_pairs(step, p, ::Val{N}) where {N}
    R=base_ring(parent(step))
    q=Int(modulus(R))
    E=NTuple{N,Int}
    buckets=Dict{E,Vector{Tuple{E,Int}}}()
    for i = 1:length(step)
        e=Tuple(exponent_vector(step, i))
        key=mod.(e, p)
        push!(get!(()->Tuple{E,Int}[], buckets, key), (e, Int(lift(ZZ, coeff(step, i)))))
    end
    out=Dict{E,Int}()
    for (a, rows) in buckets
        b=mod.(map(-, a), p)
        haskey(buckets, b) || continue
        for (u, c) in rows, (v, t) in buckets[b]
            e=div.(u .+ v, p)
            out[e]=Int(rem(get(out, e, 0)+widemul(c, t), q))
        end
    end
    ctx=MPolyBuildCtx(parent(step))
    for (e, c) in out
        iszero(c) || push_term!(ctx, R(c), collect(e))
    end
    finish(ctx)
end

# Same degrees, order and relation objects as upstream. Choose a row basis via
# a second field elimination. Its witnesses need not be the same as upstream's.
function _sv_fast_complements(f, p, q, degrees, dim::Val{N}) where {N}
    d=total_degree(f)
    R, _=residue_ring(ZZ, Int(q))
    K=Oscar.Nemo.Native.GF(p)
    basis=NTuple{N,Int}[]
    relations=Dict{NTuple{N,Int},_SparseJacobianRelation{N}}()
    for degree in degrees
        terms=[ntuple(i->Int(e[i]), dim) for e in gen_exp_vec(N, degree, :lex)]
        indices=Dict(e=>i for (i, e) in enumerate(terms))
        cofs=degree<d-1 ? NTuple{N,Int}[] :
             [ntuple(i->Int(e[i]), dim) for e in gen_exp_vec(N, degree-d+1, :lex)]
        generators=[(i, b) for i = 1:N for b in cofs]
        l=length(terms)
        A=zero_matrix(R, length(generators), l)
        Ap=zero_matrix(K, length(generators), l)
        df=[derivative(f, i) for i = 1:N]
        for (i, (j, b)) in enumerate(generators), k = 1:length(df[j])
            a=indices[Tuple(exponent_vector(df[j], k)) .+ b]
            value=Int(lift(ZZ, coeff(df[j], k)))
            A[i, a]=value
            Ap[i, a]=value
        end
        J=isempty(generators) ? Int[] : pivot_columns(Ap)
        I=isempty(J) ? Int[] : pivot_columns(transpose(Ap[:, J]))
        free=setdiff(1:l, J)
        r=length(J)
        first=length(basis)
        append!(basis, terms[free])
        for (i, j) in enumerate(free)
            relations[terms[j]]=_SparseJacobianRelation{N}([(first+i, big(1))], [])
        end
        isempty(J) && continue
        mat=A[I, J]
        F=inv(Ap[I, J])
        X=zero_matrix(R, r, r)
        for i = 1:r, j = 1:r
            X[i, j]=Int(lift(ZZ, F[i, j]))
        end
        t=big(p)
        while t<q
            X=2*X-X*(mat*X)
            t*=t
        end
        isone(X*mat) || error("Jacobian inverse")
        Z=X*A[I, free]
        A[:, J]*Z==A[:, free] || throw(ArgumentError("nonfree Jacobian"))
        for (i, j) in enumerate(J)
            standard=[
                (first+k, BigInt(lift(ZZ, -Z[i, k]))) for
                k in eachindex(free) if !iszero(Z[i, k])
            ]
            cof=[
                (generators[I[k]]..., BigInt(lift(ZZ, X[i, k]))) for
                k = 1:r if !iszero(X[i, k])
            ]
            relations[terms[j]]=_SparseJacobianRelation{N}(standard, cof)
        end
    end
    (; basis, relations)
end
function _sv_word_setup(L, p, digits, dim::Val{N}) where {N}
    d=total_degree(L)
    q=big(p)^digits
    c=N*(d-2)+1
    top=_sv_fast_complements(L, p, q, c:c, dim)
    isempty(top.basis) || throw(ArgumentError("singular hypersurface"))
    inv=_SparseJacobianRightInverse(c, q, Dict(k=>v.cofactors for (k, v) in top.relations))
    low=_sv_fast_complements(L, p, q, mod(-N, d):d:(c-1), dim)
    _SperberVoightReduction(d, inv, [x .+ 1 for x in low.basis], low.relations)
end

# High-pole reduction. All powers use x^(mu-1), including the final projection.
# Outside a face I the unshifted variables of the current state have exponent zero.
function _sv_face_rules!(
    index,
    rules,
    standards,
    f,
    terms,
    axes,
    p,
    q,
    d,
    ::Val{N},
    ::Val{K},
) where {N,K}
    mask=ntuple(i->Int(i in axes), N)
    select(e) = ntuple(i->e[axes[i]], K)
    extend(b) = ntuple(i->mask[i]==0 ? 0 : b[findfirst(==(i), axes)]+1, N)
    P, _=polynomial_ring(base_ring(parent(f)), ["a$i" for i = 1:K]; cached = false)
    builder=MPolyBuildCtx(P)
    outside=[Tuple{NTuple{N,Int},Int}[] for i = 1:N]
    for (e, c) in terms
        if sum(select(e))==d
            push_term!(builder, base_ring(P)(c), collect(select(e)))
        else
            for i in axes
                e[i]>0 && push!(outside[i], (ntuple(j->e[j]-(i==j), N), e[i]*c))
            end
        end
    end
    section=finish(builder)
    iszero(section) && throw(ArgumentError("zero face $axes"))
    limit=K*(d-2)+1
    a=_sv_fast_complements(section, p, big(q), 0:limit, Val(K))
    length(a.basis)==(d-1)^K || throw(ArgumentError("bad face $axes"))
    std=extend.(a.basis)
    append!(standards, std)
    id(e) = get!(index, e, length(index)+1)
    for (z, r) in a.relations
        m=id(extend(z))
        isempty(r.cofactors) && continue
        # Each edge sends its source to t with coefficient c + shift[axis]*b.
        fixed=Dict{Int,Int}()
        edges=NTuple{4,Int}[]
        for (i, c) in r.basis_terms
            fixed[id(std[i])]=Int(c)
        end
        for (i, b, c) in r.cofactors
            t=extend(b)
            j=axes[i]
            factor=-Int(c)
            push!(edges, (id(ntuple(k->t[k]-(j==k), N)), factor*t[j], j, factor))
            for (gamma, y) in outside[j]
                key=id(t .+ gamma)
                fixed[key]=rem(get(fixed, key, 0)+widemul(factor, y), q)
            end
        end
        for (target, c) in fixed
            c!=0 && push!(edges, (target, c, 1, 0))
        end
        rules[m]=edges
    end
end

function _sv_powered_faces(T, setup::_SperberVoightReduction{N}, L, p, digits) where {N}
    d=setup.degree
    q=Int(big(p)^digits)
    # Reduce the affine multiplier before the product. Widen beyond 2 billion.
    N<=6 && d<=4 && p<=101 && q<=11_000_000_000 && Sys.WORD_SIZE==64 ||
        throw(ArgumentError("word envelope"))
    z=ntuple(i->0, N)
    index=Dict(z=>1)
    rules=Dict{Int,Vector{NTuple{4,Int}}}()
    standards=[z]
    terms=[(Tuple(exponent_vector(L, i)), Int(lift(ZZ, coeff(L, i)))) for i = 1:length(L)]
    for bits = 1:(2^N-1)
        axes=[i for i = 1:N if isodd(bits>>(i-1))]
        _sv_face_rules!(
            index,
            rules,
            standards,
            L,
            terms,
            axes,
            p,
            q,
            d,
            Val(N),
            Val(length(axes)),
        )
    end
    @assert length(standards)==d^N && length(index)==length(rules)+length(standards)
    labels=sort!(collect(keys(index)); by = e->(-sum(e), count(>(0), e), e))
    active=[(index[e], rules[index[e]]) for e in labels if haskey(rules, index[e])]
    src=[index[e] for e in standards]
    inc=[[index[ntuple(i->e[i]+(i==j), N)] for e in standards] for j = 1:N]
    curr=zeros(Int, length(index))
    dest=similar(curr)
    for (col, mu) in enumerate(setup.basis)
        fill!(curr, 0)
        curr[1]=1
        shift=collect(p .* mu .- 1)
        for j in sortperm(shift; rev = true)
            while shift[j]>0
                shift[j]-=1
                fill!(dest, 0)
                for (s, t) in zip(src, inc[j])
                    dest[t]=curr[s]
                end
                for (i, edges) in active
                    x=dest[i]
                    iszero(x) && continue
                    for (t, c, k, b) in edges
                        y=rem(c+shift[k]*b, q)
                        dest[t]=q<=2_000_000_000 ? rem(dest[t]+x*y, q) :
                                Int(rem(dest[t]+widemul(x, y), q))
                    end
                end
                curr, dest=dest, curr
            end
        end
        hmax=N
        layers=[Dict{NTuple{N,Int},BigInt}() for _ = 1:hmax]
        for (e, i) in zip(standards, src)
            curr[i]==0 && continue
            h, r=divrem(sum(e)+N, d)
            @assert r==0
            layers[h][e]=big(mod(curr[i], q))
        end
        _sperber_voight_reduce_column!(T, col, setup, layers)
    end
    T
end

function _sv_powered_checked(f, p, N, d, digits, series_precision)
    isnothing(series_precision) ||
        throw(ArgumentError("powered faces require automatic truncation"))
    (N, d) in ((3, 4), (4, 4), (6, 3)) &&
    7<=p<=101 &&
    p>d &&
    3<=digits<=5 &&
    Sys.WORD_SIZE==64 &&
    digits-cld(N, d)<=p-2 || throw(ArgumentError("outside the powered precision envelope"))
    # Use the support count as a second upper bound on the number of monomials.
    layers = digits-cld(N, d)-1
    largest = max(0, layers==2 ? p : layers*p)
    min(binomial(big(d*largest+N-1), N-1), binomial(big(largest+length(f)-1), largest))<=10^6 ||
        throw(ArgumentError("powered polynomial budget"))
    return _sv_powered_solve(
        f,
        digits,
        _sv_powered_faces;
        prepare = _sv_word_setup,
        scalar = _sv_powered_word,
    )
end
