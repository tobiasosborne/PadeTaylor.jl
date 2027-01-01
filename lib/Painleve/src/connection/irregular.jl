# The PIII and PV spectral gauges and the diagonal invariants are derived
# in bounds.md. Keep the marking of the two ends when comparing them.
export monodromy_data

_diag(a) = _sl(a,zero(a),zero(a))
_det2((a,b,c,d)) = a*d-b*c
_inv2(M) = ((a,b,c,d) = M; (d,-b,-c,a) ./ _det2(M))
_frame((a,c),(b,d)) = (a,b,c,d)
_conjugate(F,M) = _mul(_inv2(F),_mul(M,F))
_ordinary(z) = Complex{BigFloat}(BigFloat(real(z)),BigFloat(imag(z)))

function _loop(P,poles,path;degree)
    K = parent(P[1][1])
    M = _eye(K(1))
    for j in 2:length(path)
        M = _mul(_transfer(P,poles,K(path[j-1]),K(path[j]);degree),M)
    end
    return M
end

# One turn at a rank-one irregular end. Bring columns first to an
# exterior circle, then around it to the common point, on the given lift.
function _rank_one(C,D,b,poles,base;bits,degree,reciprocal=false,kwargs...)
    chart = _exterior(C,D,b;bits,kwargs...)
    K = parent(b[1])
    lead = ComplexF64(_ordinary(b[1]))
    θ = reciprocal ? -1-angle(-lead)/π : -angle(lead)/π
    endpoint = angle(base)/π
    cols = map(-1:2) do j
        t = θ+j
        λ,y,_ = _recessive(chart,t,iseven(j) ? -1 : 1)
        n = max(1,ceil(Int,6abs(t-endpoint)))
        for k in n:-1:0
            z = k == 0 ? K(base) : abs(K(base))*exp(K(im)*_pi(λ)*(endpoint+(t-endpoint)*k/n))
            y = _act(_transfer(C[1:1],poles,λ,z;degree),y)
            λ = z
        end
        y
    end
    return _multipliers(cols), _frame(cols[1],cols[2])
end

function _stokes(e::Equation{3}, z,u,v; bits,degree,kwargs...)
    K = parent(z)
    α,β,γ,δ = K.(parameters(e))
    p,c = sqrt(γ)/4,sqrt(-δ)/4
    m,n = -(α/(8p)+1)/2,β/(16c)
    a = ((1+4m)*u/z-4p*u^2-v)/4
    b = u/z
    d = (c^2-a^2)/b
    V = (2c*n-2m*a-d)/b
    R,T = _sl(m,one(z),V), _sl(a,b,d)
    return _third_spectrum(z,p,c,m,n,R,T,(b,b,c-a,-c-a);bits,degree,kwargs...)
end

# U diagonalizes T in the order (c,-c). At a movable zero use the
# triangular frame below, since the ordinary eigenvector formula vanishes.
function _third_spectrum(z,p,c,m,n,R,T,U;bits,degree,kwargs...)
    C = [_diag(p*z),R,z .* T]
    s,F = _rank_one(C,[one(z)],[p*z,m],((zero(z),R,C[3]),),1;bits,degree,kwargs...)
    D = [_diag(-c*z),.-_conjugate(U,R),.-_conjugate(U,C[1])]
    t,G = _rank_one(D,[one(z)],[-c*z,-n],((zero(z),D[2],D[3]),),1;bits,degree,reciprocal=true,kwargs...)
    M = _mul(_inv2(F),_mul(U,G))
    return (; infinity=s, zero=t, connection=M, exponents=(m,-n),
              invariants=(prod(s),prod(t),M[1]*M[4]/_det2(M)))
end

# Normalized complete PIII at q(x)=0, dq/dx=-2. The remaining free
# coordinate is the 1/λ² coefficient C of the spectral determinant.
function _third_zero(x,C,θ₀,θ∞;bits,degree=max(96,cld(bits,2)),kwargs...)
    p = one(x)/2
    m,n = -θ∞/2,-θ₀/2
    d = (n-m)/x
    R = _sl(m,x,x*(C/4-p)-m^2/x)
    T = _sl(p,zero(x),d)
    U = (one(x),zero(x),d,one(x))
    return _third_spectrum(x,p,p,m,n,R,T,U;bits,degree,kwargs...)
end

function _stokes(e::Equation{5}, z,u,v; bits,degree,kwargs...)
    K = parent(z)
    α,β,γ,δ = K.(parameters(e))
    k = sqrt(-2δ)
    l,r = sqrt(2α),sqrt(-2β)
    m = (l+r)/2
    A,B = (1-γ/k+r-l)/4,(1-γ/k-r+l)/4
    a = (m-(z*(v-k*u)/(1-u)+(1+u)*(A+B))/(1-u))/2
    R = _sl(a,-(a+A),a-A)
    S = _sl(m-a,-u*(m-a+B),(m-a-B)/u)
    L = _diag(k*z/2)
    C = [L,R .+ S .- L,.-R]
    poles = ((zero(z),R,nothing),(one(z),S,nothing))
    s,F = _rank_one(C,[one(z),-one(z)],[k*z/2,m],poles,2im;bits,degree,kwargs...)
    loops = ntuple(2) do j
        path = lasso(2im,j-1;radius=0.25,n=8)
        _conjugate(F,_loop([L],poles,path;degree))
    end
    return (; infinity=s, loops, exponents=(A,B,m),
              invariants=(prod(s),loops[1][1],loops[2][1]))
end

function _stokes(e::Equation{6}, z,u,v; bits,degree,theta=nothing)
    K = parent(z)
    α,β,γ,δ = K.(parameters(e))
    θ = isnothing(theta) ? (sqrt(-2β),sqrt(1-2δ),sqrt(2γ),1+sqrt(2α)) : Tuple(K.(theta))
    a,b,c,d = θ
    all(Nemo.contains_zero, ((d-1)^2-2α,a^2+2β,c^2-2γ,b^2+2δ-1)) ||
        throw(ArgumentError("Incompatible PVI exponents"))
    residues = PadeTaylor._pvi_residues(z,u,v,θ...)
    poles = map((zero(z),z,one(z)), residues) do x,A
        (x,(A[1,1],A[1,2],A[2,1],A[2,2]),nothing)
    end
    loops = map(PadeTaylor._pvi_loops(_ordinary(z))) do path
        _loop([_diag(zero(z))],poles,path;degree)
    end
    pairs = map(((1,2),(2,3),(1,3))) do (i,j)
        M = _mul(loops[i],loops[j])
        M[1]+M[4]
    end
    return (; theta=θ, pairs, loops)
end

"""
    monodromy_data(e, z, (u,v); bits=256, error=0, ...)
    monodromy_data(e, germ; ...)
    monodromy_data(e, atlas, z; ...)

Enclosed direct map in Arb arithmetic, for the direct coordinate.
PI, II and IV return `stokes`. PIII (γδ ≠ 0) returns two pairs of
Stokes multipliers, a connection matrix, formal exponents and diagonal
gauge invariants. PV (δ ≠ 0) returns one pair and two positive meridians
in the same recessive basis. Matrices are row-major tuples. PVI returns
the enclosed character and three meridians in PadeTaylor's marking,
with optional `theta` for the choice of exponent signs. Use ordinary
points away from singularities of the residue gauge. The square roots
of equation parameters use principal branches. See bounds.md for the
definition of each gauge.
"""
function monodromy_data(e::Equation,args...;kwargs...)
    coordinate(e) isa Direct || throw(ArgumentError("Transport the germ to Direct() first"))
    return stokes(e,args...;kwargs...)
end
