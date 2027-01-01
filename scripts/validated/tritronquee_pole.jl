# The last regular step and two one-sided pole comparisons.
function negative(rows)
    setprecision(BigFloat,512) do
        alt(c)=sum((-1)^(j-1)*c[j] for j in eachindex(c))
        D = big(10)^86
        y,v = BigFloat(alt(last(rows).p)//D),BigFloat(8alt(last(rows).q)//(3D))
        z = zero(BigFloat)
        for _ in 1:3
            z,y,v = realshift(z,y,v,-big"0.25")
        end
        a = realjet(z,y,v,235)
        p = [round(BigInt,a[i+1]*big"0.75"^i*D) for i in 0:length(a)-1]
        q = [i*p[i+1] for i in 1:length(p)-1]
        @assert sum(abs,p)<2D
        d=zeros(BigInt,2length(p)-1)
        for i in eachindex(p), j in eachindex(p)
            d[i+j-1] -= 216p[i]*p[j]
        end
        for i in 1:length(q)-1
            d[i] += 64D*i*q[i+1]
        end
        d[1] -= 27D^2
        d[2] += 27D^2
        @assert sum(abs,d)*big(10)^60 < D^2
        return (;p,q,y=alt(p)//D,v=4alt(q)//(3D))
    end
end

# A Laurent polynomial fitted only to obtain a trial coefficient. Lean
# checks the differential inequalities and both endpoint comparisons.
function barriers(arc)
    setprecision(BigFloat,512) do
        T,D = big(10)^30,big(10)^86
        M = big"2384168769568816639299145852449"
        p = big"2.38416876956881663929914585244876719041040881473785"
        s = p-3//2
        function laurent(c)
            a = zeros(BigFloat,201)
            a[1:3] .= (-p/10,one(p)/6,c)
            for k in 4:length(a)-1
                a[k+1] = 6sum(a[i+1]*a[k-3-i] for i in 0:k-4)/((k+2)*(k+1)-12)
            end
            return a
        end
        f(c) = 1/s^2+s^2*evalpoly(s,laurent(c))-arc.y
        c,b=zero(p),one(p)/100
        for _ in 1:10
            x,y=f(c),f(b)
            abs(x)<big"1e-100" && break
            c,b = c-x*(c-b)/(x-y),c
        end
        a = laurent(c)
        return map((1,-1)) do sign
            n = M-sign-3T÷2
            r = BigFloat(n//T)
            u = [round(BigInt,D*a[i+1]*r^i) for i in 0:length(a)-1]
            w = [i*u[i+1] for i in 1:length(u)-1]
            @assert 2sum(abs,u) ≤ D
            @assert sign*(1/r^2+r^2*sum(u)/D-arc.y) > big"1e-31"
            @assert sign*(arc.v+2/r^3-r*(2sum(u)+sum(w))/D) > big"1e-31"
            return (;n,sign,u,w)
        end
    end
end

function printnegative(io,rows,U,W)
    list(x) = "["*join(x,",")*"]"
    arc = negative(rows)
    println(io,"""
    namespace PadeTaylor.Validated.Tritronquee
    set_option maxRecDepth 8000
    set_option maxHeartbeats 0
    def arc : Negative := ⟨$(list(arc.p)),$(list(arc.q))⟩
    theorem arc_check : arc.check = true := by decide +kernel
    theorem arc_start : arc.start ($U) ($W) := by decide +kernel
    theorem negative : ∀ u, Tritronquee u → ∀ x : ℝ, -3/2 ≤ x → AnalyticAt ℂ u x :=
      fun _ H => (Negative.arc RealRow.origin arc_check arc_start H).1
    #check negative
    #print axioms negative
    """)
    for (;n,sign,u,w) in barriers(arc)
        b = sign > 0 ? "upper" : "lower"
        println(io,"""
        def $b : Laurent := ⟨$n,$(list(u)),$(list(w))⟩
        theorem $(b)_check : $b.check = true := by decide +kernel
        theorem $(b)_good : $b.good arc ($sign) := by decide +kernel""")
    end
    println(io,"""
    theorem digits : TritronqueeDigits :=
      digits_of_certificate RealRow.origin RealRow.regular arc_check arc_start
        (by decide +kernel) (by decide +kernel) lower_good lower_check upper_good upper_check
    #check digits
    #print axioms digits
    end PadeTaylor.Validated.Tritronquee""")
end
