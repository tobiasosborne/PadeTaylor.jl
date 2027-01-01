# The exact residual checked by Lean is
# 512D P″ − 432P² + 27D²(2k+1+s), for z=3(2k+1+s)/8.
function realjet(z,y,v,n)
    a = zeros(BigFloat,n+1)
    a[1],a[2] = y,v
    for j in 0:n-2
        a[j+3] = (6sum(a[i+1]*a[j-i+1] for i in 0:j) -
            (j==0 ? z : j==1 ? 1 : 0))/((j+2)*(j+1))
    end
    return a
end

function realshift(z,y,v,h)
    a = realjet(z,y,v,140)
    return z+h,evalpoly(h,a),evalpoly(h,[i*a[i+1] for i in 1:length(a)-1])
end

function positive(y,v)
    setprecision(BigFloat,512) do
        h = big"0.375"
        z,y,v = BigFloat(75//2),BigFloat(y),BigFloat(v)
        D = big(10)^86
        rows = []
        for k in 49:-1:0
            z,y,v = realshift(z,y,v,-h)
            a = realjet(z,y,v,100)
            p = [round(BigInt,a[i+1]*h^i*D) for i in 0:100]
            while iszero(last(p))
                pop!(p)
            end
            q = [i*p[i+1] for i in 1:length(p)-1]
            @assert 12*(p[1]+sum(abs,p[2:end])) <= -D
            @assert q[1]+sum(abs,q[2:end]) <= 0
            @assert sum(abs,p) <= 3D
            d = zeros(BigInt,2length(p)-1)
            for i in eachindex(p), j in eachindex(p)
                d[i+j-1] -= 432p[i]*p[j]
            end
            for i in 1:length(q)-1
                d[i] += 512D*i*q[i+1]
            end
            d[1] += 27D^2*(2k+1)
            d[2] += 27D^2
            @assert sum(abs,d)*big(10)^62 < D^2
            push!(rows,(;k,p,q))
            z,y,v = realshift(z,y,v,-h)
        end
        return rows
    end
end

function printrows(io,rows)
    list(x) = "["*join(x,",")*"]"
    println(io,"namespace PadeTaylor.Validated.Tritronquee.RealRow")
    println(io,"set_option maxRecDepth 8000\nset_option maxHeartbeats 0")
    for (;k,p,q) in rows
        println(io,"def r$k : RealRow := ⟨$k,$(list(p)),$(list(q))⟩")
        println(io,"theorem ok$k : r$k.good := by decide +kernel")
        println(io,"theorem residual$k : r$k.check = true := by decide +kernel")
    end
    println(io,"end PadeTaylor.Validated.Tritronquee.RealRow")
end

function printorigin(io,y,v)
    rows = positive(y,v)
    printrows(io,rows)
    Y,V = round.(BigInt,(y,v).*big(10)^54)
    a(c)=sum((-1)^(j-1)*c[j] for j in eachindex(c))
    p,q = a(last(rows).p),a(last(rows).q)
    U = round(BigInt,p//big(10)^36)
    W = round(BigInt,8q//(3big(10)^36))
    println(io,"""
    namespace PadeTaylor.Validated.Tritronquee.RealRow
    set_option maxRecDepth 8000
    set_option maxHeartbeats 0
    theorem init : r49.first ($Y) ($V) := by decide +kernel
    theorem answer : r0.last ($U) ($W) := by decide +kernel""")
    for j in 49:-1:1
        println(io,"theorem join$j : r$j.next r$(j-1) := by decide +kernel")
    end
    println(io,"""
    theorem origin : TritronqueeOrigin ($U) ($W) := by
      refine finish ?_ ok0 answer
      intro u H
      have h49 := advance H residual49 ok49 (start H germ ok49 init)""")
    for j in 49:-1:1
        k=j-1
        println(io,"  have h$k := advance H residual$k ok$k (link ok$j ok$k join$j h$j)")
    end
    println(io,"""
      exact h0
    #check origin
    #print axioms origin
    theorem regular : ∀ u, Tritronquee u → ∀ z : ℂ, ‖z‖ ≤ 1/4 → AnalyticAt ℂ u z :=
      regular_disc origin (by decide +kernel) (by decide +kernel)
    #check regular
    #print axioms regular
    end PadeTaylor.Validated.Tritronquee.RealRow""")
    printnegative(io,rows,U,W)
end
