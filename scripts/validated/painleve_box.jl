# scripts/cap julia --project=lib/Painleve scripts/validated/painleve_box.jl /path/to/Rows.lean
# Output is Lean source. Julia chooses the approximation and the budgets.
# All inequalities used in a proof must be rechecked by the kernel.
using Painleve, PadeTaylor

const S = big(10)^100
const d = big(10)^8

function lip(Q,P)
    A = 1//big(100000)
    b = 8A+A*Q+4Q^2*P
    t = 8A+2A*Q+12Q^2*P
    lb = A+4*(2Q*P+Q^2)
    lt = 2A+12*(2Q*P+Q^2)
    return max((Q^4*lb+4Q^3*b)/4,(Q*t*lb+(t+Q*lt)*b)/16)
end

function row!(io,k,cs,e)
    q,p = map(c->round.(BigInt,c.coefficients .* S),cs)
    for c in (q,p)
        while length(c)>2 && iszero(last(c))
            pop!(c)
        end
    end
    Q,P = map(c->cld(1000sum(abs,c),S)+1,(q,p))
    L = ceil(Int,2lip(Q//big(1000),P//big(1000)))
    L<256 || error("Grid too coarse")
    r = cld((e+d)*big(256)^16,big(256-L)^16)
    @assert r*1000<S
    writevec(x) = "["*join(x,",")*"]"
    println(io,"def p",k," : Row := ⟨",k,",",writevec(q),",",writevec(p),"⟩")
    println(io,"def c",k," : Cell := ⟨p",k,",⟨",e,",",r,",",Q,",",P,",",L,"⟩⟩")
    println(io,"theorem residual",k," : p",k,".checkResidual radix scale limit = true := by decide +kernel")
    println(io,"theorem good",k," : c",k,".good ",k," := by decide +kernel")
    k>0 && println(io,"theorem next",k-1," : c",k-1,".next c",k," ",k-1," := by decide +kernel")
    return (;r,L,Q,P,q,p)
end

function generate(io,n)
    println(io,"import PadeTaylor.Validated.PainleveDigits\nimport Mathlib.Tactic.FinCases\nopen PadeTaylor.Validated.PIBox")
    println(io,"set_option maxHeartbeats 0\nset_option maxRecDepth 8192")
    eq = System(Painleve._FirstPole(1//100000,0),2)
    y = (BigFloat(-1),BigFloat(-1))
    e = big(0)
    answer = big(0)
    for k=0:n
        c = BigFloat(k)/16
        cs = jet(eq,c,y,big"0.125",180)
        a = row!(io,k,cs,e)
        if k%8==0 || abs(first(y))<1//32 || k==n
            println("k=",k,"   q=",Float64(first(y)),"  p=",Float64(last(y)),
                "   L=",a.L/16,"   degree=",max(length(a.q),length(a.p))-1,
                "   r=",Float64(a.r//S))
        end
        if k==112
            answer = round(BigInt, big(10)^32/first(y)^2)
            println("Scaled back to z=0.7, u=",100/first(y)^2)
            break
        end
        y = Tuple(f(big"0.5") for f in cs)
        e = a.r+5
        if k+1 in (39,78)
            q,p = y
            y = (-q,-2/q^6-(c+1//16)/(200000q^2)-p)
            e = 16*e+100
        end
    end
    n==112 || return
    println(io,"def data : Index → Cell := fun i ↦ match i.val with")
    for k=0:n-1
        println(io,"  | ",k," => c",k)
    end
    println(io,"  | _ => c",n)
    println(io,"def cert : Certificate where\n  data := data")
    for (field,proof,len) in (("verified","residual",n),("good","good",n),("next","next",n-1))
        println(io,"  ",field," := by\n    intro i\n    fin_cases i")
        for k in 0:len
            println(io,"    · exact ",proof,k)
        end
    end
    println(io,"  init := by decide +kernel")
    println(io,"theorem digits : PadeTaylor.Validated.PainleveDigits ",answer,
            " 30 := cert.digits (by decide +kernel)")
    println(io,"#check digits\n#print axioms digits")
end
setprecision(BigFloat,512) do
    open(first(ARGS),"w") do io
        generate(io,length(ARGS)>1 ? parse(Int,ARGS[2]) : 112)
    end
end
