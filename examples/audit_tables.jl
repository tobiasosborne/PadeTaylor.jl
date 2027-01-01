# scripts/cap julia --project=lib/Painleve examples/audit_tables.jl
# All cache edits below are in a fresh temporary directory.
using PadeTaylor, Painleve
function exact(n,x)
    x=big(x)
    n==1 && return -1/x,1/x^2
    q=3x^2/(x^3+4)
    d=6x/(x^3+4)-q^2
    n==2 && return 1/x-q,-1/x^2-d
    r=(6x^5+60x^2)/(x^6+20x^3-80)
    return q-r,d-(30x^4+120x)/(x^6+20x^3-80)+r^2
end
function between_nodes(n)
    u=pii_rational(n)
    u(-6.); u(6.)
    # Sample each piece itself. At a shared edge the public read might
    # select the neighbouring piece. Include both endpoint roundings.
    worst=(0.,0.)
    slope=worst
    count=0
    for (i,p) in enumerate(u.line.pieces), k in 0:80
        x=muladd(k/80,u.line.edges[i+1]-u.line.edges[i],u.line.edges[i])
        iszero(x) && continue
        a,b=Painleve._state(p,x)
        Δ,δ=Painleve._errors(p,x)
        v,w=exact(n,x)
        r=Float64(abs(v-a)/Δ)
        s=Float64(abs(w-b)/δ)
        r>worst[1] && (worst=(r,x))
        s>slope[1] && (slope=(s,x))
        count+=1
    end
    println("PII(",n,")  ",count," piece reads, worst ratio and x for q ",worst," for q′ ",slope)
    if n==1
        for x in (0.,1e-50)
            println("at ",x,"  ",try value_and_error(u,x) catch e; typeof(e) end)
        end
    end
    flush(stdout)
end
function storage()
    make(a)=painleve(PII(a),0,(0.2,0.3))
    u=make(0.1f0)
    z=0.25+0.125im
    first=u(z)
    v=make(0.1)
    warm=v(z)
    cold=withenv("PAINLEVE_STORE"=>"off") do
        make(0.1)(z)
    end
    println("Same parameter key ",u.key==v.key,"  Float32 to Float64 change ",abs(first-cold),
            "  stored vs fresh ",abs(warm-cold),"  estimate ",error_at(v,z))
    key=Painleve._built(Painleve._atlas_key(u))
    file=Painleve._file(key)
    if isfile(file)
        @assert !isnothing(Painleve._load(key,UInt8))
        data=read(file)
        data[end] ⊻= 0x01
        write(file,data)
        @assert isnothing(Painleve._load(key,UInt8))
        write(file,data[1:12])
        @assert isnothing(Painleve._load(key,UInt8))
        @assert make(0.1f0)(z)==first
        println("Both the changed byte and the short file triggered a cache miss.")
    end
    for x in (105.,1e300)
        println("Hastings–McLeod at ",x,"  ",value_and_error(hastings_mcleod(),x))
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && mktempdir() do directory
    withenv("PAINLEVE_STORE"=>directory) do
        foreach(between_nodes,1:3)
        storage()
    end
end
