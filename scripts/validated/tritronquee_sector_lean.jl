# scripts/cap julia scripts/validated/tritronquee_sector_lean.jl > CheckedCompact.lean
include("tritronquee_sector.jl")

cellname(z) = string(real(z)<0 ? "m" : "p", abs(real(z)), "_", imag(z))

function compact_proof(io; count=375)
    rows=compact(80;verbose=false)
    list(x) = "["*join(x,",")*"]"
    println(io,"namespace PadeTaylor.Validated.Tritronquee.Compact")
    println(io,"set_option maxRecDepth 8000\nset_option maxHeartbeats 0")
    centres = sort(collect(keys(rows)); by=z->(imag(z),abs(real(z)),real(z)))
    for c in first(centres,count)
        i,j = reim(c)
        k = cellname(c)
        a = rows[c]
        b = [4n*a[n+1] for n in 1:length(a)-1]
        println(io,"def r$k : Row := ⟨$i,$j,$(list(real.(a))),$(list(imag.(a))),$(list(real.(b))),$(list(imag.(b)))⟩")
        println(io,"theorem check$k : r$k.check = true := by decide +kernel")
        print(io,"theorem ok$k (h : TritronqueeOrigin ($Y) ($V)) : r$k.valid $(abs(i)+j+1) :=\n  ")
        if c==0
            println(io,"Row.root h check$k (by decide +kernel)")
        else
            parent=cellname(c-(i==0 ? im : sign(i)))
            println(io,"Row.next (ok$parent h) check$k (by decide +kernel) (by decide +kernel)")
        end
    end
    if count==length(centres)
        for j in 0:16
            println(io,"theorem line$j (h : TritronqueeOrigin ($Y) ($V)) : Strip $j (-16) :=")
            for i in -16:16
                c=complex(i,j)
                proof=haskey(rows,c) ? "cell (ok$(cellname(c)) h)" : "skip (by decide +kernel)"
                println(io,"  stripStep (i := ($i)) ($proof) <|")
            end
            println(io,"  stripEnd $j")
        end
        println(io,"theorem checked (h : TritronqueeOrigin ($Y) ($V)) : Grid 0 :=")
        for j in 0:16
            println(io,"  gridStep (j := $j) (line$j h) <|")
        end
        println(io,"  gridEnd\n#print axioms checked")
    end
    println(io,"end PadeTaylor.Validated.Tritronquee.Compact")
end

if abspath(PROGRAM_FILE)==@__FILE__
    println("import PadeTaylor.Validated.TritronqueeCompactGrid")
    compact_proof(stdout;count=isempty(ARGS) ? 375 : parse(Int,only(ARGS)))
end
