# scripts/cap julia scripts/validated/tritronquee_sector.jl
# Integer check of the compact part. See tritronquee_sector.md.
const D = big(10)^60
# The conclusion RealRow.origin of scripts/validated/prove-tritronquee
const Y = -18755430834049489383868175759544436770704220329156
const V = -30490556026122885653410412498884554402267148962568
const Gaussian = Complex{BigInt}
size1(z) = abs(real(z)) + abs(imag(z))
rounded(z,d) = complex(div(real(z),d,RoundNearest),div(imag(z),d,RoundNearest))

# The residual and the polynomial both use the local variable t=4(z-c).
# The first two coefficients are prescribed by the edge from the parent.
function row(c,p0,p1,N)
    p = Gaussian[p0,p1]
    worst = big(0)
    for k in 0:2N
        v = 6sum(j->p[j+1]*p[k-j+1],max(0,k-N):min(k,N))
        k==0 && (v -= c*(D^2÷4))
        k==1 && (v -= D^2÷4)
        scale = (16*(k+1)*(k+2))*D
        if k+2<=N
            push!(p,rounded(v,scale))
            v -= scale*p[end]
        end
        worst += size1(v)
    end
    return p, sum(size1,p), worst
end
function compact(N; verbose=true)
    rows=Dict{Complex{Int},Vector{Gaussian}}()
    height=big(0)
    defect=big(0)
    steps=0
    for j in 0:16, i in [0:16; -1:-1:-16]
        i^2+j^2<=280 && 7i+10j>=-9 || continue
        c=complex(i,j)
        if c==0
            p0,p1 = complex(Y*big(10)^10),complex(V*big(10)^10÷4)
        else
            step = i==0 ? im : sign(i)
            parent=rows[c-step]
            p0=evalpoly(step,parent)
            p1=evalpoly(step,[k*parent[k+1] for k in 1:N])
        end
        p,m,b=row(c,p0,p1,N)
        height=max(height,m)
        defect=max(defect,b)
        steps=max(steps,abs(i)+j)
        rows[c]=p
    end
    @assert height <= 3D && defect * big(10)^39 <= D^2
    # Check every square in the rational superset, independently of
    # the order of the recurrence. The lower half follows by reflection.
    for i in -17:17, j in 0:17
        i^2+j^2<=280 && 7i+10j>=-9 || continue
        @assert haskey(rows,complex(i,j))
    end
    error=1//big(10)^50
    for _ in 1:steps+1 # the last step fills the entire closed disc
        error=8*(error+1//big(10)^39)
    end
    @assert error < 1//big(10)^17
    verbose && @show N steps Float64(height//D) Float64(defect//D^2) length(rows)
    verbose && @show Float64(error)
    return rows
end
abspath(PROGRAM_FILE) == @__FILE__() && compact(72)
