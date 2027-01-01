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
