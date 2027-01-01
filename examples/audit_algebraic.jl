# scripts/cap julia --project=lib/Painleve examples/audit_algebraic.jl
# Cross the sheets without the modular coordinate. At each available cusp,
# start from the LAST regular character there and two consecutive windings.
# Integrate the scalar equation in t, without Padé, to a non-real point.
# Locate these values among *all* the branches and check the gluing there.
using PadeTaylor, Painleve, Printf

function direct(c, turns, target)
    eq = ODE(c.equation)
    for n in 10:4:410
        t = big(0.5)^n
        x = c.amplitude * exp(c.exponent * log(parent(c.exponent)(t)))
        isnothing(Painleve._majorant(c,x,t/x,Painleve._critical_gap(c),4096)) && continue
        g = germ_at(c, t; turns,order=11)
        C = Complex{Twofold}
        z, (u,v), target = C(g.z), C.(g.state), C(target)
        for step in 1:3000
            z == target && return big(u)
            r = abs(z)
            j = jet(eq, z, (u,v), r, 44)
            h = (target - z)/r
            size = Float64(abs(u)+r*abs(v))
            radius = minimum(k -> (1e-26 * size / Float64(abs(j[k])))^(1/k), 41:44)
            last = abs(h) <= min(0.3,radius)
            last || (h *= min(0.3,radius)/abs(h))
            z = last ? target : z+r*h
            u = sum(k -> j[k]*h^k, 0:44)
            v = sum(k -> k*j[k]*h^(k-1), 1:44)/r
        end
        error("Taylor path stalled")
    end
    error("No start")
end

function check_orbit(o)
    S = pvi_algebraic(o)
    worst = 0.0
    count = 0
    for at in (0,1)
        ids = [i for (i,p) in Painleve._regular_start(o) if p == at]
        isempty(ids) && continue
        c = jimbo_chart((; o.theta, pairs=o.pairs[last(ids)]); at)
        t = 0.0625 + 0.015625im
        z = at == 0 ? t : 1-t
        values = [S(z; branch) for branch in 1:length(S)]
        previous = 0
        for turns in 0:1
            q = direct(c,turns,big(t))
            w = at == 0 ? q : 1-q
            d,branch = findmin(u -> abs(w-u)/sqrt((1+abs2(w))*(1+abs2(u))),values)
            previous == 0 || S.loops[at+1][previous] == branch || error("Wrong winding")
            previous = branch
            bound = chordal_error_at(S,z;branch)
            worst = max(worst, Float64(d/bound))
            count += 1
        end
    end
    count, worst
end
function audit_groups(groups)
    total = failures = 0
    for group in groups
        for (i,o) in enumerate(pvi_finite(group))
            try
                n,r = check_orbit(o)
                @printf("%-12s %2d   %2d branches   %d reads   worst defect / estimate  %.5g\n",group,i,length(o),n,r)
                failures += !(r <= 1)
                total += n
            catch e
                println(group," ",i," ",sprint(showerror,e))
                failures += 1
            end
            flush(stdout)
        end
    end
    println(total, " reads, ", failures," failures")
    @assert failures == 0
end
abspath(PROGRAM_FILE) == @__FILE__() && audit_groups(isempty(ARGS) ? (:tetrahedral,:octahedral,:icosahedral) : Symbol.(ARGS))
