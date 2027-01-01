export jimbo_chart

"""
    jimbo_chart(data; at=0, side=:lower, sheet=SheetWord(), bits=256)

Enclosed two-power expansion from a generic PVI character (either
`monodromy_data` or `PVICharacter`). Use the local variable t=z,
1−z, 1/z at 0, 1, ∞ respectively. The chart returns q, 1−q, q/z in
those variables. The marking and side of approach are as in
`PadeTaylor.jimbo`. Apply the pure braids of `sheet` before changing
coordinates. Only the nonresonant power regime is supported.
"""
function jimbo_chart(data;at=0,side=:lower,sheet=SheetWord(),bits=256)
    K = Nemo.AcbField(bits)
    x,y,z = K.(data.pairs)
    a,b,c,d = K.(data.theta)
    for k in sheet.letters
        x,y,z = PadeTaylor._braid_pairs((;theta=(a,b,c,d),pairs=(x,y,z)),k)
    end
    ta,tb,tc,td = 2 .* cospi.((a,b,c,d))
    A,B,C = ta*tb+tc*td,tb*tc+ta*td,ta*tc+tb*td
    if at == 1
        x,y,z = y,x,C-z-x*y
        a,c = c,a
        B = A
    elseif at == Inf
        side in (:lower,:upper) || throw(ArgumentError("Use side=:lower or :upper"))
        x,z = side === :lower ? (z,A-x-y*z) : (C-z-x*y,x)
        b,c = c,b
        C = A
    elseif at != 0
        throw(ArgumentError("Use at=0, 1 or Inf"))
    end
    # The same Jimbo–Guzzetti formula as src/surfaces/jimbo.jl, evaluated
    # without converting the enclosed traces to floating-point midpoints.
    i = K(im)
    w = x/2+i*sqrt(1-(x/2)^2)
    σ = -i*log(w)/_pi(x)
    (0 < real(σ) < 1 || !Nemo.contains_zero(imag(σ))) ||
        throw(DomainError(σ,"Resonant Jimbo exponent"))
    for r in (a+b,a-b,c+d,c-d)
        Nemo.contains_zero(x-2cospi(r)) && throw(DomainError(σ,"Resonant Jimbo parameters"))
    end
    U = i*(z+y*w)*sinpi(σ)/2+(B-C*w)/4
    V = 4prod(sinpi(t/2) for t in (a+b-σ,a-b+σ,d+c-σ,d-c+σ))
    F = (Nemo.gamma(1+σ)/Nemo.gamma(1-σ))^2
    for p in (b+a,b-a,c+d,c-d)
        F *= Nemo.gamma(1+(p-σ)/2)/Nemo.gamma(1+(p+σ)/2)
    end
    amplitude = ((b+σ)^2-a^2)*(d+c+σ)/(4σ^2*(d+c-σ))*F*V/U
    isfinite(amplitude) || throw(DomainError(σ,"Unresolved Jimbo amplitude"))
    # Equation stores Julia numbers. Retain the ball parameters separately
    # when evaluating the chart so their uncertainty is included.
    params = ((d-1)^2/2,-a^2/2,c^2/2,(1-b^2)/2)
    e = PVI(_ordinary.(params)...)
    chart = CriticalChart(e,1-σ,amplitude,params)
    _critical_gap(chart)
    return chart
end
