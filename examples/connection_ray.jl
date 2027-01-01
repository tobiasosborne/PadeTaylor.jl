# scripts/cap julia --project=lib/Painleve examples/connection_ray.jl
using Painleve, PadeTaylor
import Nemo

function compare_ray(e,state)
    data = monodromy_data(e,1,state)
    R = connection_ray(e,data)
    println(e,"   ",length(R.surface.ends.bridge)," + ",length(R.surface.bulk)," finite charts")
    δ = maximum(abs,germ_at(R,1).state .- state)
    println("  from the powers at zero to the starting germ, |Δg| = ",Float64(δ))
    # In these two gauges ω=1. Read the waves before the contact at
    # z=256 and compare with the log atlas at the same ordinary point.
    h = e isa Equation{3} ? piii_wave_state : pv_wave_state
    f = h(e,240,R.waves)
    K = Nemo.AcbField(256)
    u = R(240)
    err = Float64(abs(f.value-K(u)),RoundUp)
    println("  overlap at 240, |Δq| including wave uncertainty ≤ ",err)
    out = germ_at(R,1024)
    println("  q(1e-100) = ",ComplexF64(R(big"1e-100")),"    q(1024) = ",ComplexF64(out.state[1]),
            "    state radius ",Float64(out.error))
    flush(stdout)
    @assert δ < 1e-30 && err < 1e-30 && out.error < 1e-30
end

compare_ray(PIII(1//10,-1//12,-1//4,1//4),(1,1//8))
compare_ray(PV(1//32,-1//32,1//32,-2),(-1,1//8))
