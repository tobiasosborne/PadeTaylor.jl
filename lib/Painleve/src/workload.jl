# What a first session compiles otherwise: one solution of each kind, read as a user reads it. The tables of the solutions without parameters
# are kept in the package image.
function _workload()
    timings, start = get(ENV, "PADETAYLOR_WORKLOAD", "1") == "timings", time_ns()
    function use(u; x = 0.4)
        u(x), u'(x), value_and_error(u, x), u(x + 0.3im), u'(x + 0.3im)
        u.([x, x + 0.1]), read(u, [x, x + 0.1])
        sprint(show, MIME("text/plain"), u)
        timings && println(stderr, round((time_ns() - start) / 1e9; digits = 1), " s, after ", u)
        return u
    end
    for make in (hastings_mcleod, pi_tritronquee)
        u = use(make())
        u(-10.0), u(10.0), u(1e3)
        _SHIPPED[u.key] = _pack(u.line, u.ends)
        _SHIPPED_ATLASES[_atlas_key(u)] = _written(atlas(u))
    end
    _SHIPPED[_TW_KEY] = last(last(_tracy_widom_data()[1]))
    for β in (1, 2, 4)
        F = tracy_widom(β)
        F(-2.0), F'(-2.0), ccdf(F, 1.0), logcdf(F, -20.0), quantile(F, 0.5), mean(F)
    end
    u = use(hastings_mcleod())
    cover!(u, Box(-4.0, 1.0, -4.0, 4.0))
    poles(u), zeros(u)
    use(ablowitz_segur(0.5)), use(pii_tronquee(1 // 3, 0.5)), use(pi_tronquee(im / 2)), use(pii_rational(2)), use(piv_tronquee(1 // 3, -2 // 9, 0.2))
    for p in ((0.1, 0.2, 0.3, -0.4), (1 // 10, 1 // 5, 3 // 10, -2 // 5))
        for (e, x) in ((PI(), 0), (PII(p[1]), 0), (PIII(p...), 1), (PIV(p[1], -p[2]), 0), (PV(p...), 1), (PVI(p...), 0.5))
            e isa Equation{1} && p[1] isa Rational && continue
            u = use(painleve(e, x, (0.7, -0.1)); x = 0.6)
            u(e isa Equation{6} ? 0.9 : 3.0) # so far that the atlas grows
        end
    end
    return
end
if get(ENV, "PADETAYLOR_WORKLOAD", "1") != "0" && ccall(:jl_generating_output, Cint, ()) != 0
    # The macro also keeps the methods of PadeTaylor that are reached by dynamic dispatch. A store of its own, as writing to it has to be compiled too.
    mktempdir() do dir
        @compile_workload withenv(_workload, "PAINLEVE_STORE" => dir)
    end
end
