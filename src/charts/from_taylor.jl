export FromTaylor

TaylorData(j::LocalJet) = TaylorData(j.coefficients, j.centre, j.scale)
jet(p::TaylorData) = Series(copy(p.coefficients))
build(kernel, p::TaylorData) = build(kernel, LocalJet(p.coefficients, p.centre, p.scale))
JetWorkspace(::TaylorData, ::Type{T}, ::Integer) where {T<:Number} =
    throw(ArgumentError("Taylor data supply one finite jet. Use jet(data) or FromTaylor."))

"""
    FromTaylor(kernel)

Build one chart from a supplied Taylor jet. The read radius comes from the
kernel's truncation and rounding estimate, conditional on its tail model
and treating the coefficients as given. There is no germination domain.
"""
struct FromTaylor{K} <: Maker
    kernel::K
end
function makechart(m::FromTaylor, p::TaylorData, ::Nothing=nothing;
                   tol=1e-10, germ_tol=0, value_scale=max(1, abs(first(p.coefficients))), sheet=1)
    a = build(m.kernel, p)
    estimate = m.kernel isa PadeKernel ? SphereProfile(a, value_scale) : errorprofile(a)
    profile = ErrorProfile(estimate; tol, germ_tol)
    r = _working_radius(profile, tol, p.scale)
    r > 0 || throw(KernelFailure("The Taylor data exhaust the read budget."))
    φ = Affine(p.centre, r)
    return Chart(φ, a; germ_domain=nothing, sheet,
                 profile=_scaled_profile(profile, r / p.scale),
                 provenance=(; maker=m, supplied=order(p)))
end
