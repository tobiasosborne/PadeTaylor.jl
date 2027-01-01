# An equation such as u″ = u′²/(2u) + … has regular solutions at a zero of u, but a jet from
# a germ near that zero divides by a small series and loses as many digits as one next to a pole.
# The traced right-hand side names its divisors. The distance to the nearest zero of a divisor b is
# about |b/b′|.
struct Divisors
    operations::Vector{Operation}
    constants::Vector{ComplexF64}
    outputs::Vector{Int}
    nodes::Vector{Int} # what the operations divide by, or take a root or a logarithm of
    order::Int
end
_divisors(eq::Problem) = _divisors(eq.rhs)
_divisors(eq) = nothing
function _divisors(rhs::Traced)
    ops = collect(Operation, operations(rhs.tape))
    nodes = Int[]
    for op in ops
        op isa Union{Div,Inv} && push!(nodes, op.b)
        op isa Sqrt && push!(nodes, op.a)
        op isa Integ && push!(nodes, op.y)
        if op isa Pow
            r = evaluate(ComplexF64, rhs.tape.exponents[op.r])
            isreal(r) && isinteger(real(r)) && real(r) >= 0 || push!(nodes, op.a)
        end
    end
    isempty(nodes) && return nothing
    constants = try
        map(c -> evaluate(ComplexF64, c), rhs.tape.constants)
    catch e
        e isa NotRepresentable || rethrow()
        return nothing
    end
    return Divisors(ops, constants, collect(Int, outputs(rhs.tape)), unique!(nodes), lowest(shape(rhs.tape)))
end
# With the coefficients of a driven equation among the components
struct DrivenDivisors{G}
    divisors::Divisors
    drive::G
end
function _divisors(rhs::Driven)
    d = _divisors(rhs.system.rhs)
    return isnothing(d) ? nothing : DrivenDivisors(d, rhs.drive)
end
_divisor_distance(d::DrivenDivisors, z, u, h) =
    _divisor_distance(d.divisors, z, [map(tuple, only(u))..., map(w -> (ComplexF64(w),), d.drive(z))...], h)
# The value of every node at order zero. `u[c]` holds the component c and its derivatives.
function _node_values(d::Divisors, z, u)
    x = zeros(ComplexF64, length(d.operations))
    for (i, op) in enumerate(d.operations)
        x[i] = if op isa Var
            z
        elseif op isa Component
            u[op.c][1]
        elseif op isa Derivative
            u[op.c][op.j + 1]
        elseif op isa Lin
            sum(l -> d.constants[op.w + l] * x[op.args[l]], eachindex(op.args); init=d.constants[op.w])
        elseif op isa Mul
            x[op.a] * x[op.b]
        elseif op isa Sqr
            x[op.a]^2
        elseif op isa Div
            x[op.a] / x[op.b]
        elseif op isa Inv
            inv(x[op.b])
        elseif op isa Theta
            0
        elseif op isa Sqrt
            sqrt(x[op.a])
        elseif op isa Pow
            NaN # not needed for the divisors of the common equations
        else
            ComplexF64(op.f(x[op.a]))
        end
    end
    return x
end
function _divisor_distance(d::Divisors, z, u, h)
    x = _node_values(d, z, u)
    # Move along the solution by a small step.
    v = map(eachindex(u)) do c
        slopes = (Base.tail(u[c])..., x[d.outputs[c]])
        map((a, b) -> a + h * b, u[c], slopes)
    end
    y = _node_values(d, z + h, v)
    s = Inf
    for k in d.nodes
        t = h * abs(x[k]) / abs(y[k] - x[k])
        isnan(t) || (s = min(s, t))
    end
    return s
end
_divisor_distance(::Nothing, z, u, h) = Inf
_components_at(::ODE{D}, c, z) where {D} = [map(ComplexF64, derivatives(c, z, Val(D)))]
_components_at(::System, c, z) = [(ComplexF64(x),) for x in Tuple(c(z))]
_components_at(eq, c, z) = nothing
