# Minimum heap. Besides the ordering key, a proposal needs only the new
# centre and the chart that can germinate it. The parent is reconsidered
# when the proposal comes off the heap.
struct Proposal{Z}
    z::Z
    source::Int
    generation::Int
    priority::Float64
end
@inline _rank(p::Proposal) = (p.generation, p.priority, p.source, real(p.z), imag(p.z))
function _enqueue!(queue, p)
    push!(queue, p)
    k = lastindex(queue)
    while k > 1
        j = k ÷ 2
        _rank(queue[j]) <= _rank(p) && break
        queue[k] = queue[j]
        k = j
    end
    queue[k] = p
    return nothing
end
function _take!(queue)
    p = first(queue)
    x = pop!(queue)
    n = length(queue)
    n == 0 && return p
    i = 1
    while 2i <= n
        k = 2i
        k < n && _rank(queue[k+1]) < _rank(queue[k]) && (k += 1)
        _rank(x) <= _rank(queue[k]) && break
        queue[i] = queue[k]
        i = k
    end
    queue[i] = x
    return p
end
