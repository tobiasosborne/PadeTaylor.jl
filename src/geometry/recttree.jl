# Rectangles in index units, and a static tree over those of a target's parts.

# `size` bounds the numbers from which the ends were computed, if they may be larger than the ends.
function RectOf(xs, ys, size = 0.0)
    x0, x1 = extrema(xs)
    y0, y1 = extrema(ys)
    slack = 2.0^-46 * max(abs(x0), abs(x1), abs(y0), abs(y1), size) + TINY
    lo(x) = isfinite(x) ? max(x - slack, -floatmax(Float64)) : x - slack
    hi(x) = isfinite(x) ? min(x + slack, floatmax(Float64)) : x + slack
    return Rect(lo(x0), hi(x1), lo(y0), hi(y1))
end
overlap(a::Rect, b::Rect) = a.x0 <= b.x1 && b.x0 <= a.x1 && a.y0 <= b.y1 && b.y0 <= a.y1
hullof(a::Rect, b::Rect) =
    Rect(min(a.x0, b.x0), max(a.x1, b.x1), min(a.y0, b.y0), max(a.y1, b.y1))

"""
A static tree over the rectangles of the parts of a target. Parts that need no
more attention are switched off.
"""
struct RectTree
    rects::Vector{Rect}  # of the nodes: node k has children 2k and 2k + 1
    order::Vector{Int}   # parts at the leaves
    live::Vector{Int32}  # live parts below each node
    leaf::Vector{Int}    # leaf node of each part
    first::Int           # first leaf node
end

function RectTree(parts::Vector{Rect})
    n = length(parts)
    first = nextpow(2, max(n, 1))
    rects = fill(Rect(Inf, -Inf, Inf, -Inf), 2 * first)
    live = zeros(Int32, 2 * first)
    order = collect(1:n)
    leaf = zeros(Int, n)
    tree = RectTree(rects, order, live, leaf, first)
    n > 0 && build_recttree!(tree, parts, 1, 1, n)
    return tree
end
function build_recttree!(tree, parts, node, lo, hi)
    lo > hi && return
    if node >= tree.first
        c = tree.order[lo]
        tree.rects[node], tree.live[node], tree.leaf[c] = parts[c], 1, node
        return
    end
    # Split the wider direction at the middle, filling the left side first.
    half = tree.first >> (ndigits(node; base = 2)) # leaves below each child
    if hi - lo + 1 > half
        xs = [parts[c].x0 + parts[c].x1 for c in view(tree.order, lo:hi)]
        ys = [parts[c].y0 + parts[c].y1 for c in view(tree.order, lo:hi)]
        wide = maximum(xs) - minimum(xs) >= maximum(ys) - minimum(ys)
        permute!(view(tree.order, lo:hi), sortperm(wide ? xs : ys))
    end
    mid = min(hi, lo + half - 1)
    build_recttree!(tree, parts, 2node, lo, mid)
    build_recttree!(tree, parts, 2node + 1, mid + 1, hi)
    tree.rects[node] = hullof(tree.rects[2node], tree.rects[2node + 1])
    tree.live[node] = tree.live[2node] + tree.live[2node + 1]
    return
end
function switchoff!(tree::RectTree, part::Int)
    node = tree.leaf[part]
    tree.live[node] == 0 && return
    while node >= 1
        tree.live[node] -= Int32(1)
        node >>= 1
    end
    return
end
function meeting!(out::Vector{Int}, tree::RectTree, q::Rect, node::Int = 1)
    (tree.live[node] == 0 || !overlap(tree.rects[node], q)) && return out
    if node >= tree.first
        push!(out, tree.order[leafindex(tree, node)])
    else
        meeting!(out, tree, q, 2node)
        meeting!(out, tree, q, 2node + 1)
    end
    return out
end
leafindex(tree::RectTree, node::Int) = node - tree.first + 1
