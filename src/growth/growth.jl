export cover!

"""
    cover!(A, target; ...)

Grow A towards a point, a collection of points or a closed geometric domain.
A growth strategy chooses germs and makers. Every new piece enters through
[`glue!`](@ref). Methods for new target types may extend this function.
"""
function cover! end
