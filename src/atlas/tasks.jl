# f(x, workspace) for every x, in the order of xs, whatever the number of tasks. Each task has a
# workspace of its own and takes the next `chunk` items when it is free.
function _in_tasks(f, xs, workspaces; chunk=1)
    out = Vector{Any}(undef, length(xs))
    _run_tasks(length(xs), workspaces, chunk) do i, ws
        out[i] = f(xs[i], ws)
    end
    return out
end
function _run_tasks(f, count, workspaces, chunk)
    next = Threads.Atomic{Int}(1)
    work(ws) = while true
        i = Threads.atomic_add!(next, chunk)
        i <= count || return
        for k in i:min(i + chunk - 1, count)
            f(k, ws)
        end
    end
    n = min(length(workspaces), cld(count, chunk))
    if n <= 1
        work(first(workspaces))
    else
        @sync for ws in Iterators.take(workspaces, n)
            Threads.@spawn work(ws)
        end
    end
    return
end
