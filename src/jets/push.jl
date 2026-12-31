# Kernels compiled for a tape in machine numbers.
#
# The recurrence of every operation is a convolution. Read as written, order `k`
# pulls its sum together from the coefficients before it. Here a new coefficient
# is instead pushed forward into the sums of the orders `k + 1` to `2k` that it
# enters. The sums then grow side by side in vector registers, no operand is
# read backwards, and no vector is added up across its lanes.
#
# `analyze_tape` finds what a tape does not need: products with a polynomial in
# `z` have few terms, some columns are never read, and the last weight of a
# component merges with its gain `R^D / ((k+1)⋯(k+D))`. From this plan follow
#
#   - `run_listed_push!`, the walk over a list of operations that `jet` uses,
#   - register tiles, for at most 6 convolutions: 32, 16, 8 or 4 orders at a time,
#   - `jet_fast_tile0!` and `jet_fast_small!`, one tile with placement and result
#     in the same function, for one convolution and orders near 10 and 30,
#   - `run_buf_push!`, with the sums in memory, for everything else.
#
# What ties them to the specification. Lean `Tape.jet_solves` is about the
# recurrence `Tape.step`, which `step_all!` follows node by node. A push changes
# the order of summation and nothing else, so in exact arithmetic the results are
# equal: `test/jets/compiled.jl` runs `run_listed_push!` in rational numbers and
# compares it with `step_all!`. In floating point every kernel adds the same terms
# in the same order, always with one rounding per multiply-add, and the same test
# file compares the bits of each with the walk. No Lean theorem is about rounding,
# about `analyze_tape`, or about the code written below.

const INF_DEG = typemax(Int) >> 2

@inline is_safe_scale(x::Float64) = 0x1p-950 < abs(x) < 0x1p950
@inline is_safe_scale(x::Float32) = 0x1p-100 < abs(x) < 0x1p100
@inline is_safe_scale(z::Complex{T}) where {T <: Base.IEEEFloat} = is_safe_scale(max(abs(real(z)), abs(imag(z))))
@inline is_safe_scale(x::Rational) = !iszero(x) # no range to leave
@inline is_safe_scale(::Number) = false

# --- 4-wide Float64 SIMD primitives (portable LLVM IR, zero dependencies) ---

const V4 = NTuple{4, VecElement{Float64}}
const I4 = NTuple{4, VecElement{UInt64}}

@inline vzero4() = (VecElement(0.0), VecElement(0.0), VecElement(0.0), VecElement(0.0))
@inline vzero_i4() = (VecElement(UInt64(0)), VecElement(UInt64(0)), VecElement(UInt64(0)), VecElement(UInt64(0)))
@inline vbcast4(x::Float64) = (VecElement(x), VecElement(x), VecElement(x), VecElement(x))
@inline vload4(p::Ptr{Float64}, idx::Int) = unsafe_load(Ptr{V4}(p + (idx - 1) * 8))
@inline vstore4!(p::Ptr{Float64}, idx::Int, v::V4) = unsafe_store!(Ptr{V4}(p + (idx - 1) * 8), v)
# The compiler drops the branch that does not apply to the processor.
@inline vfma4(a::V4, b::V4, c::V4) = Core.Intrinsics.have_fma(Float64) ? vfma4_hardware(a, b, c) : vfma4_software(a, b, c)
@inline vfma4_hardware(a::V4, b::V4, c::V4) = ccall("llvm.fma.v4f64", llvmcall, V4, (V4, V4, V4), a, b, c)
@noinline vfma4_software(a::V4, b::V4, c::V4) = map((x, y, s) -> VecElement(mac(x.value, y.value, s.value)), a, b, c)
@inline vmul4(a::V4, b::V4) = Base.llvmcall("%3 = fmul <4 x double> %0, %1\nret <4 x double> %3", V4, Tuple{V4, V4}, a, b)
@inline vsub4(a::V4, b::V4) = Base.llvmcall("%3 = fsub <4 x double> %0, %1\nret <4 x double> %3", V4, Tuple{V4, V4}, a, b)
@inline vbitcast_i4(a::V4) = Base.llvmcall("%2 = bitcast <4 x double> %0 to <4 x i64>\nret <4 x i64> %2", I4, Tuple{V4}, a)
@inline vor4(a::I4, b::I4) = Base.llvmcall("%3 = or <4 x i64> %0, %1\nret <4 x i64> %3", I4, Tuple{I4, I4}, a, b)

# Zero-instruction compiler barrier: prevents LLVM GVN from hoisting `vload4`
# operands across unrolled orders into YMM registers (which would spill live
# push accumulators), while preserving store-to-load order and memory-operand
# folding in `vfmadd231pd`.
@inline nohoist(p::Ptr{Float64}) = Base.llvmcall("%2 = call i64 asm sideeffect \"\", \"=r,0,~{memory}\"(i64 %0)\nret i64 %2", Ptr{Float64}, Tuple{Ptr{Float64}}, p)

@inline col_ptr(x::Matrix{Float64}, stride::Int, col::Int) = pointer(x) + ((col - 1) * stride + 4) * 8

# Bounds verification executed under `--check-bounds=yes` and elided under `--check-bounds=auto`.
@inline function verify_table_bounds(x::Matrix{T}, stride::Int, n::Int, m::Int) where {T}
    @boundscheck begin
        pad = table_pad(T)
        (size(x, 1) == stride && stride >= n + 1 + 2 * pad && size(x, 2) >= m) ||
            throw(BoundsError(x, (n + 1 + 2 * pad, m)))
    end
    return nothing
end

# --- Static tape analysis (shared by compiled `Tape` and walked `Listed`) ---

const DEG_CAP = 3

struct FusedOut
    active::Bool
    k_fuse::Int
    src::Int
    w_idx::Int
    fold_two::Bool
end

struct TapePlan
    deg::Vector{Int}
    mode::Vector{Symbol}
    needs_col::Vector{Bool}
    fused::Vector{FusedOut}
    fold_two_k::Vector{Int}
    push_nodes::Vector{Int}
    chain_nodes::Vector{Int}
    has_chain::Bool
    has_pow::Bool
    is_reg_push::Bool
    tile_size::Int
end

@inline cap_deg(d::Int) = d <= DEG_CAP ? d : INF_DEG

"The tape as vectors, so that the code that writes code is compiled once and not for every equation."
tape_lists(@nospecialize(ops), @nospecialize(outs)) = (collect(Operation, ops), collect(Int, outs))

function analyze_tape(ops::Vector{Operation}, outs::Vector{Int}, N::Int)
    m = length(ops)
    deg = fill(INF_DEG, m)
    for (i, op) in enumerate(ops)
        if op isa Var
            deg[i] = 1
        elseif op isa Lin
            deg[i] = isempty(op.args) ? 0 : cap_deg(maximum(a -> deg[a], op.args))
        elseif op isa Sqr
            deg[i] = deg[op.a] >= INF_DEG ? INF_DEG : cap_deg(2 * deg[op.a])
        elseif op isa Mul
            deg[i] = (deg[op.a] >= INF_DEG || deg[op.b] >= INF_DEG) ? INF_DEG : cap_deg(deg[op.a] + deg[op.b])
        elseif op isa Theta
            deg[i] = deg[op.a]
        end
    end

    mode = Vector{Symbol}(undef, m)
    push_nodes = Int[]
    chain_nodes = Int[]
    has_pow = false
    for (i, op) in enumerate(ops)
        if op isa Component
            mode[i] = :component
        elseif op isa Var
            mode[i] = :var
        elseif op isa Derivative
            mode[i] = :deriv
        elseif op isa Theta
            mode[i] = :theta
        elseif op isa Integ
            mode[i] = :integ
        elseif op isa Lin
            mode[i] = :lin
        elseif op isa Sqr
            if deg[op.a] <= 4
                mode[i] = :sqr_deg
            else
                mode[i] = :sqr_push
                push!(push_nodes, i)
            end
        elseif op isa Mul
            if deg[op.a] <= 4
                mode[i] = :mul_deg_a
            elseif deg[op.b] <= 4
                mode[i] = :mul_deg_b
            else
                mode[i] = :mul_push
                push!(push_nodes, i)
            end
        elseif op isa Div
            if deg[op.b] <= 4
                mode[i] = :div_deg
            else
                mode[i] = :div_push
                push!(push_nodes, i)
            end
        elseif op isa Inv
            if deg[op.b] <= 4
                mode[i] = :inv_deg
            else
                mode[i] = :inv_push
                push!(push_nodes, i)
            end
        elseif op isa Chain
            mode[i] = :chain_push
            push!(push_nodes, i)
            push!(chain_nodes, i)
        elseif op isa Sqrt
            mode[i] = :sqrt_push
            push!(push_nodes, i)
        elseif op isa Pow
            mode[i] = :pow
            has_pow = true
        else
            mode[i] = :other
        end
    end

    consumers = zeros(Int, m)
    for op in ops
        for a in operands(op)
            consumers[a] += 1
        end
    end
    for o in outs
        consumers[o] += 1
    end

    needs_col = falses(m)
    for (i, op) in enumerate(ops)
        if op isa Component || op isa Var
            needs_col[i] = true
        elseif op isa Sqr
            deg[op.a] > 0 && (needs_col[op.a] = true)
        elseif op isa Mul
            needs_col[op.a] = true
            needs_col[op.b] = true
        elseif op isa Div
            needs_col[op.b] = true
            needs_col[i] = true
        elseif op isa Inv
            needs_col[op.b] = true
            needs_col[i] = true
        elseif op isa Chain
            needs_col[op.e] = true
            needs_col[op.y] = true
        elseif op isa Pow
            needs_col[op.a] = true
            needs_col[i] = true
        elseif op isa Sqrt
            needs_col[i] = true
        end
    end

    fused = Vector{FusedOut}(undef, N)
    fold_two_k = fill(INF_DEG, m)
    for c in 1:N
        o = outs[c]
        op = ops[o]
        if op isa Lin && length(op.args) >= 1 && consumers[o] == 1
            active_idx = [l for l in eachindex(op.args) if deg[op.args[l]] >= INF_DEG]
            if length(active_idx) == 1
                l0 = active_idx[1]
                src = op.args[l0]
                k_fuse = maximum((deg[op.args[l]] + 1 for l in eachindex(op.args) if l != l0); init = 1)
                ft = mode[src] === :sqr_push && consumers[src] == 1
                ft && (fold_two_k[src] = k_fuse)
                fused[c] = FusedOut(true, k_fuse, src, op.w + l0, ft)
                continue
            end
        elseif mode[o] === :sqr_push && consumers[o] == 1
            fold_two_k[o] = 1
            fused[c] = FusedOut(true, 1, o, 0, true)
            continue
        end
        fused[c] = FusedOut(false, INF_DEG, o, 0, false)
    end

    has_chain = !isempty(chain_nodes)
    n_push = length(push_nodes)
    is_reg_push = n_push <= 6 && m <= 16 && !has_chain && !has_pow
    tile_size = n_push <= 1 ? 32 : (n_push == 2 ? 16 : (n_push == 3 ? 8 : 4))
    return TapePlan(deg, mode, needs_col, fused, fold_two_k, push_nodes, chain_nodes, has_chain, has_pow, is_reg_push, tile_size)
end

# --- Shared buffer-backed PUSH helpers (compiled once per number type) ---

@inline function zero_acc_col!(acc::Matrix{Float64}, stride::Int, col::Int, M::Int)
    GC.@preserve acc begin
        pa = col_ptr(acc, stride, col)
        z = vzero4()
        i = 1
        while i <= M + 1
            vstore4!(pa, i, z)
            i += 4
        end
    end
    return nothing
end
@inline function zero_acc_col!(acc::Matrix{T}, stride::Int, col::Int, M::Int) where {T}
    @inbounds for k in 1:(M + 1)
        acc[k, col] = zero(T)
    end
    return nothing
end

# 4-wide AVX2 SAXPY on Float64 buffers: single pass over `pacc`, unrolled 0..3
# scalar tail prevents LLVM from auto-vectorizing the short tail loop.
@inline function saxpy1_push!(pacc::Ptr{Float64}, pa::Ptr{Float64}, ak::Float64, k::Int, M::Int)
    len = min(k - 1, M - k)
    j = 1
    if len >= 4
        va = vbcast4(ak)
        while j + 3 <= len
            dst = k + j + 1
            vstore4!(pacc, dst, vfma4(va, vload4(pa, j + 1), vload4(pacc, dst)))
            j += 4
        end
    end
    if j <= len
        dst = k + j + 1
        unsafe_store!(pacc, mac(ak, unsafe_load(pa, j + 1), unsafe_load(pacc, dst)), dst)
        if j + 1 <= len
            unsafe_store!(pacc, mac(ak, unsafe_load(pa, j + 2), unsafe_load(pacc, dst + 1)), dst + 1)
            if j + 2 <= len
                unsafe_store!(pacc, mac(ak, unsafe_load(pa, j + 3), unsafe_load(pacc, dst + 2)), dst + 2)
            end
        end
    end
    if 2k <= M
        unsafe_store!(pacc, mac(ak, 0.5 * ak, unsafe_load(pacc, 2k + 1)), 2k + 1)
    end
    return nothing
end

@inline function saxpy2_push!(pacc::Ptr{Float64}, pa::Ptr{Float64}, pb::Ptr{Float64}, ak::Float64, bk::Float64, k::Int, M::Int)
    len = min(k - 1, M - k)
    j = 1
    if len >= 4
        vak = vbcast4(ak)
        vbk = vbcast4(bk)
        while j + 3 <= len
            dst = k + j + 1
            v = vload4(pacc, dst)
            v = vfma4(vak, vload4(pb, j + 1), v)
            v = vfma4(vbk, vload4(pa, j + 1), v)
            vstore4!(pacc, dst, v)
            j += 4
        end
    end
    if j <= len
        dst = k + j + 1
        v = mac(ak, unsafe_load(pb, j + 1), unsafe_load(pacc, dst))
        unsafe_store!(pacc, mac(bk, unsafe_load(pa, j + 1), v), dst)
        if j + 1 <= len
            v = mac(ak, unsafe_load(pb, j + 2), unsafe_load(pacc, dst + 1))
            unsafe_store!(pacc, mac(bk, unsafe_load(pa, j + 2), v), dst + 1)
            if j + 2 <= len
                v = mac(ak, unsafe_load(pb, j + 3), unsafe_load(pacc, dst + 2))
                unsafe_store!(pacc, mac(bk, unsafe_load(pa, j + 3), v), dst + 2)
            end
        end
    end
    if 2k <= M
        unsafe_store!(pacc, mac(ak, bk, unsafe_load(pacc, 2k + 1)), 2k + 1)
    end
    return nothing
end

@inline function push_sqr_step!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, col_a::Int, col_i::Int, k::Int, M::Int, fold_two::Bool)
    GC.@preserve x acc begin
        pa = col_ptr(x, stride, col_a)
        pacc = col_ptr(acc, stride, col_i)
        a0 = unsafe_load(pa, 1)
        ak = unsafe_load(pa, k + 1)
        hk = mac(a0, ak, unsafe_load(pacc, k + 1))
        k < M && saxpy1_push!(pacc, pa, ak, k, M)
        return fold_two ? hk : (hk + hk)
    end
end

@inline function push_mul_step!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, col_a::Int, col_b::Int, col_i::Int, k::Int, M::Int)
    GC.@preserve x acc begin
        pa = col_ptr(x, stride, col_a)
        pb = col_ptr(x, stride, col_b)
        pacc = col_ptr(acc, stride, col_i)
        a0 = unsafe_load(pa, 1); b0 = unsafe_load(pb, 1)
        ak = unsafe_load(pa, k + 1); bk = unsafe_load(pb, k + 1)
        y = mac(a0, bk, mac(b0, ak, unsafe_load(pacc, k + 1)))
        k < M && saxpy2_push!(pacc, pa, pb, ak, bk, k, M)
        return y
    end
end

@inline function push_div_step!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, a_val::Float64, col_b::Int, col_i::Int, inv_b0::Float64, k::Int, M::Int)
    GC.@preserve x acc begin
        pb = col_ptr(x, stride, col_b)
        pq = col_ptr(x, stride, col_i)
        pacc = col_ptr(acc, stride, col_i)
        bk = unsafe_load(pb, k + 1)
        q0 = unsafe_load(pq, 1)
        s = mac(bk, q0, unsafe_load(pacc, k + 1))
        qk = is_safe_scale(inv_b0) ? (a_val - s) * inv_b0 : (a_val - s) / unsafe_load(pb, 1)
        unsafe_store!(pq, qk, k + 1)
        k < M && saxpy2_push!(pacc, pb, pq, bk, qk, k, M)
        return qk
    end
end

@inline function push_inv_step!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, col_b::Int, col_i::Int, neg_inv_b0::Float64, k::Int, M::Int)
    GC.@preserve x acc begin
        pb = col_ptr(x, stride, col_b)
        pq = col_ptr(x, stride, col_i)
        pacc = col_ptr(acc, stride, col_i)
        bk = unsafe_load(pb, k + 1)
        q0 = unsafe_load(pq, 1)
        s = mac(bk, q0, unsafe_load(pacc, k + 1))
        qk = is_safe_scale(neg_inv_b0) ? s * neg_inv_b0 : -s / unsafe_load(pb, 1)
        unsafe_store!(pq, qk, k + 1)
        k < M && saxpy2_push!(pacc, pb, pq, bk, qk, k, M)
        return qk
    end
end

@inline function push_sqrt_step!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, a_val::Float64, w::Float64, col_i::Int, inv_2s0::Float64, k::Int, M::Int)
    GC.@preserve x acc begin
        ps = col_ptr(x, stride, col_i)
        pacc = col_ptr(acc, stride, col_i)
        h = unsafe_load(pacc, k + 1)
        num = w * a_val - (h + h)
        sk = is_safe_scale(inv_2s0) ? num * inv_2s0 : num / (unsafe_load(ps, 1) + unsafe_load(ps, 1))
        unsafe_store!(ps, sk, k + 1)
        k < M && saxpy1_push!(pacc, ps, sk, k, M)
        return sk
    end
end

@inline function push_chain_eval(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, col_e::Int, col_y::Int, col_i::Int, w::Float64, invk::Float64, k::Int)
    GC.@preserve x acc begin
        pe = col_ptr(x, stride, col_e)
        py = col_ptr(x, stride, col_y)
        pacc = col_ptr(acc, stride, col_i)
        s = mac(unsafe_load(pe, k + 1), unsafe_load(py, 1), unsafe_load(pacc, k + 1))
        return (w * s) * invk
    end
end

@inline function push_chain_after!(x::Matrix{Float64}, acc::Matrix{Float64}, stride::Int, col_e::Int, col_y::Int, col_i::Int, k::Int, M::Int)
    k >= M && return nothing
    GC.@preserve x acc begin
        pe = col_ptr(x, stride, col_e)
        py = col_ptr(x, stride, col_y)
        pacc = col_ptr(acc, stride, col_i)
        ek = unsafe_load(pe, k + 1)
        yk = unsafe_load(py, k + 1)
        saxpy2_push!(pacc, pe, py, ek, yk, k, M)
    end
    return nothing
end

# Non-inlined shared wrappers for long tapes (> 16 nodes, e.g. Painlevé V, VI, all functions)
# so compilation cost stays small.
@noinline push_sqr_call!(x, acc, stride, a, i, k, M, ft) = push_sqr_step!(x, acc, stride, a, i, k, M, ft)
@noinline push_mul_call!(x, acc, stride, a, b, i, k, M) = push_mul_step!(x, acc, stride, a, b, i, k, M)
@noinline push_div_call!(x, acc, stride, a_val, b, i, inv_b0, k, M) = push_div_step!(x, acc, stride, a_val, b, i, inv_b0, k, M)
@noinline push_inv_call!(x, acc, stride, b, i, neg_inv_b0, k, M) = push_inv_step!(x, acc, stride, b, i, neg_inv_b0, k, M)
@noinline push_sqrt_call!(x, acc, stride, a_val, w, i, inv_2s0, k, M) = push_sqrt_step!(x, acc, stride, a_val, w, i, inv_2s0, k, M)
@noinline push_chain_after_call!(x, acc, stride, e, y, i, k, M) = push_chain_after!(x, acc, stride, e, y, i, k, M)

# Generic MachineNumber (ComplexF64, Float32, ComplexF32) scalar PUSH steps, bit-identical to `walk`.
@inline function push_sqr_step!(x::Matrix{T}, acc::Matrix{T}, stride::Int, col_a::Int, col_i::Int, k::Int, M::Int, fold_two::Bool) where {T <: Number}
    @inbounds begin
        a0 = x[1, col_a]; ak = x[k + 1, col_a]
        hk = mac(a0, ak, acc[k + 1, col_i])
        if k < M
            len = min(k - 1, M - k)
            for j in 1:len
                acc[k + j + 1, col_i] = mac(ak, x[j + 1, col_a], acc[k + j + 1, col_i])
            end
            if 2k <= M
                acc[2k + 1, col_i] = mac(ak, scalartype(T)(0.5) * ak, acc[2k + 1, col_i])
            end
        end
        return fold_two ? hk : (hk + hk)
    end
end

@inline function push_mul_step!(x::Matrix{T}, acc::Matrix{T}, stride::Int, col_a::Int, col_b::Int, col_i::Int, k::Int, M::Int) where {T <: Number}
    @inbounds begin
        a0 = x[1, col_a]; b0 = x[1, col_b]
        ak = x[k + 1, col_a]; bk = x[k + 1, col_b]
        y = mac(a0, bk, mac(b0, ak, acc[k + 1, col_i]))
        if k < M
            len = min(k - 1, M - k)
            for j in 1:len
                acc[k + j + 1, col_i] = mac(ak, x[j + 1, col_b], acc[k + j + 1, col_i])
                acc[k + j + 1, col_i] = mac(bk, x[j + 1, col_a], acc[k + j + 1, col_i])
            end
            if 2k <= M
                acc[2k + 1, col_i] = mac(ak, bk, acc[2k + 1, col_i])
            end
        end
        return y
    end
end

@inline function push_div_step!(x::Matrix{T}, acc::Matrix{T}, stride::Int, a_val::T, col_b::Int, col_i::Int, inv_b0::T, k::Int, M::Int) where {T <: Number}
    @inbounds begin
        bk = x[k + 1, col_b]; q0 = x[1, col_i]
        s = mac(bk, q0, acc[k + 1, col_i])
        qk = is_safe_scale(inv_b0) ? (a_val - s) * inv_b0 : (a_val - s) / x[1, col_b]
        x[k + 1, col_i] = qk
        if k < M
            len = min(k - 1, M - k)
            for j in 1:len
                acc[k + j + 1, col_i] = mac(bk, x[j + 1, col_i], acc[k + j + 1, col_i])
                acc[k + j + 1, col_i] = mac(qk, x[j + 1, col_b], acc[k + j + 1, col_i])
            end
            if 2k <= M
                acc[2k + 1, col_i] = mac(bk, qk, acc[2k + 1, col_i])
            end
        end
        return qk
    end
end

@inline function push_inv_step!(x::Matrix{T}, acc::Matrix{T}, stride::Int, col_b::Int, col_i::Int, neg_inv_b0::T, k::Int, M::Int) where {T <: Number}
    @inbounds begin
        bk = x[k + 1, col_b]; q0 = x[1, col_i]
        s = mac(bk, q0, acc[k + 1, col_i])
        qk = is_safe_scale(neg_inv_b0) ? s * neg_inv_b0 : -s / x[1, col_b]
        x[k + 1, col_i] = qk
        if k < M
            len = min(k - 1, M - k)
            for j in 1:len
                acc[k + j + 1, col_i] = mac(bk, x[j + 1, col_i], acc[k + j + 1, col_i])
                acc[k + j + 1, col_i] = mac(qk, x[j + 1, col_b], acc[k + j + 1, col_i])
            end
            if 2k <= M
                acc[2k + 1, col_i] = mac(bk, qk, acc[2k + 1, col_i])
            end
        end
        return qk
    end
end

@inline function push_sqrt_step!(x::Matrix{T}, acc::Matrix{T}, stride::Int, a_val::T, w::T, col_i::Int, inv_2s0::T, k::Int, M::Int) where {T <: Number}
    @inbounds begin
        h = acc[k + 1, col_i]
        num = w * a_val - (h + h)
        sk = is_safe_scale(inv_2s0) ? num * inv_2s0 : num / (x[1, col_i] + x[1, col_i])
        x[k + 1, col_i] = sk
        if k < M
            len = min(k - 1, M - k)
            for j in 1:len
                acc[k + j + 1, col_i] = mac(sk, x[j + 1, col_i], acc[k + j + 1, col_i])
            end
            if 2k <= M
                acc[2k + 1, col_i] = mac(sk, scalartype(T)(0.5) * sk, acc[2k + 1, col_i])
            end
        end
        return sk
    end
end

@inline function push_chain_eval(x::Matrix{T}, acc::Matrix{T}, stride::Int, col_e::Int, col_y::Int, col_i::Int, w::T, invk, k::Int) where {T <: Number}
    @inbounds begin
        s = mac(x[k + 1, col_e], x[1, col_y], acc[k + 1, col_i])
        return (w * s) * invk
    end
end

@inline function push_chain_after!(x::Matrix{T}, acc::Matrix{T}, stride::Int, col_e::Int, col_y::Int, col_i::Int, k::Int, M::Int) where {T <: Number}
    k >= M && return nothing
    @inbounds begin
        ek = x[k + 1, col_e]; yk = x[k + 1, col_y]
        len = min(k - 1, M - k)
        for j in 1:len
            acc[k + j + 1, col_i] = mac(ek, x[j + 1, col_y], acc[k + j + 1, col_i])
            acc[k + j + 1, col_i] = mac(yk, x[j + 1, col_e], acc[k + j + 1, col_i])
        end
        if 2k <= M
            acc[2k + 1, col_i] = mac(ek, yk, acc[2k + 1, col_i])
        end
    end
    return nothing
end

# --- Bounded-degree scalar kernels (shared by compiled `Tape` and walked `Listed`) ---

@inline function mul_bounded_step(x::Matrix{T}, pad::Int, col_p::Int, deg_p::Int, col_q::Int, deg_q::Int, k::Int) where {T <: Number}
    @inbounds begin
        j_lo = max(0, k - deg_q)
        j_hi = min(k, deg_p)
        j_lo > j_hi && return zero(T)
        s = x[pad + j_hi + 1, col_p] * x[pad + k - j_hi + 1, col_q]
        for j in (j_hi - 1):-1:j_lo
            s = mac(x[pad + j + 1, col_p], x[pad + k - j + 1, col_q], s)
        end
        return s
    end
end

@inline function sqr_bounded_step(x::Matrix{T}, pad::Int, col_a::Int, deg_a::Int, k::Int) where {T <: Number}
    @inbounds begin
        k > 2 * deg_a && return zero(T)
        j_lo = max(0, k - deg_a)
        half = (k - 1) >> 1
        s = zero(T)
        if j_lo <= half
            s = x[pad + half + 1, col_a] * x[pad + k - half + 1, col_a]
            for j in (half - 1):-1:j_lo
                s = mac(x[pad + j + 1, col_a], x[pad + k - j + 1, col_a], s)
            end
            s += s
        end
        if iseven(k) && (k >> 1) <= deg_a
            m = x[pad + (k >> 1) + 1, col_a]
            s = mac(m, m, s)
        end
        return s
    end
end

@inline function div_bounded_step(x::Matrix{T}, pad::Int, a_val::T, col_b::Int, deg_b::Int, col_i::Int, inv_b0::T, k::Int) where {T <: Number}
    @inbounds begin
        j_hi = min(k, deg_b)
        if j_hi == 0
            return is_safe_scale(inv_b0) ? a_val * inv_b0 : a_val / x[pad + 1, col_b]
        end
        s = x[pad + j_hi + 1, col_b] * x[pad + k - j_hi + 1, col_i]
        for j in (j_hi - 1):-1:1
            s = mac(x[pad + j + 1, col_b], x[pad + k - j + 1, col_i], s)
        end
        return is_safe_scale(inv_b0) ? (a_val - s) * inv_b0 : (a_val - s) / x[pad + 1, col_b]
    end
end

@inline function inv_bounded_step(x::Matrix{T}, pad::Int, col_b::Int, deg_b::Int, col_i::Int, neg_inv_b0::T, k::Int) where {T <: Number}
    @inbounds begin
        j_hi = min(k, deg_b)
        j_hi == 0 && return zero(T)
        s = x[pad + j_hi + 1, col_b] * x[pad + k - j_hi + 1, col_i]
        for j in (j_hi - 1):-1:1
            s = mac(x[pad + j + 1, col_b], x[pad + k - j + 1, col_i], s)
        end
        return is_safe_scale(neg_inv_b0) ? s * neg_inv_b0 : -s / x[pad + 1, col_b]
    end
end

# --- Exact-order prefill for register-resident tiles `base = B, 2B, 3B, ...` ---

@inline function prefill_sqr_tile(pa::Ptr{Float64}, base::Int, ::Val{B}) where {B}
    nblk = B >> 2
    return _prefill_sqr_tile(pa, base, Val(nblk))
end

@generated function _prefill_sqr_tile(pa::Ptr{Float64}, base::Int, ::Val{NBLK}) where {NBLK}
    # Branchless exact-order prefill: since `base >= 4*NBLK` is a multiple of 4,
    # `kp_lo = base >> 1` activates blocks `0 .. NBLK-1` in pairs (`lane == 0`,
    # `lane == 2`), always with `kp_lo + 2*NBLK - 1 <= base - 1`.
    stmts = Expr[:(kp_lo = base >> 1)]
    for b in 0:(NBLK - 1)
        vb = Symbol(:v, b)
        # Step 1: kp = kp_lo + 2b -> blocks 0:(b-1) full, block b gets lane 0 diag
        push!(stmts, :(kp = kp_lo + $(2b); p = nohoist(pa); ak = unsafe_load(p, kp + 1); va = vbcast4(ak)))
        for j in 0:(b - 1)
            vj = Symbol(:v, j)
            push!(stmts, :($vj = vfma4(va, vload4(p, base + $(4j) - kp + 1), $vj)))
        end
        push!(stmts, :($vb = (VecElement(mac(ak, 0.5 * ak, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0))))
        # Step 2: kp = kp_lo + 2b + 1 -> blocks 0:(b-1) full, block b gets lane 2
        push!(stmts, :(kp = kp_lo + $(2b + 1); p = nohoist(pa); ak = unsafe_load(p, kp + 1); va = vbcast4(ak)))
        for j in 0:(b - 1)
            vj = Symbol(:v, j)
            push!(stmts, :($vj = vfma4(va, vload4(p, base + $(4j) - kp + 1), $vj)))
        end
        push!(
            stmts, :(
                $vb = vfma4(
                    va,
                    (VecElement(unsafe_load(p, kp - 1)), VecElement(unsafe_load(p, kp)), VecElement(0.5 * ak), VecElement(0.0)),
                    $vb
                )
            )
        )
    end
    full_updates = [:($(Symbol(:v, j)) = vfma4(va, vload4(p, base + $(4j) - kp + 1), $(Symbol(:v, j)))) for j in 0:(NBLK - 1)]
    push!(
        stmts, quote
            for kp in (kp_lo + $(2 * NBLK)):(base - 1)
                p = nohoist(pa)
                ak = unsafe_load(p, kp + 1)
                va = vbcast4(ak)
                $(full_updates...)
            end
        end
    )
    return quote
        $(Expr(:meta, :inline))
        $(stmts...)
        return ($([Symbol(:v, b) for b in 0:(NBLK - 1)]...),)
    end
end

@inline function prefill_mul_tile(pa::Ptr{Float64}, pb::Ptr{Float64}, base::Int, ::Val{B}) where {B}
    nblk = B >> 2
    return _prefill_mul_tile(pa, pb, base, Val(nblk))
end

@generated function _prefill_mul_tile(pa::Ptr{Float64}, pb::Ptr{Float64}, base::Int, ::Val{NBLK}) where {NBLK}
    stmts = Expr[:(kp_lo = base >> 1)]
    for b in 0:(NBLK - 1)
        vb = Symbol(:v, b)
        # Step 1: kp = kp_lo + 2b -> blocks 0:(b-1) full, block b gets lane 0 diag
        push!(stmts, :(kp = kp_lo + $(2b); ppa = nohoist(pa); ppb = nohoist(pb); ak = unsafe_load(ppa, kp + 1); bk = unsafe_load(ppb, kp + 1); va = vbcast4(ak); vbk = vbcast4(bk)))
        for j in 0:(b - 1)
            vj = Symbol(:v, j)
            push!(stmts, :($vj = vfma4(va, vload4(ppb, base + $(4j) - kp + 1), $vj)))
            push!(stmts, :($vj = vfma4(vbk, vload4(ppa, base + $(4j) - kp + 1), $vj)))
        end
        push!(stmts, :($vb = (VecElement(mac(ak, bk, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0))))
        # Step 2: kp = kp_lo + 2b + 1 -> blocks 0:(b-1) full, block b gets lane 2
        push!(stmts, :(kp = kp_lo + $(2b + 1); ppa = nohoist(pa); ppb = nohoist(pb); ak = unsafe_load(ppa, kp + 1); bk = unsafe_load(ppb, kp + 1); va = vbcast4(ak); vbk = vbcast4(bk)))
        for j in 0:(b - 1)
            vj = Symbol(:v, j)
            push!(stmts, :($vj = vfma4(va, vload4(ppb, base + $(4j) - kp + 1), $vj)))
            push!(stmts, :($vj = vfma4(vbk, vload4(ppa, base + $(4j) - kp + 1), $vj)))
        end
        push!(
            stmts, quote
                t = vfma4(
                    vbk,
                    (VecElement(unsafe_load(ppa, kp - 1)), VecElement(unsafe_load(ppa, kp)), VecElement(0.0), VecElement(0.0)),
                    vfma4(
                        va,
                        (VecElement(unsafe_load(ppb, kp - 1)), VecElement(unsafe_load(ppb, kp)), VecElement(0.0), VecElement(0.0)),
                        $vb
                    )
                )
                $vb = (t[1], t[2], VecElement(mac(ak, bk, 0.0)), VecElement(0.0))
            end
        )
    end
    full_updates = Expr[]
    for j in 0:(NBLK - 1)
        vj = Symbol(:v, j)
        push!(full_updates, :($vj = vfma4(va, vload4(ppb, base + $(4j) - kp + 1), $vj)))
        push!(full_updates, :($vj = vfma4(vbk, vload4(ppa, base + $(4j) - kp + 1), $vj)))
    end
    push!(
        stmts, quote
            for kp in (kp_lo + $(2 * NBLK)):(base - 1)
                ppa = nohoist(pa); ppb = nohoist(pb)
                ak = unsafe_load(ppa, kp + 1); bk = unsafe_load(ppb, kp + 1)
                va = vbcast4(ak); vbk = vbcast4(bk)
                $(full_updates...)
            end
        end
    )
    return quote
        $(Expr(:meta, :inline))
        $(stmts...)
        return ($([Symbol(:v, b) for b in 0:(NBLK - 1)]...),)
    end
end

# --- Register-resident AVX2 PUSH code generator (for any Float64 tape with <= 3 push nodes) ---

# Helper to build a 4-wide vector operand for push node `node` at 0-based start `j_start`,
# reading from SSA history registers ONLY within the recent store-queue window (`j_end >= kr - 6`)
# when `n_push <= 1`, where registers are free. A vector load that overlaps recent scalar stores stalls.
function reg_or_vload4(reg_vals::Dict{Tuple{Int, Int}, Symbol}, p_nh::Symbol, node::Int, j_start::Int, kr::Int, use_hist::Bool)
    if use_hist && j_start + 3 >= max(2, kr - 6)
        if all(jj -> jj < 0 || haskey(reg_vals, (node, jj)), j_start:(j_start + 3))
            elems = [jj < 0 ? :(0.0) : reg_vals[(node, jj)] for jj in j_start:(j_start + 3)]
            return :((VecElement($(elems[1])), VecElement($(elems[2])), VecElement($(elems[3])), VecElement($(elems[4]))))
        end
    end
    return :(vload4($p_nh, $(j_start + 1)))
end

function reg_or_load1(reg_vals::Dict{Tuple{Int, Int}, Symbol}, p_nh::Symbol, node::Int, jj::Int, kr::Int, use_hist::Bool)
    jj <= 0 && return :(0.0)
    if use_hist && jj >= kr - 6 && haskey(reg_vals, (node, jj))
        return reg_vals[(node, jj)]
    end
    return :(unsafe_load($p_nh, $(jj + 1)))
end

# Emit the body of one order `k` inside Tile 0 (static `k ∈ 1:(B-1)`) or Tile N (offset `r ∈ 0:(B-1)`, `k = base + r`).
# When `reg_weights == true`, reads weights from SSA `wt_w` produced by `emit_place_and_start!`.
# When `tail_start <= kr + D`, also records `tail_c_ord = unew_c`, so that the output need not load what was just stored.
function emit_reg_order!(
        stmts::Vector{Expr}, plan::TapePlan, ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int,
        born::Set{Tuple{Int, Int}}, reg_vals::Dict{Tuple{Int, Int}, Symbol},
        is_tile0::Bool, kr::Int, max_kr::Int;
        reg_weights::Bool = false, tail_start::Int = INF_DEG
    )
    B = plan.tile_size
    nblk = B >> 2
    bk = kr >> 2
    lk = (kr & 3) + 1
    k_expr = is_tile0 ? kr : :(base + $kr)
    use_hist = is_tile0 && length(plan.push_nodes) <= 1 && kr <= 12
    hist_lim = length(plan.push_nodes) <= 1 ? 12 : 0
    w_of(idx::Int) = reg_weights ? Symbol(:wt_, idx) : :(@inbounds b.weights[$idx])

    val_sym(i) = Symbol(:val_, i)
    val_of(i) = (is_tile0 ? kr <= plan.deg[i] : plan.deg[i] >= INF_DEG) ? val_sym(i) : :(0.0)
    col_p(i) = Symbol(:pcol_, i)
    vreg(p, b) = Symbol(:v_, p, :_, b)
    a0_sym(i) = Symbol(:a0_, i)

    function record_hist!(node::Int, ord::Int, expr)
        return if is_tile0 && ord <= hist_lim
            hs = Symbol(:hist_, node, :_, ord)
            push!(stmts, :($hs = $expr))
            reg_vals[(node, ord)] = hs
        end
    end

    # Evaluate every node in tape order 1:m.
    for (i, op) in enumerate(ops)
        m = plan.mode[i]
        vi = val_sym(i)

        # Skip a fused output `Lin` from order `k_fuse` on.
        if op isa Lin
            fused_skip = false
            for c in 1:N
                if outs[c] == i && plan.fused[c].active && (!is_tile0 || kr >= plan.fused[c].k_fuse)
                    fused_skip = true
                    break
                end
            end
            fused_skip && continue
        end

        if m === :component
            if D <= 2
                slot = kr % D
                push!(stmts, :($vi = $(Symbol(:u_, op.c, :_, slot))))
            else
                push!(stmts, :($vi = unsafe_load($(col_p(i)), $k_expr + 1)))
            end
        elseif m === :var
            if is_tile0 && kr == 1
                push!(stmts, :($vi = $(w_of(op.w + 1))))
                plan.needs_col[i] && push!(stmts, :(unsafe_store!($(col_p(i)), $vi, 2)))
            end
        elseif m === :deriv
            if is_tile0
                f_val = rising_weight(Float64, kr, op.j)
                push!(stmts, :($vi = $(w_of(op.w)) * ($f_val * unsafe_load($(col_p(op.c)), $(kr + op.j + 1)))))
            else
                f_expr = op.j == 1 ? :(Float64($k_expr + 1)) :
                    Expr(:call, :*, [:(Float64($k_expr + $l)) for l in 1:op.j]...)
                push!(stmts, :($vi = $(w_of(op.w)) * ($f_expr * unsafe_load($(col_p(op.c)), $k_expr + $(op.j + 1)))))
            end
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
        elseif m === :theta
            if !is_tile0 || kr <= plan.deg[i]
                kf = is_tile0 ? Float64(kr) : :(Float64($k_expr))
                push!(stmts, :($vi = $kf * $(val_sym(op.a))))
                if plan.needs_col[i]
                    push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                    record_hist!(i, kr, vi)
                end
            end
        elseif m === :integ
            push!(stmts, :($vi = ($(w_of(op.w)) * $(val_of(op.e))) * unsafe_load(pinvk, $k_expr)))
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
        elseif m === :lin
            if is_tile0 && kr > plan.deg[i]
                continue
            elseif !is_tile0 && plan.deg[i] < INF_DEG
                continue
            end
            active = [l for l in eachindex(op.args) if (is_tile0 ? plan.deg[op.args[l]] >= kr : plan.deg[op.args[l]] >= INF_DEG)]
            if isempty(active)
                push!(stmts, :($vi = 0.0))
            else
                l1 = active[1]
                push!(stmts, :($vi = $(w_of(op.w + l1)) * $(val_sym(op.args[l1]))))
                for l in active[2:end]
                    push!(stmts, :($vi = mac($(w_of(op.w + l)), $(val_sym(op.args[l])), $vi)))
                end
            end
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
        elseif m === :sqr_deg
            if is_tile0 && kr <= plan.deg[i]
                push!(stmts, :($vi = sqr_bounded_step(x, 4, $(op.a), $(plan.deg[op.a]), $kr)))
                if plan.needs_col[i]
                    push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $(kr + 1))))
                    record_hist!(i, kr, vi)
                end
            elseif !is_tile0 && plan.deg[i] >= INF_DEG
                # A square of degree 4 or 6, above the cap: zero unless the tile starts below its degree.
                push!(stmts, :($vi = $(2 * plan.deg[op.a] < B ? 0.0 : :(sqr_bounded_step(x, 4, $(op.a), $(plan.deg[op.a]), $k_expr)))))
                plan.needs_col[i] && push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
            end
        elseif m === :mul_deg_a || m === :mul_deg_b
            p_node, q_node = m === :mul_deg_a ? (op.a, op.b) : (op.b, op.a)
            dp, dq = plan.deg[p_node], plan.deg[q_node]
            if is_tile0 && kr > plan.deg[i]
                continue
            elseif !is_tile0 && plan.deg[i] < INF_DEG
                continue
            end
            if is_tile0
                j_lo = max(0, kr - dq)
                j_hi = min(kr, dp)
                if j_lo > j_hi
                    push!(stmts, :($vi = 0.0))
                else
                    q_first = j_hi == 0 ? val_of(q_node) : :(unsafe_load($(col_p(q_node)), $(kr - j_hi + 1)))
                    push!(stmts, :($vi = unsafe_load($(col_p(p_node)), $(j_hi + 1)) * $q_first))
                    for j in (j_hi - 1):-1:j_lo
                        q_j = j == 0 ? val_of(q_node) : :(unsafe_load($(col_p(q_node)), $(kr - j + 1)))
                        push!(stmts, :($vi = mac(unsafe_load($(col_p(p_node)), $(j + 1)), $q_j, $vi)))
                    end
                end
            else
                if dq < INF_DEG
                    if dp + dq < B
                        push!(stmts, :($vi = 0.0))
                    else
                        push!(stmts, :($vi = mul_bounded_step(x, 4, $p_node, $dp, $q_node, $dq, $k_expr)))
                    end
                elseif dp == 0
                    push!(stmts, :($vi = $(a0_sym(p_node)) * $(val_of(q_node))))
                else
                    push!(stmts, :($vi = unsafe_load($(col_p(p_node)), $(dp + 1)) * unsafe_load($(col_p(q_node)), $k_expr - $(dp - 1))))
                    for j in (dp - 1):-1:1
                        push!(stmts, :($vi = mac(unsafe_load($(col_p(p_node)), $(j + 1)), unsafe_load($(col_p(q_node)), $k_expr - $(j - 1)), $vi)))
                    end
                    push!(stmts, :($vi = mac($(a0_sym(p_node)), $(val_of(q_node)), $vi)))
                end
            end
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
        elseif m === :div_deg || m === :inv_deg
            db = plan.deg[op.b]
            inv_sym = Symbol(:inv_, i)
            use_inv_sym = Symbol(:uinv_, i)
            a_expr = m === :div_deg ? val_of(op.a) : :(0.0)
            if db == 0
                if m === :div_deg
                    push!(stmts, :($vi = $use_inv_sym ? $a_expr * $inv_sym : $a_expr / $(a0_sym(op.b))))
                else
                    push!(stmts, :($vi = 0.0))
                end
            else
                j_hi = is_tile0 ? min(kr, db) : db
                s_sym = Symbol(:s_, i)
                push!(stmts, :($s_sym = unsafe_load($(col_p(op.b)), $(j_hi + 1)) * unsafe_load($(col_p(i)), $k_expr - $(j_hi - 1))))
                for j in (j_hi - 1):-1:1
                    push!(stmts, :($s_sym = mac(unsafe_load($(col_p(op.b)), $(j + 1)), unsafe_load($(col_p(i)), $k_expr - $(j - 1)), $s_sym)))
                end
                if m === :div_deg
                    push!(stmts, :($vi = $use_inv_sym ? ($a_expr - $s_sym) * $inv_sym : ($a_expr - $s_sym) / $(a0_sym(op.b))))
                else
                    push!(stmts, :($vi = $use_inv_sym ? $s_sym * $inv_sym : -$s_sym / $(a0_sym(op.b))))
                end
            end
            push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
            record_hist!(i, kr, vi)
        elseif m === :sqr_push
            va_sym = val_of(op.a)
            acc_val = (i, bk) in born ? :($(vreg(i, bk))[$lk].value) : :(0.0)
            hk = Symbol(:hk_, i)
            push!(stmts, :($hk = mac($(a0_sym(op.a)), $va_sym, $acc_val)))
            fold_here = (is_tile0 ? kr >= plan.fold_two_k[i] : plan.fold_two_k[i] < INF_DEG)
            if fold_here
                push!(stmts, :($vi = $hk))
            else
                push!(stmts, :($vi = $hk + $hk))
            end
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
            if kr < max_kr
                push!(stmts, :(vb_tmp = vbcast4($va_sym); pa_nh = nohoist($(col_p(op.a)))))
                lo_blk = (kr + 1) >> 2
                hi_blk = is_tile0 ? (min(2 * kr, max_kr) >> 2) : (max_kr >> 2)
                for b in lo_blk:hi_blk
                    vb = vreg(i, b)
                    is_first = !((i, b) in born)
                    push!(born, (i, b))
                    i0 = 4b
                    if !is_tile0 || i0 + 3 < 2 * kr
                        ld = reg_or_vload4(reg_vals, :pa_nh, op.a, i0 - kr, kr, use_hist)
                        if is_first
                            push!(stmts, :($vb = vfma4(vb_tmp, $ld, vzero4())))
                        else
                            push!(stmts, :($vb = vfma4(vb_tmp, $ld, $vb)))
                        end
                    else
                        lane = (2 * kr) & 3
                        if lane == 0
                            diag_v = :((VecElement(mac($va_sym, 0.5 * $va_sym, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = $diag_v))
                            else
                                push!(stmts, :($vb = (VecElement(mac($va_sym, 0.5 * $va_sym, $vb[1].value)), $vb[2], $vb[3], $vb[4])))
                            end
                        else
                            j0 = i0 - kr
                            e0 = reg_or_load1(reg_vals, :pa_nh, op.a, j0, kr, use_hist)
                            e1 = reg_or_load1(reg_vals, :pa_nh, op.a, j0 + 1, kr, use_hist)
                            vec = :((VecElement($e0), VecElement($e1), VecElement(0.5 * $va_sym), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = vfma4(vb_tmp, $vec, vzero4())))
                            else
                                push!(stmts, :($vb = vfma4(vb_tmp, $vec, $vb)))
                            end
                        end
                    end
                end
            end
        elseif m === :mul_push
            va_sym = val_of(op.a); vb_sym = val_of(op.b)
            acc_val = (i, bk) in born ? :($(vreg(i, bk))[$lk].value) : :(0.0)
            push!(stmts, :($vi = mac($(a0_sym(op.a)), $vb_sym, mac($(a0_sym(op.b)), $va_sym, $acc_val))))
            if plan.needs_col[i]
                push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
                record_hist!(i, kr, vi)
            end
            if kr < max_kr
                push!(stmts, :(va_tmp = vbcast4($va_sym); vb_tmp = vbcast4($vb_sym); pa_nh = nohoist($(col_p(op.a))); pb_nh = nohoist($(col_p(op.b)))))
                lo_blk = (kr + 1) >> 2
                hi_blk = is_tile0 ? (min(2 * kr, max_kr) >> 2) : (max_kr >> 2)
                for b in lo_blk:hi_blk
                    vb = vreg(i, b)
                    is_first = !((i, b) in born)
                    push!(born, (i, b))
                    i0 = 4b
                    if !is_tile0 || i0 + 3 < 2 * kr
                        lda = reg_or_vload4(reg_vals, :pa_nh, op.a, i0 - kr, kr, use_hist)
                        ldb = reg_or_vload4(reg_vals, :pb_nh, op.b, i0 - kr, kr, use_hist)
                        if is_first
                            push!(stmts, :($vb = vfma4(vb_tmp, $lda, vfma4(va_tmp, $ldb, vzero4()))))
                        else
                            push!(stmts, :($vb = vfma4(va_tmp, $ldb, $vb)))
                            push!(stmts, :($vb = vfma4(vb_tmp, $lda, $vb)))
                        end
                    else
                        lane = (2 * kr) & 3
                        if lane == 0
                            diag_v = :((VecElement(mac($va_sym, $vb_sym, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = $diag_v))
                            else
                                push!(stmts, :($vb = (VecElement(mac($va_sym, $vb_sym, $vb[1].value)), $vb[2], $vb[3], $vb[4])))
                            end
                        else
                            j0 = i0 - kr
                            eb0 = reg_or_load1(reg_vals, :pb_nh, op.b, j0, kr, use_hist)
                            eb1 = reg_or_load1(reg_vals, :pb_nh, op.b, j0 + 1, kr, use_hist)
                            ea0 = reg_or_load1(reg_vals, :pa_nh, op.a, j0, kr, use_hist)
                            ea1 = reg_or_load1(reg_vals, :pa_nh, op.a, j0 + 1, kr, use_hist)
                            vec_b = :((VecElement($eb0), VecElement($eb1), VecElement(0.0), VecElement(0.0)))
                            vec_a = :((VecElement($ea0), VecElement($ea1), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = (VecElement(0.0), VecElement(0.0), VecElement(mac($va_sym, $vb_sym, 0.0)), VecElement(0.0))))
                            else
                                push!(stmts, :(t_mul = vfma4(vb_tmp, $vec_a, vfma4(va_tmp, $vec_b, $vb))))
                                push!(stmts, :($vb = (t_mul[1], t_mul[2], VecElement(mac($va_sym, $vb_sym, 0.0)), VecElement(0.0))))
                            end
                        end
                    end
                end
            end
        elseif m === :div_push || m === :inv_push
            vb_sym = val_of(op.b)
            inv_sym = Symbol(:inv_, i); use_inv_sym = Symbol(:uinv_, i)
            acc_val = (i, bk) in born ? :($(vreg(i, bk))[$lk].value) : :(0.0)
            s_sym = Symbol(:s_, i)
            push!(stmts, :($s_sym = mac($vb_sym, $(a0_sym(i)), $acc_val)))
            if m === :div_push
                a_expr = val_of(op.a)
                push!(stmts, :($vi = $use_inv_sym ? ($a_expr - $s_sym) * $inv_sym : ($a_expr - $s_sym) / $(a0_sym(op.b))))
            else
                push!(stmts, :($vi = $use_inv_sym ? $s_sym * $inv_sym : -$s_sym / $(a0_sym(op.b))))
            end
            push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
            record_hist!(i, kr, vi)
            if kr < max_kr
                push!(stmts, :(vb_tmp = vbcast4($vb_sym); vq_tmp = vbcast4($vi); pq_nh = nohoist($(col_p(i))); pb_nh = nohoist($(col_p(op.b)))))
                lo_blk = (kr + 1) >> 2
                hi_blk = is_tile0 ? (min(2 * kr, max_kr) >> 2) : (max_kr >> 2)
                for b in lo_blk:hi_blk
                    vb = vreg(i, b)
                    is_first = !((i, b) in born)
                    push!(born, (i, b))
                    i0 = 4b
                    if !is_tile0 || i0 + 3 < 2 * kr
                        ldq = reg_or_vload4(reg_vals, :pq_nh, i, i0 - kr, kr, use_hist)
                        ldb = reg_or_vload4(reg_vals, :pb_nh, op.b, i0 - kr, kr, use_hist)
                        if is_first
                            push!(stmts, :($vb = vfma4(vq_tmp, $ldb, vfma4(vb_tmp, $ldq, vzero4()))))
                        else
                            push!(stmts, :($vb = vfma4(vb_tmp, $ldq, $vb)))
                            push!(stmts, :($vb = vfma4(vq_tmp, $ldb, $vb)))
                        end
                    else
                        lane = (2 * kr) & 3
                        if lane == 0
                            diag_v = :((VecElement(mac($vb_sym, $vi, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = $diag_v))
                            else
                                push!(stmts, :($vb = (VecElement(mac($vb_sym, $vi, $vb[1].value)), $vb[2], $vb[3], $vb[4])))
                            end
                        else
                            j0 = i0 - kr
                            eq0 = reg_or_load1(reg_vals, :pq_nh, i, j0, kr, use_hist)
                            eq1 = reg_or_load1(reg_vals, :pq_nh, i, j0 + 1, kr, use_hist)
                            eb0 = reg_or_load1(reg_vals, :pb_nh, op.b, j0, kr, use_hist)
                            eb1 = reg_or_load1(reg_vals, :pb_nh, op.b, j0 + 1, kr, use_hist)
                            vec_q = :((VecElement($eq0), VecElement($eq1), VecElement(0.0), VecElement(0.0)))
                            vec_b = :((VecElement($eb0), VecElement($eb1), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = (VecElement(0.0), VecElement(0.0), VecElement(mac($vb_sym, $vi, 0.0)), VecElement(0.0))))
                            else
                                push!(stmts, :(t_div = vfma4(vq_tmp, $vec_b, vfma4(vb_tmp, $vec_q, $vb))))
                                push!(stmts, :($vb = (t_div[1], t_div[2], VecElement(mac($vb_sym, $vi, 0.0)), VecElement(0.0))))
                            end
                        end
                    end
                end
            end
        elseif m === :sqrt_push
            va_sym = val_of(op.a)
            inv_sym = Symbol(:inv_, i); use_inv_sym = Symbol(:uinv_, i)
            acc_val = (i, bk) in born ? :($(vreg(i, bk))[$lk].value) : :(0.0)
            push!(stmts, :(h_tmp = $acc_val; num_tmp = (@inbounds b.weights[$(op.w)]) * $va_sym - (h_tmp + h_tmp)))
            push!(stmts, :($vi = $use_inv_sym ? num_tmp * $inv_sym : num_tmp / ($(a0_sym(i)) + $(a0_sym(i)))))
            push!(stmts, :(unsafe_store!($(col_p(i)), $vi, $k_expr + 1)))
            record_hist!(i, kr, vi)
            if kr < max_kr
                push!(stmts, :(vs_tmp = vbcast4($vi); ps_nh = nohoist($(col_p(i)))))
                lo_blk = (kr + 1) >> 2
                hi_blk = is_tile0 ? (min(2 * kr, max_kr) >> 2) : (max_kr >> 2)
                for b in lo_blk:hi_blk
                    vb = vreg(i, b)
                    is_first = !((i, b) in born)
                    push!(born, (i, b))
                    i0 = 4b
                    if !is_tile0 || i0 + 3 < 2 * kr
                        ld = reg_or_vload4(reg_vals, :ps_nh, i, i0 - kr, kr, use_hist)
                        if is_first
                            push!(stmts, :($vb = vfma4(vs_tmp, $ld, vzero4())))
                        else
                            push!(stmts, :($vb = vfma4(vs_tmp, $ld, $vb)))
                        end
                    else
                        lane = (2 * kr) & 3
                        if lane == 0
                            diag_v = :((VecElement(mac($vi, 0.5 * $vi, 0.0)), VecElement(0.0), VecElement(0.0), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = $diag_v))
                            else
                                push!(stmts, :($vb = (VecElement(mac($vi, 0.5 * $vi, $vb[1].value)), $vb[2], $vb[3], $vb[4])))
                            end
                        else
                            j0 = i0 - kr
                            e0 = reg_or_load1(reg_vals, :ps_nh, i, j0, kr, use_hist)
                            e1 = reg_or_load1(reg_vals, :ps_nh, i, j0 + 1, kr, use_hist)
                            vec = :((VecElement($e0), VecElement($e1), VecElement(0.5 * $vi), VecElement(0.0)))
                            if is_first
                                push!(stmts, :($vb = vfma4(vs_tmp, $vec, vzero4())))
                            else
                                push!(stmts, :($vb = vfma4(vs_tmp, $vec, $vb)))
                            end
                        end
                    end
                end
            end
        end
    end

    # Advance all N components: U_{k+D, c} = out_c * (gain_c * rising[k + 1])
    push!(stmts, :(rk = unsafe_load(pri, $k_expr + 1)))
    for c in 1:N
        f = plan.fused[c]
        if f.active && (!is_tile0 || kr >= f.k_fuse)
            src_v = val_of(f.src)
            g_sym = Symbol(:fgain_, c)
        else
            src_v = val_of(outs[c])
            g_sym = Symbol(:gain_, c)
        end
        unew = Symbol(:unew_, c)
        push!(stmts, :($unew = $src_v * ($g_sym * rk)))
        push!(stmts, :(unsafe_store!($(col_p(c)), $unew, $k_expr + $(D + 1))))
        record_hist!(c, kr + D, unew)
        if is_tile0 && kr + D >= tail_start
            push!(stmts, :($(Symbol(:tail_, c, :_, kr + D)) = $unew))
        end
        if D <= 2
            slot = (kr + D) % D
            push!(stmts, :($(Symbol(:u_, c, :_, slot)) = $unew))
        end
    end
    return nothing
end

function emit_reg_prologue!(stmts::Vector{Expr}, plan::TapePlan, ops::Vector{Operation}, N::Int, D::Int)
    m = length(ops)
    push!(stmts, :(verify_table_bounds(x, stride, order, $m)))
    push!(stmts, :(pri = pointer(rising)))
    if any(op -> op isa Integ, ops)
        push!(stmts, :(pinvk = pointer(inv_k)))
    end
    for i in 1:m
        if plan.needs_col[i] || i <= N
            push!(stmts, :($(Symbol(:pcol_, i)) = col_ptr(x, stride, $i)))
        end
    end
    # Load order-0 values needed by convolutions / bounded ops / inv_lead
    a0_needed = Set{Int}()
    for (i, op) in enumerate(ops)
        md = plan.mode[i]
        if md === :sqr_push
            push!(a0_needed, op.a)
        elseif md === :mul_push
            push!(a0_needed, op.a); push!(a0_needed, op.b)
        elseif md === :mul_deg_a
            push!(a0_needed, op.a)
        elseif md === :mul_deg_b
            push!(a0_needed, op.b)
        elseif md === :div_push || md === :inv_push || md === :div_deg || md === :inv_deg
            push!(a0_needed, op.b); push!(a0_needed, i)
            push!(stmts, :($(Symbol(:inv_, i)) = @inbounds b.inv_lead[$i]))
            push!(stmts, :($(Symbol(:uinv_, i)) = is_safe_scale($(Symbol(:inv_, i)))))
        elseif md === :sqrt_push
            push!(a0_needed, i)
            push!(stmts, :($(Symbol(:inv_, i)) = @inbounds b.inv_lead[$i]))
            push!(stmts, :($(Symbol(:uinv_, i)) = is_safe_scale($(Symbol(:inv_, i)))))
        end
    end
    reg_vals = Dict{Tuple{Int, Int}, Symbol}()
    for i in sort!(collect(a0_needed))
        s = Symbol(:a0_, i)
        push!(stmts, :($s = unsafe_load($(Symbol(:pcol_, i)), 1)))
        reg_vals[(i, 0)] = s
    end
    for c in 1:N
        push!(stmts, :($(Symbol(:gain_, c)) = gains[$c]))
        if plan.fused[c].active
            push!(stmts, :($(Symbol(:fgain_, c)) = fgains[$c]))
        end
    end
    return reg_vals
end

function emit_tile0_init!(stmts::Vector{Expr}, reg_vals::Dict{Tuple{Int, Int}, Symbol}, outs::Vector{Int}, N::Int, D::Int)
    push!(stmts, :(M = order - $D))
    push!(stmts, :(r0 = unsafe_load(pri, 1)))
    for c in 1:N
        o = outs[c]
        s_next = Symbol(:hist_, c, :_, D)
        push!(stmts, :($s_next = unsafe_load(col_ptr(x, stride, $o), 1) * ($(Symbol(:gain_, c)) * r0)))
        push!(stmts, :(unsafe_store!($(Symbol(:pcol_, c)), $s_next, $(D + 1))))
        reg_vals[(c, D)] = s_next
    end
    if D <= 2
        for c in 1:N
            if D == 1
                s1 = reg_vals[(c, 1)]
                push!(stmts, :($(Symbol(:u_, c, :_0)) = $s1))
            else
                s1 = Symbol(:hist_, c, :_1)
                push!(stmts, :($s1 = unsafe_load($(Symbol(:pcol_, c)), 2)))
                reg_vals[(c, 1)] = s1
                push!(stmts, :($(Symbol(:u_, c, :_1)) = $s1))
                push!(stmts, :($(Symbol(:u_, c, :_0)) = $(reg_vals[(c, 2)])))
            end
        end
    end
    return nothing
end

# Tile 0 straight-line hot path for `M >= k_fast`: no branches inside
# `k = 1..k_fast` so LLVM cannot sink future-block FMAs past mid-tile exits.
@generated function run_reg_tile0_fast!(
        ::Tape{N, D, Ops, Outputs}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int
    ) where {N, D, Ops, Outputs}
    return run_reg_tile0_fast_code(tape_lists(Ops, Outputs)..., N, D)
end
function run_reg_tile0_fast_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int)
    plan = analyze_tape(ops, outs, N)
    B = plan.tile_size
    k_fast = B == 32 ? 28 : (B - 1)
    stmts = Expr[]
    reg_vals = emit_reg_prologue!(stmts, plan, ops, N, D)
    emit_tile0_init!(stmts, reg_vals, outs, N, D)
    born = Set{Tuple{Int, Int}}()
    for k in 1:(k_fast - 1)
        emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, B - 1)
    end
    if k_fast == B - 1
        emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k_fast, k_fast)
    else
        exact_stmts = Expr[]
        emit_reg_order!(exact_stmts, plan, ops, outs, N, D, copy(born), copy(reg_vals), true, k_fast, k_fast)
        push!(exact_stmts, :(return nothing))
        push!(
            stmts, :(
                if M == $k_fast
                    $(exact_stmts...)
                end
            )
        )
        for k in k_fast:(B - 1)
            k > k_fast && push!(stmts, :($k > M && return nothing))
            emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, B - 1)
        end
    end
    return quote
        GC.@preserve x rising inv_k begin
            $(stmts...)
        end
        return nothing
    end
end

# Tile 0 small-order path (`M < k_fast`), separated so it never pollutes the hot path.
@noinline @generated function run_reg_tile0_small!(
        ::Tape{N, D, Ops, Outputs}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int
    ) where {N, D, Ops, Outputs}
    return run_reg_tile0_small_code(tape_lists(Ops, Outputs)..., N, D)
end
function run_reg_tile0_small_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int)
    plan = analyze_tape(ops, outs, N)
    B = plan.tile_size
    k_fast = B == 32 ? 28 : (B - 1)
    stmts = Expr[]
    reg_vals = emit_reg_prologue!(stmts, plan, ops, N, D)
    emit_tile0_init!(stmts, reg_vals, outs, N, D)
    push!(stmts, :(M < 1 && return nothing))
    if B == 32
        # Straight-line `1..8` for `8 <= M <= 15`, orders 10 to 17
        s8 = Expr[]
        born8 = Set{Tuple{Int, Int}}()
        rv8 = copy(reg_vals)
        for k in 1:7
            emit_reg_order!(s8, plan, ops, outs, N, D, born8, rv8, true, k, 15)
        end
        s8_ex = Expr[]
        emit_reg_order!(s8_ex, plan, ops, outs, N, D, copy(born8), copy(rv8), true, 8, 8)
        push!(s8_ex, :(return nothing))
        push!(
            s8, :(
                if M == 8
                    $(s8_ex...)
                end
            )
        )
        for k in 8:15
            k > 8 && push!(s8, :($k > M && return nothing))
            emit_reg_order!(s8, plan, ops, outs, N, D, born8, rv8, true, k, 15)
        end
        push!(s8, :(return nothing))
        push!(
            stmts, :(
                if 8 <= M <= 15
                    $(s8...)
                end
            )
        )
    end
    born = Set{Tuple{Int, Int}}()
    rv = copy(reg_vals)
    for k in 1:(k_fast - 1)
        push!(stmts, :($k > M && return nothing))
        emit_reg_order!(stmts, plan, ops, outs, N, D, born, rv, true, k, k_fast - 1)
    end
    return quote
        GC.@preserve x rising inv_k begin
            $(stmts...)
        end
        return nothing
    end
end

function emit_tileN_prefill!(stmts::Vector{Expr}, plan::TapePlan, ops::Vector{Operation}, N::Int, D::Int, nblk::Int)
    B_sub = 4 * nblk
    born = Set{Tuple{Int, Int}}()
    for p in plan.push_nodes
        op = ops[p]
        md = plan.mode[p]
        tup = Expr(:tuple, [Symbol(:v_, p, :_, b) for b in 0:(nblk - 1)]...)
        if md === :sqr_push
            push!(stmts, :($tup = prefill_sqr_tile($(Symbol(:pcol_, op.a)), base, Val($B_sub))))
        elseif md === :sqrt_push
            push!(stmts, :($tup = prefill_sqr_tile($(Symbol(:pcol_, p)), base, Val($B_sub))))
        elseif md === :mul_push
            push!(stmts, :($tup = prefill_mul_tile($(Symbol(:pcol_, op.a)), $(Symbol(:pcol_, op.b)), base, Val($B_sub))))
        elseif md === :div_push || md === :inv_push
            push!(stmts, :($tup = prefill_mul_tile($(Symbol(:pcol_, op.b)), $(Symbol(:pcol_, p)), base, Val($B_sub))))
        end
        for b in 0:(nblk - 1)
            push!(born, (p, b))
        end
    end
    if D <= 2
        for c in 1:N
            push!(stmts, :($(Symbol(:u_, c, :_0)) = unsafe_load($(Symbol(:pcol_, c)), base + 1)))
            D == 2 && push!(stmts, :($(Symbol(:u_, c, :_1)) = unsafe_load($(Symbol(:pcol_, c)), base + 2)))
        end
    end
    return born
end

# Subsequent full tiles loop (`base = B, 2B, ...` while `base + B - 1 <= M`):
# hoists prologue (`pcol`, `a0`, `inv_lead`, `gains`, `fgains`, bounds check)
# once across all full tiles.
@noinline @generated function run_reg_tileN_loop!(
        ::Tape{N, D, Ops, Outputs}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int, M::Int
    ) where {N, D, Ops, Outputs}
    return run_reg_tileN_loop_code(tape_lists(Ops, Outputs)..., N, D)
end
function run_reg_tileN_loop_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int)
    plan = analyze_tape(ops, outs, N)
    B = plan.tile_size
    stmts = Expr[]
    emit_reg_prologue!(stmts, plan, ops, N, D)
    body = Expr[]
    born = emit_tileN_prefill!(body, plan, ops, N, D, B >> 2)
    empty_rv = Dict{Tuple{Int, Int}, Symbol}()
    for rr in 0:(B - 1)
        emit_reg_order!(body, plan, ops, outs, N, D, born, empty_rv, false, rr, B - 1)
    end
    return quote
        GC.@preserve x rising inv_k begin
            $(stmts...)
            base = $B
            while base + $(B - 1) <= M
                $(body...)
                base += $B
            end
            return base
        end
    end
end

# Partial tile specialized on exact block count `NB = (count + 3) >> 2`:
# runs straight-line through `r_last = 4*NB - 4` (guaranteed `< count`), so
# every prefilled block is read before the first exit. Otherwise the compiler
# moves their updates behind the exits and spills them.
@noinline @generated function run_reg_tileN_nb!(
        ::Tape{N, D, Ops, Outputs}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int, base::Int, count::Int,
        ::Val{NB}
    ) where {N, D, Ops, Outputs, NB}
    return run_reg_tileN_nb_code(tape_lists(Ops, Outputs)..., N, D, NB)
end
function run_reg_tileN_nb_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, NB::Int)
    plan = analyze_tape(ops, outs, N)
    B_sub = 4 * NB
    r_straight = B_sub - 4 # 4*NB - 4: guaranteed `<= count - 1`
    stmts = Expr[]
    emit_reg_prologue!(stmts, plan, ops, N, D)
    born = emit_tileN_prefill!(stmts, plan, ops, N, D, NB)
    empty_rv = Dict{Tuple{Int, Int}, Symbol}()
    for rr in 0:(r_straight - 1)
        emit_reg_order!(stmts, plan, ops, outs, N, D, born, empty_rv, false, rr, B_sub - 1)
    end
    # Order `r_straight`: guaranteed to execute; branch once on `count == r_straight + 1`
    ex_stmts = Expr[]
    emit_reg_order!(ex_stmts, plan, ops, outs, N, D, copy(born), empty_rv, false, r_straight, r_straight)
    push!(ex_stmts, :(return nothing))
    push!(
        stmts, :(
            if count == $(r_straight + 1)
                $(ex_stmts...)
            end
        )
    )
    for rr in r_straight:(B_sub - 1)
        rr > r_straight && push!(stmts, :($rr >= count && return nothing))
        emit_reg_order!(stmts, plan, ops, outs, N, D, born, empty_rv, false, rr, B_sub - 1)
    end
    return quote
        GC.@preserve x rising inv_k begin
            $(stmts...)
        end
        return nothing
    end
end

# One method per number of blocks that a partial tile of this tape can have.
@generated function run_reg_tileN_part!(
        tape::Tape{N, D, Ops, Outputs}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int, base::Int, count::Int, ::Val{B}
    ) where {N, D, Ops, Outputs, B}
    run(nb) = :(return run_reg_tileN_nb!(tape, x, b, gains, fgains, rising, inv_k, stride, order, base, count, Val($nb)))
    branches = [:(blocks == $nb && $(run(nb))) for nb in 1:((B >> 2) - 1)]
    return Expr(:block, Expr(:meta, :inline), :(blocks = (count + 3) >> 2), branches..., run(B >> 2))
end

# --- Buffer-backed PUSH code generator (for larger tapes / ComplexF64 / Float32) ---

const INLINE_BUF_NODES = 16

@generated function run_buf_push!(
        ::Tape{N, D, Ops, Outputs}, x::Matrix{T}, acc::Matrix{T}, b::Bound{T, S},
        gains::NTuple{N, S}, fgains::NTuple{N, T}, rising::Vector{S},
        inv_k::Vector{S}, stride::Int, order::Int, ::Val{USE_FUSED}
    ) where {N, D, Ops, Outputs, T <: MachineNumber, S, USE_FUSED}
    return run_buf_push_code(tape_lists(Ops, Outputs)..., N, D, USE_FUSED, T)
end
function run_buf_push_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, USE_FUSED::Bool, @nospecialize(T::Type))
    plan = analyze_tape(ops, outs, N)
    m = length(ops)
    pad = table_pad(T)
    inline_push = USE_FUSED && m <= INLINE_BUF_NODES # gains out of range are rare
    f_sqr = inline_push ? :push_sqr_step! : :push_sqr_call!
    f_mul = inline_push ? :push_mul_step! : :push_mul_call!
    f_div = inline_push ? :push_div_step! : :push_div_call!
    f_inv = inline_push ? :push_inv_step! : :push_inv_call!
    f_sqrt = inline_push ? :push_sqrt_step! : :push_sqrt_call!
    f_chain_after = inline_push ? :push_chain_after! : :push_chain_after_call!

    val_sym(i) = Symbol(:val_, i)
    zero_stmts = [:(zero_acc_col!(acc, stride, $p, M)) for p in plan.push_nodes]

    # Build order-k body (for runtime k in 1:M)
    step_stmts = Expr[]
    for (i, op) in enumerate(ops)
        md = plan.mode[i]
        vi = val_sym(i)
        if md === :component
            push!(step_stmts, :($vi = @inbounds x[$(pad) + k + 1, $i]))
        elseif md === :var
            push!(step_stmts, :($vi = k == 1 ? (@inbounds b.weights[$(op.w + 1)]) : zero($T)))
            push!(step_stmts, :(k == 1 && (@inbounds x[$(pad) + 2, $i] = $vi)))
        elseif md === :deriv
            push!(step_stmts, :($vi = (@inbounds b.weights[$(op.w)]) * times_rising((@inbounds x[$(pad) + k + $(op.j + 1), $(op.c)]), k, $(op.j))))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :theta
            push!(step_stmts, :($vi = k <= $(plan.deg[i]) ? k * $(val_sym(op.a)) : zero($T)))
            plan.needs_col[i] && push!(step_stmts, :(k <= $(plan.deg[i]) && (@inbounds x[$(pad) + k + 1, $i] = $vi)))
        elseif md === :integ
            push!(step_stmts, :($vi = ((@inbounds b.weights[$(op.w)]) * $(val_sym(op.e))) * (@inbounds inv_k[k])))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :lin
            # Check if this Lin is a fused output
            fused_c = 0
            if USE_FUSED
                for c in 1:N
                    if outs[c] == i && plan.fused[c].active
                        fused_c = c
                        break
                    end
                end
            end
            K = length(op.args)
            if K == 0
                push!(step_stmts, :($vi = zero($T)))
            elseif fused_c != 0 && plan.fused[fused_c].k_fuse == 1
                # fused at every order
                continue
            else
                # Runtime-k degree check per operand of finite degree
                lin_body = Expr[]
                if all(a -> plan.deg[a] >= INF_DEG, op.args)
                    push!(lin_body, :($vi = (@inbounds b.weights[$(op.w + 1)]) * $(val_sym(op.args[1]))))
                    for l in 2:K
                        push!(lin_body, :($vi = mac((@inbounds b.weights[$(op.w + l)]), $(val_sym(op.args[l])), $vi)))
                    end
                else
                    # The same terms in the same order as in `run_listed_push!`.
                    push!(lin_body, :(has_lin = false; $vi = zero($T)))
                    for l in 1:K
                        a = op.args[l]
                        da = plan.deg[a]
                        if da >= INF_DEG
                            push!(
                                lin_body, :(
                                    $vi = has_lin ? mac((@inbounds b.weights[$(op.w + l)]), $(val_sym(a)), $vi) :
                                        (@inbounds b.weights[$(op.w + l)]) * $(val_sym(a));
                                    has_lin = true
                                )
                            )
                        else
                            push!(
                                lin_body, :(
                                    if k <= $da
                                        $vi = has_lin ? mac((@inbounds b.weights[$(op.w + l)]), $(val_sym(a)), $vi) :
                                            (@inbounds b.weights[$(op.w + l)]) * $(val_sym(a))
                                        has_lin = true
                                    end
                                )
                            )
                        end
                    end
                end
                if fused_c != 0
                    kf = plan.fused[fused_c].k_fuse
                    push!(
                        step_stmts, :(
                            $vi = zero($T); if k < $kf
                                $(lin_body...)
                            end
                        )
                    )
                elseif plan.deg[i] < INF_DEG
                    push!(
                        step_stmts, :(
                            $vi = zero($T); if k <= $(plan.deg[i])
                                $(lin_body...)
                            end
                        )
                    )
                else
                    append!(step_stmts, lin_body)
                end
            end
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :sqr_deg
            push!(step_stmts, :($vi = k <= $(plan.deg[i]) ? sqr_bounded_step(x, $pad, $(op.a), $(plan.deg[op.a]), k) : zero($T)))
            plan.needs_col[i] && push!(step_stmts, :(k <= $(plan.deg[i]) && (@inbounds x[$(pad) + k + 1, $i] = $vi)))
        elseif md === :mul_deg_a
            push!(step_stmts, :($vi = mul_bounded_step(x, $pad, $(op.a), $(plan.deg[op.a]), $(op.b), $(plan.deg[op.b]), k)))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :mul_deg_b
            push!(step_stmts, :($vi = mul_bounded_step(x, $pad, $(op.b), $(plan.deg[op.b]), $(op.a), $(plan.deg[op.a]), k)))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :div_deg
            push!(step_stmts, :($vi = div_bounded_step(x, $pad, $(val_sym(op.a)), $(op.b), $(plan.deg[op.b]), $i, (@inbounds b.inv_lead[$i]), k)))
            push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :inv_deg
            push!(step_stmts, :($vi = inv_bounded_step(x, $pad, $(op.b), $(plan.deg[op.b]), $i, (@inbounds b.inv_lead[$i]), k)))
            push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :sqr_push
            fk = plan.fold_two_k[i]
            ft_expr = (!USE_FUSED || fk >= INF_DEG) ? :(false) : (fk == 1 ? :(true) : :(k >= $fk))
            push!(step_stmts, :($vi = $f_sqr(x, acc, stride, $(op.a), $i, k, M, $ft_expr)))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :mul_push
            push!(step_stmts, :($vi = $f_mul(x, acc, stride, $(op.a), $(op.b), $i, k, M)))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :div_push
            push!(step_stmts, :($vi = $f_div(x, acc, stride, $(val_sym(op.a)), $(op.b), $i, (@inbounds b.inv_lead[$i]), k, M)))
        elseif md === :inv_push
            push!(step_stmts, :($vi = $f_inv(x, acc, stride, $(op.b), $i, (@inbounds b.inv_lead[$i]), k, M)))
        elseif md === :sqrt_push
            push!(step_stmts, :($vi = $f_sqrt(x, acc, stride, $(val_sym(op.a)), (@inbounds b.weights[$(op.w)]), $i, (@inbounds b.inv_lead[$i]), k, M)))
        elseif md === :chain_push
            push!(step_stmts, :($vi = push_chain_eval(x, acc, stride, $(op.e), $(op.y), $i, (@inbounds b.weights[$(op.w)]), (@inbounds inv_k[k]), k)))
            plan.needs_col[i] && push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        elseif md === :pow
            push!(step_stmts, :($vi = powcoeff(padded_col(x, $pad, $(op.a), order), padded_col(x, $pad, $i, order), (@inbounds b.exponents[$(op.r)]), k)))
            push!(step_stmts, :(@inbounds x[$(pad) + k + 1, $i] = $vi))
        end
    end
    for i in plan.chain_nodes
        op = ops[i]
        push!(step_stmts, :($f_chain_after(x, acc, stride, $(op.e), $(op.y), $i, k, M)))
    end
    # Advance all N components
    push!(step_stmts, :(rk = @inbounds rising[k + 1]))
    for c in 1:N
        f = plan.fused[c]
        if USE_FUSED && f.active
            kf = f.k_fuse
            if kf == 1
                push!(step_stmts, :(@inbounds x[$(pad) + k + $(D + 1), $c] = $(val_sym(f.src)) * (fgains[$c] * rk)))
            else
                push!(
                    step_stmts, :(
                        @inbounds x[$(pad) + k + $(D + 1), $c] = k >= $kf ?
                            $(val_sym(f.src)) * (fgains[$c] * rk) :
                            $(val_sym(outs[c])) * (gains[$c] * rk)
                    )
                )
            end
        else
            push!(step_stmts, :(@inbounds x[$(pad) + k + $(D + 1), $c] = $(val_sym(outs[c])) * (gains[$c] * rk)))
        end
    end

    adv0 = [:(@inbounds x[$(pad + D + 1), $c] = x[$(pad + 1), $(outs[c])] * (gains[$c] * rising[1])) for c in 1:N]
    return quote
        verify_table_bounds(x, stride, order, $m)
        M = order - $D
        $(adv0...)
        M < 1 && return nothing
        $(zero_stmts...)
        for k in 1:M
            $(step_stmts...)
        end
        return nothing
    end
end

@inline padded_col(x, pad::Int, col::Int, order::Int) = @inbounds view(x, (pad + 1):(pad + order + 1), col)

# --- Compute fused output gains and safety check (shared by compiled and walked paths) ---

@generated function compute_fgains(::Tape{N, D, Ops, Outputs}, b::Bound{T, S}, gains::NTuple{N, S}) where {N, D, Ops, Outputs, T <: MachineNumber, S}
    return compute_fgains_code(tape_lists(Ops, Outputs)..., N, D, T)
end
function compute_fgains_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, @nospecialize(T::Type))
    plan = analyze_tape(ops, outs, N)
    exprs = Expr[]
    safe_checks = Expr[]
    for c in 1:N
        f = plan.fused[c]
        if f.active
            base_g = f.w_idx > 0 ? :((@inbounds b.weights[$(f.w_idx)]) * gains[$c]) : :(convert($T, gains[$c]))
            if f.fold_two
                push!(
                    exprs, :(
                        let g = $base_g
                            g + g
                        end
                    )
                )
            else
                push!(exprs, base_g)
            end
            push!(safe_checks, :(is_safe_scale(fg[$c])))
        else
            push!(exprs, :(zero($T)))
        end
    end
    safe_expr = isempty(safe_checks) ? :(true) : Expr(:call, :&, safe_checks...)
    return quote
        $(Expr(:meta, :inline))
        fg = ($(exprs...),)
        return fg, $safe_expr
    end
end

# An out-of-line multi-tile tail keeps `jet!` tiny and free
# of jump tables or register spills on single-tile jets (`M < B`, e.g. order 10..30).
@noinline function run_reg_tail!(
        tape::Tape{N, D}, x::Matrix{Float64}, b::Bound{Float64, Float64},
        gains::NTuple{N, Float64}, fgains::NTuple{N, Float64}, rising::Vector{Float64},
        inv_k::Vector{Float64}, stride::Int, order::Int, M::Int,
        ::Val{B}
    ) where {N, D, B}
    base = B
    if base + (B - 1) <= M
        base = run_reg_tileN_loop!(tape, x, b, gains, fgains, rising, inv_k, stride, order, M)
    end
    if base <= M
        run_reg_tileN_part!(tape, x, b, gains, fgains, rising, inv_k, stride, order, base, M - base + 1, Val(B))
    end
    return nothing
end

# Dispatch compiled `run_machine!` to Register-Resident AVX2 PUSH or Buffer-Backed PUSH.
@generated function run_machine!(
        tape::Tape{N, D, Ops, Outputs}, x::Matrix{T}, acc::Matrix{T}, b::Bound{T, S},
        gains::NTuple{N, S}, rising::Vector{S}, inv_k::Vector{S},
        stride::Int, order::Int
    ) where {N, D, Ops, Outputs, T <: MachineNumber, S}
    return run_machine_code(tape_lists(Ops, Outputs)..., N, D, T)
end
function run_machine_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, @nospecialize(T::Type))
    plan = analyze_tape(ops, outs, N)
    if T === Float64 && plan.is_reg_push
        B = plan.tile_size
        k_fast = B == 32 ? 28 : (B - 1)
        return quote
            $(Expr(:meta, :inline))
            fgains, safe = compute_fgains(tape, b, gains)
            M = order - $D
            if safe
                if M >= $k_fast
                    run_reg_tile0_fast!(tape, x, b, gains, fgains, rising, inv_k, stride, order)
                else
                    run_reg_tile0_small!(tape, x, b, gains, fgains, rising, inv_k, stride, order)
                end
                M >= $B && run_reg_tail!(tape, x, b, gains, fgains, rising, inv_k, stride, order, M, Val($B))
            else
                run_buf_push!(tape, x, acc, b, gains, fgains, rising, inv_k, stride, order, Val(false))
            end
            return nothing
        end
    end
    return quote
        $(Expr(:meta, :inline))
        fgains, safe = compute_fgains(tape, b, gains)
        if safe
            run_buf_push!(tape, x, acc, b, gains, fgains, rising, inv_k, stride, order, Val(true))
        else
            run_buf_push!(tape, x, acc, b, gains, fgains, rising, inv_k, stride, order, Val(false))
        end
        return nothing
    end
end

# --- Walked (`Listed`) PUSH runner for `MachineNumber` (bit-identical to compiled `Tape`) ---

function run_listed_push!(
        ops::Vector{Operation}, outs::Vector{Int}, plan::TapePlan,
        x::Matrix{T}, acc::Matrix{T}, b::Bound{T, S},
        gains::Vector{S}, rising::Vector{S}, inv_k::Vector{S},
        stride::Int, order::Int, N::Int, D::Int
    ) where {T <: Number, S}
    pad = table_pad(T)
    m = length(ops)
    M = order - D
    @inbounds for c in 1:N
        x[pad + D + 1, c] = x[pad + 1, outs[c]] * (gains[c] * rising[1])
    end
    M < 1 && return nothing

    # Compute fused gains with the exact same safety rule as compiled `compute_fgains`.
    fgains = Vector{T}(undef, N)
    safe = true
    @inbounds for c in 1:N
        f = plan.fused[c]
        if f.active
            g = f.w_idx > 0 ? b.weights[f.w_idx] * gains[c] : convert(T, gains[c])
            fg = f.fold_two ? (g + g) : g
            fgains[c] = fg
            safe &= is_safe_scale(fg)
        else
            fgains[c] = zero(T)
        end
    end

    for p in plan.push_nodes
        zero_acc_col!(acc, stride, p, M)
    end
    vals = Vector{T}(undef, m)
    @inbounds for k in 1:M
        for i in 1:m
            op = ops[i]
            md = plan.mode[i]
            if md === :component
                vals[i] = x[pad + k + 1, i]
            elseif md === :var
                v = k == 1 ? b.weights[op.w + 1] : zero(T)
                vals[i] = v
                k == 1 && (x[pad + 2, i] = v)
            elseif md === :deriv
                v = b.weights[op.w] * times_rising(x[pad + k + op.j + 1, op.c], k, op.j)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :theta
                v = k <= plan.deg[i] ? k * vals[op.a] : zero(T)
                vals[i] = v
                plan.needs_col[i] && k <= plan.deg[i] && (x[pad + k + 1, i] = v)
            elseif md === :integ
                v = (b.weights[op.w] * vals[op.e]) * inv_k[k]
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :lin
                if k > plan.deg[i]
                    vals[i] = zero(T)
                else
                    has_lin = false
                    s = zero(T)
                    for l in eachindex(op.args)
                        a = op.args[l]
                        if k <= plan.deg[a]
                            s = has_lin ? mac(b.weights[op.w + l], vals[a], s) : b.weights[op.w + l] * vals[a]
                            has_lin = true
                        end
                    end
                    vals[i] = s
                end
                plan.needs_col[i] && (x[pad + k + 1, i] = vals[i])
            elseif md === :sqr_deg
                v = k <= plan.deg[i] ? sqr_bounded_step(x, pad, op.a, plan.deg[op.a], k) : zero(T)
                vals[i] = v
                plan.needs_col[i] && k <= plan.deg[i] && (x[pad + k + 1, i] = v)
            elseif md === :mul_deg_a
                v = mul_bounded_step(x, pad, op.a, plan.deg[op.a], op.b, plan.deg[op.b], k)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :mul_deg_b
                v = mul_bounded_step(x, pad, op.b, plan.deg[op.b], op.a, plan.deg[op.a], k)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :div_deg
                v = div_bounded_step(x, pad, vals[op.a], op.b, plan.deg[op.b], i, b.inv_lead[i], k)
                vals[i] = v
                x[pad + k + 1, i] = v
            elseif md === :inv_deg
                v = inv_bounded_step(x, pad, op.b, plan.deg[op.b], i, b.inv_lead[i], k)
                vals[i] = v
                x[pad + k + 1, i] = v
            elseif md === :sqr_push
                ft = safe && k >= plan.fold_two_k[i]
                v = push_sqr_step!(x, acc, stride, op.a, i, k, M, ft)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :mul_push
                v = push_mul_step!(x, acc, stride, op.a, op.b, i, k, M)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :div_push
                v = push_div_step!(x, acc, stride, vals[op.a], op.b, i, b.inv_lead[i], k, M)
                vals[i] = v
            elseif md === :inv_push
                v = push_inv_step!(x, acc, stride, op.b, i, b.inv_lead[i], k, M)
                vals[i] = v
            elseif md === :sqrt_push
                v = push_sqrt_step!(x, acc, stride, vals[op.a], b.weights[op.w], i, b.inv_lead[i], k, M)
                vals[i] = v
            elseif md === :chain_push
                v = push_chain_eval(x, acc, stride, op.e, op.y, i, b.weights[op.w], inv_k[k], k)
                vals[i] = v
                plan.needs_col[i] && (x[pad + k + 1, i] = v)
            elseif md === :pow
                v = powcoeff(padded_col(x, pad, op.a, order), padded_col(x, pad, i, order), b.exponents[op.r], k)
                vals[i] = v
                x[pad + k + 1, i] = v
            end
        end
        for i in plan.chain_nodes
            op = ops[i]::Chain
            push_chain_after!(x, acc, stride, op.e, op.y, i, k, M)
        end
        rk = rising[k + 1]
        for c in 1:N
            f = plan.fused[c]
            if safe && f.active && k >= f.k_fuse
                x[pad + k + D + 1, c] = vals[f.src] * (fgains[c] * rk)
            else
                x[pad + k + D + 1, c] = vals[outs[c]] * (gains[c] * rk)
            end
        end
    end
    return nothing
end

# --- Fast AVX2 output scaling and finiteness check for Float64 ---

@inline function restore_ptr_fast!(pu::Ptr{Float64}, px::Ptr{Float64}, len::Int, f::Float64)
    if len >= 4
        vf = vbcast4(f)
        bad = vzero_i4()
        k = 1
        while k + 7 < len
            vy0 = vmul4(vload4(px, k), vf)
            vy1 = vmul4(vload4(px, k + 4), vf)
            vstore4!(pu, k, vy0)
            vstore4!(pu, k + 4, vy1)
            bad = vor4(bad, vbitcast_i4(vsub4(vy0, vy0)))
            bad = vor4(bad, vbitcast_i4(vsub4(vy1, vy1)))
            k += 8
        end
        if k + 3 < len
            vy = vmul4(vload4(px, k), vf)
            vstore4!(pu, k, vy)
            bad = vor4(bad, vbitcast_i4(vsub4(vy, vy)))
        end
        vy = vmul4(vload4(px, len - 3), vf)
        vstore4!(pu, len - 3, vy)
        bad = vor4(bad, vbitcast_i4(vsub4(vy, vy)))
        return ((bad[1].value | bad[3].value) | (bad[2].value | bad[4].value)) == 0
    else
        s = 0.0
        for k in 1:len
            y = unsafe_load(px, k) * f
            unsafe_store!(pu, y, k)
            s += y - y
        end
        return iszero(s)
    end
end

@inline function restore_fast!(u::Vector{Float64}, x::Matrix{Float64}, col::Int, stride::Int, n::Int, e::Int)
    if ((e + 1022) % UInt) <= UInt(2045)
        f = reinterpret(Float64, ((e + 1023) % UInt64) << 52)
        len = n + 1
        @boundscheck begin
            (length(u) >= len && size(x, 1) == stride && stride >= len + 8 && size(x, 2) >= col) ||
                throw(BoundsError(u, len))
        end
        GC.@preserve u x begin
            return restore_ptr_fast!(pointer(u), col_ptr(x, stride, col), len, f)
        end
    end
    return restore_slow!(u, x, col, 4, n, e)
end

@noinline function restore_slow!(u::Vector{T}, x::Matrix{T}, col::Int, pad::Int, n::Int, e::Int) where {T <: MachineNumber}
    s = zero(scalartype(T))
    @inbounds for k in 1:(n + 1)
        y = shift(x[pad + k, col], e)
        u[k] = y
        s += zero_if_finite(y)
    end
    return iszero(s)
end

# --- Zero-call Float64 placement + order-0 sweep (`place_and_start_fast!`) ---

# Branchless normal Float64 decomposition `(binade(x), shift(x, -binade(x)), ok)`.
# For every normal nonzero `Float64`, `shift(x, -binade(x))` is a pure exponent
# bit replacement (`±1.0` for powers of two, `±(1.mant)/2` otherwise): zero FP
# multiplies and zero calls. Zero and subnormal inputs return `ok = false`.
@inline function split_normal(x::Float64)
    bits = reinterpret(UInt64, x)
    biased = Int((bits >> 52) & 0x07ff)
    biased == 0 && return (0, 0.0, false)
    mant = bits & 0x000fffffffffffff
    is_nz = UInt64(mant != 0)
    e = biased - 1023 + Int(is_nz)
    m = reinterpret(Float64, (bits & 0x800fffffffffffff) | ((UInt64(1023) - is_nz) << 52))
    return (e, m, true)
end

"`x 2^e`, and whether `lo ≤ e ≤ hi`, for bounds that keep `2^e` normal."
@inline function shift_between(x::Float64, e::Int, lo::Int, hi::Int)
    ((e - lo) % UInt) <= UInt(hi - lo) || return (0.0, false)
    return (x * reinterpret(Float64, ((e + 1023) % UInt64) << 52), true)
end
# These accept no weight and no gain that `certified` rejects, so the leaf and the
# walk return the same bits. A weight is a mantissa in ±[1/2, 1] times `2^e`. A gain
# has a mantissa in [1/4, 1], and `1/((k+1)(k+2)) > 2^-11` up to order 33.
@inline shift_weight(x::Float64, e::Int) = shift_between(x, e, 1 - weight_range(Float64), weight_range(Float64))
@inline shift_gain(x::Float64, e::Int) = shift_between(x, e, 13 - gain_range(Float64), gain_range(Float64))
@inline shift_lead(x::Float64, e::Int) = shift_between(x, e, -1000, 0)

is_fast_start_op(op) = op isa Union{Component, Var, Derivative, Lin, Mul, Sqr, Div, Inv, Theta}

# Shared code-generation helper for Float64 placement + order-0 sweep.
# Leaves `u_i` (units), `x0_i` (order-0 values), `x1_1` (when N==1, D==2), and
# `wt_w` (linear/var/deriv weights) in local SSA registers. When `write_bound`
# is false (single-tile leaf `jet_fast_*!`), skips dead stores to `b.units`,
# `b.weights`, `b.inv_lead` and unused columns, so that `b` needs no register in the sweep.
function emit_place_and_start!(
        stmts::Vector{Expr}, ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int;
        write_bound::Bool = true, needs_col::Union{Nothing, AbstractVector{Bool}} = nothing
    )
    need_x0(i::Int) = needs_col === nothing || needs_col[i] || i <= N
    push!(stmts, :(consts = b.constants; binades = b.binades))
    write_bound && push!(stmts, :(units = b.units; weights = b.weights))
    if N == 1 && D == 1
        push!(
            stmts, quote
                e0, m0, ok0 = split_normal(u[1])
                ok0 || return false
                u_1 = e0
                x0_1 = m0
                @inbounds x[5, 1] = m0
            end
        )
        write_bound && push!(stmts, :(@inbounds units[1] = e0))
    elseif N == 1 && D == 2
        push!(
            stmts, quote
                e0, m0, ok0 = split_normal(u[1])
                e1, m1_r, ok1 = split_normal(u[2])
                (ok0 & ok1) || return false
                m1 = scaled ? m1_r : m1_r * p.mantissa
                e1s = scaled ? e1 : (e1 + p.exponent)
                if e0 >= e1s
                    eu = e0
                    t0 = m0
                    t1, ok_s = shift_lead(m1, e1s - eu)
                else
                    eu = e1s
                    t0, ok_s = shift_lead(m0, e0 - eu)
                    t1 = m1
                end
                ok_s || return false
                u_1 = eu
                x0_1 = t0
                x1_1 = t1
                @inbounds x[5, 1] = t0
                @inbounds x[6, 1] = t1
            end
        )
        write_bound && push!(stmts, :(@inbounds units[1] = eu))
    else
        for c in 1:N
            uc = Symbol(:u_, c); xc = Symbol(:x0_, c)
            push!(
                stmts, quote
                    ec, mc, okc = split_normal(u[$c])
                    okc || return false
                    $uc = ec
                    $xc = mc
                    @inbounds x[5, $c] = mc
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$c] = ec))
        end
    end
    for (i, op) in enumerate(ops)
        ui = Symbol(:u_, i); xi = Symbol(:x0_, i)
        if op isa Component
            continue
        elseif op isa Var
            w0s = Symbol(:wt_, op.w); w1s = Symbol(:wt_, op.w + 1)
            push!(
                stmts, quote
                    if p.centre == 0.0
                        $ui = p.exponent
                        $w0s = p.centre
                        $w1s = p.mantissa
                    else
                        ec_v, mc_v, ok_v = split_normal(p.centre)
                        ok_v || return false
                        if ec_v >= p.exponent
                            $ui = ec_v
                            $w0s = mc_v
                            $w1s, ok_vs = shift_weight(p.mantissa, p.exponent - $ui)
                        else
                            $ui = p.exponent
                            $w0s, ok_vs = shift_weight(mc_v, ec_v - $ui)
                            $w1s = p.mantissa
                        end
                        ok_vs || return false
                    end
                    $xi = $w0s
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui; @inbounds weights[$(op.w)] = $w0s; @inbounds weights[$(op.w + 1)] = $w1s))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $w0s))
        elseif op isa Derivative
            f_val = rising_weight(Float64, 0, op.j)
            w_expr = op.j == 1 ? :(inv(p.mantissa)) : :(inv(p.mantissa^$(op.j)))
            x_src = (N == 1 && D == 2 && op.c == 1 && op.j == 1) ? :(x1_1) : :(@inbounds x[$(5 + op.j), $(op.c)])
            wsym = Symbol(:wt_, op.w)
            push!(
                stmts, quote
                    $ui = $(Symbol(:u_, op.c)) - $(op.j) * p.exponent
                    $wsym = $w_expr
                    $xi = $wsym * ($f_val * $x_src)
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui; @inbounds weights[$(op.w)] = $wsym))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        elseif op isa Sqr
            ua = Symbol(:u_, op.a); xa = Symbol(:x0_, op.a)
            push!(stmts, :($ui = 2 * $ua))
            push!(stmts, :($xi = $xa * $xa))
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        elseif op isa Mul
            ua = Symbol(:u_, op.a); ub = Symbol(:u_, op.b); xa = Symbol(:x0_, op.a); xb = Symbol(:x0_, op.b)
            push!(stmts, :($ui = $ua + $ub))
            push!(stmts, :($xi = $xa * $xb))
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        elseif op isa Div
            ua = Symbol(:u_, op.a); ub = Symbol(:u_, op.b); xa = Symbol(:x0_, op.a); xb = Symbol(:x0_, op.b)
            invs = Symbol(:inv_, i)
            push!(
                stmts, quote
                    ($xb == 0.0) && return false
                    $ui = $ua - $ub
                    $xi = $xa / $xb
                    $invs = inv($xb)
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui; @inbounds b.inv_lead[$i] = $invs))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        elseif op isa Inv
            ub = Symbol(:u_, op.b); xb = Symbol(:x0_, op.b)
            invs = Symbol(:inv_, i)
            push!(
                stmts, quote
                    ($xb == 0.0) && return false
                    $ui = -$ub
                    $xi = inv($xb)
                    $invs = -$xi
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui; @inbounds b.inv_lead[$i] = $invs))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        elseif op isa Theta
            ua = Symbol(:u_, op.a)
            push!(stmts, :($ui = $ua))
            push!(stmts, :($xi = 0.0))
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui))
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = 0.0))
        elseif op isa Lin
            K = length(op.args)
            w0_idx = op.w
            w0s = Symbol(:wt_, w0_idx)
            push!(stmts, :(e_l0 = @inbounds binades[$w0_idx]))
            push!(stmts, :(e_lin = e_l0))
            for l in 1:K
                push!(stmts, :($(Symbol(:el_, l)) = (@inbounds binades[$(w0_idx + l)]) + $(Symbol(:u_, op.args[l]))))
                push!(stmts, :(e_lin = max(e_lin, $(Symbol(:el_, l)))))
            end
            push!(
                stmts, quote
                    e_lin == NO_BINADE && return false
                    $ui = e_lin
                    if e_l0 == NO_BINADE
                        $w0s = 0.0
                    else
                        $w0s, ok_l0 = shift_weight((@inbounds consts[$w0_idx]), e_l0 - $ui)
                        ok_l0 || return false
                    end
                end
            )
            write_bound && push!(stmts, :(@inbounds units[$i] = $ui; @inbounds weights[$w0_idx] = $w0s))
            for l in 1:K
                wl = Symbol(:wt_, w0_idx + l); el = Symbol(:el_, l)
                push!(
                    stmts, quote
                        if (@inbounds binades[$(w0_idx + l)]) == NO_BINADE
                            $wl = 0.0
                        else
                            $wl, ok_ll = shift_weight((@inbounds consts[$(w0_idx + l)]), $el - $ui)
                            ok_ll || return false
                        end
                    end
                )
                write_bound && push!(stmts, :(@inbounds weights[$(w0_idx + l)] = $wl))
            end
            if K == 0
                push!(stmts, :($xi = $w0s))
            else
                push!(stmts, :(s_lin = $(Symbol(:wt_, w0_idx + 1)) * $(Symbol(:x0_, op.args[1]))))
                for l in 2:K
                    push!(stmts, :(s_lin = mac($(Symbol(:wt_, w0_idx + l)), $(Symbol(:x0_, op.args[l])), s_lin)))
                end
                push!(stmts, :($xi = $w0s + s_lin))
            end
            need_x0(i) && push!(stmts, :(@inbounds x[5, $i] = $xi))
        end
    end
    slack = headroom(Float64)
    for c in 1:N
        push!(stmts, :(($(Symbol(:u_, outs[c])) + $D * p.exponent > $(Symbol(:u_, c)) + $slack) && return false))
    end
    return nothing
end

@generated function place_and_start_fast!(
        x::Matrix{Float64}, b::Bound{Float64, Float64}, ::Tape{N, D, Ops, Outputs},
        u::NTuple{M, Float64}, scaled::Bool, p::Point{Float64, Float64}
    ) where {N, D, Ops, Outputs, M}
    return place_and_start_fast_code(tape_lists(Ops, Outputs)..., N, D)
end
function place_and_start_fast_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int)
    if length(ops) > 16 || D > 2 || !all(is_fast_start_op, ops)
        return :(return false)
    end
    stmts = Expr[]
    emit_place_and_start!(stmts, ops, outs, N, D)
    return quote
        $(Expr(:meta, :inline))
        $(stmts...)
        return true
    end
end

# One function without calls for single-tile
# `Float64` register-resident tapes (`M_ord < B`): fuses `locate`, `place_and_start`,
# `rates`, `compute_fgains`, Tile-0 AVX2 PUSH, and the output
# restoration into one leaf function.
function build_jet_fast_body(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, mode::Symbol)
    plan = analyze_tape(ops, outs, N)
    m = length(ops)
    B = plan.tile_size
    stmts = Expr[]
    push!(stmts, :((isfinite(centre) & isfinite(scale) & !iszero(scale)) || return false))
    for j in 1:max(N, D)
        push!(stmts, :(isfinite(u[$j]) || return false))
    end
    push!(
        stmts, quote
            e_R, m_R, ok_R = split_normal(scale)
            ok_R || return false
            p = Point{Float64, Float64}(centre, m_R, e_R)
        end
    )
    push!(
        stmts, quote
            @boundscheck begin
                (size(x, 1) == stride && stride >= order + 9 && size(x, 2) >= $m) || return false
            end
        end
    )
    for c in 1:N
        uout_c = N == 1 ? :(res.coefficients) : :(res[$c].coefficients)
        push!(stmts, :($(Symbol(:uout_, c)) = $uout_c))
        push!(stmts, :(@boundscheck (length($(Symbol(:uout_, c))) >= order + 1 || return false)))
    end
    # Without the writes that nothing reads.
    emit_place_and_start!(stmts, ops, outs, N, D; write_bound = false, needs_col = plan.needs_col)
    md_expr = D == 1 ? :(m_R) : :(m_R * m_R)
    push!(stmts, :(m_D = $md_expr))
    for c in 1:N
        gc = Symbol(:gain_, c); uc = Symbol(:u_, c); uo = Symbol(:u_, outs[c])
        push!(
            stmts, quote
                $gc, ok_g = shift_gain(m_D, $D * e_R + $uo - $uc)
                ok_g || return false
            end
        )
        f = plan.fused[c]
        if f.active
            fgc = Symbol(:fgain_, c)
            base_g = f.w_idx > 0 ? :($(Symbol(:wt_, f.w_idx)) * $gc) : gc
            if f.fold_two
                push!(
                    stmts, :(
                        $fgc = let g = $base_g
                            g + g
                        end
                    )
                )
            else
                push!(stmts, :($fgc = $base_g))
            end
            push!(stmts, :(is_safe_scale($fgc) || return false))
        end
        # The range of the unit is checked here, its power of two is formed when a register is free.
        push!(stmts, :(((($uc + 1022) % UInt) <= UInt(2045)) || return false))
    end
    push!(stmts, :(pri = pointer(rising)))
    for i in 1:m
        if plan.needs_col[i] || i <= N
            push!(stmts, :($(Symbol(:pcol_, i)) = col_ptr(x, stride, $i)))
        end
    end
    reg_vals = Dict{Tuple{Int, Int}, Symbol}()
    for (i, op) in enumerate(ops)
        md = plan.mode[i]
        if md === :sqr_push
            reg_vals[(op.a, 0)] = Symbol(:a0_, op.a)
        elseif md === :mul_push
            reg_vals[(op.a, 0)] = Symbol(:a0_, op.a)
            reg_vals[(op.b, 0)] = Symbol(:a0_, op.b)
        elseif md === :mul_deg_a
            reg_vals[(op.a, 0)] = Symbol(:a0_, op.a)
        elseif md === :mul_deg_b
            reg_vals[(op.b, 0)] = Symbol(:a0_, op.b)
        elseif md === :div_push || md === :inv_push || md === :div_deg || md === :inv_deg
            reg_vals[(op.b, 0)] = Symbol(:a0_, op.b)
            reg_vals[(i, 0)] = Symbol(:a0_, i)
            push!(stmts, :($(Symbol(:uinv_, i)) = is_safe_scale($(Symbol(:inv_, i)))))
        end
    end
    for i in sort!(collect(Set(k[1] for k in keys(reg_vals))))
        push!(stmts, :($(Symbol(:a0_, i)) = $(Symbol(:x0_, i))))
    end
    push!(stmts, :(M_ord = order - $D))
    push!(stmts, :(r0 = unsafe_load(pri, 1)))
    for c in 1:N
        o = outs[c]
        s_next = Symbol(:hist_, c, :_, D)
        push!(stmts, :($s_next = $(Symbol(:x0_, o)) * ($(Symbol(:gain_, c)) * r0)))
        push!(stmts, :(unsafe_store!($(Symbol(:pcol_, c)), $s_next, $(D + 1))))
        reg_vals[(c, D)] = s_next
    end
    if D <= 2
        for c in 1:N
            if D == 1
                push!(stmts, :($(Symbol(:u_, c, :_0)) = $(reg_vals[(c, 1)])))
            else
                reg_vals[(c, 1)] = :x1_1
                push!(stmts, :($(Symbol(:u_, c, :_1)) = x1_1))
                push!(stmts, :($(Symbol(:u_, c, :_0)) = $(reg_vals[(c, 2)])))
            end
        end
    end

    # Single shared output block for general exit (`@label done_out`)
    born = Set{Tuple{Int, Int}}()
    use_overlap_out = (mode === :fast && N == 1 && D == 2)
    if use_overlap_out
        # Output that overlaps the sweep, for single-push order-2 ODEs (`M_ord == 28`, i.e. order 30,
        # and general `28 <= M_ord <= 31`):
        # - k = 1..13: nothing, all registers hold sums
        # - k = 14, 18, 22, 26, 27: blocks of four up to `0..23`, long after they were stored
        # - k = 22..28: keep `tail_1_24 .. tail_1_30` in registers, and write `24..30` from there
        for k in 1:27
            emit_reg_order!(
                stmts, plan, ops, outs, N, D, born, reg_vals, true, k, B - 1;
                reg_weights = true, tail_start = 24
            )
            if k == 14
                push!(
                    stmts, quote
                        pu_1 = pointer(uout_1)
                        vf_out = vbcast4(reinterpret(Float64, ((u_1 + 1023) % UInt64) << 52))
                        px_out = nohoist(pcol_1)
                        vy_o0 = vmul4(vload4(px_out, 1), vf_out)
                        vstore4!(pu_1, 1, vy_o0)
                        bad_out = vbitcast_i4(vsub4(vy_o0, vy_o0))
                        vy_o1 = vmul4(vload4(px_out, 5), vf_out)
                        vstore4!(pu_1, 5, vy_o1)
                        bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o1, vy_o1)))
                    end
                )
            elseif k == 18
                push!(
                    stmts, quote
                        vy_o2 = vmul4(vload4(nohoist(pcol_1), 9), vf_out)
                        vstore4!(pu_1, 9, vy_o2)
                        bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o2, vy_o2)))
                    end
                )
            elseif k == 22
                push!(
                    stmts, quote
                        vy_o3 = vmul4(vload4(nohoist(pcol_1), 13), vf_out)
                        vstore4!(pu_1, 13, vy_o3)
                        bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o3, vy_o3)))
                    end
                )
            elseif k == 26
                push!(
                    stmts, quote
                        vy_o4 = vmul4(vload4(nohoist(pcol_1), 17), vf_out)
                        vstore4!(pu_1, 17, vy_o4)
                        bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o4, vy_o4)))
                    end
                )
            elseif k == 27
                push!(
                    stmts, quote
                        vy_o5 = vmul4(vload4(nohoist(pcol_1), 21), vf_out)
                        vstore4!(pu_1, 21, vy_o5)
                        bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o5, vy_o5)))
                    end
                )
            end
        end
        # `M_ord == 28`, order 30: the last coefficients come from registers.
        ex_stmts = Expr[]
        emit_reg_order!(
            ex_stmts, plan, ops, outs, N, D, copy(born), copy(reg_vals), true, 28, 28;
            reg_weights = true, tail_start = 24
        )
        push!(
            ex_stmts, quote
                vy_o6 = vmul4((VecElement(tail_1_24), VecElement(tail_1_25), VecElement(tail_1_26), VecElement(tail_1_27)), vf_out)
                vstore4!(pu_1, 25, vy_o6)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o6, vy_o6)))
                vy_o7 = vmul4((VecElement(tail_1_27), VecElement(tail_1_28), VecElement(tail_1_29), VecElement(tail_1_30)), vf_out)
                vstore4!(pu_1, 28, vy_o7)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o7, vy_o7)))
                return ((bad_out[1].value | bad_out[3].value) | (bad_out[2].value | bad_out[4].value)) == 0
            end
        )
        push!(
            stmts, :(
                if M_ord == 28
                    $(ex_stmts...)
                end
            )
        )
        # General `29 <= M_ord <= 31`: finish remaining orders, then scale 24..order
        for k in 28:31
            k > 28 && push!(stmts, :($k > M_ord && @goto tail_out))
            emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 31; reg_weights = true)
        end
        push!(
            stmts, quote
                @label tail_out
                px_t = nohoist(pcol_1)
                vy_t6 = vmul4(vload4(px_t, 25), vf_out)
                vstore4!(pu_1, 25, vy_t6)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_t6, vy_t6)))
                vy_t7 = vmul4(vload4(px_t, 29), vf_out)
                vstore4!(pu_1, 29, vy_t7)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_t7, vy_t7)))
                vy_tl = vmul4(vload4(px_t, order - 2), vf_out)
                vstore4!(pu_1, order - 2, vy_tl)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_tl, vy_tl)))
                return ((bad_out[1].value | bad_out[3].value) | (bad_out[2].value | bad_out[4].value)) == 0
            end
        )
    elseif mode === :small && N == 1 && D == 2
        # Order 10 (`M_ord == 8`): ALL 11 outputs `u_0..u_10` are ALREADY in `reg_vals` ->
        # The output comes from registers alone.
        for k in 1:7
            emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 15; reg_weights = true)
        end
        ex8 = Expr[]
        rv8 = copy(reg_vals)
        emit_reg_order!(ex8, plan, ops, outs, N, D, copy(born), rv8, true, 8, 8; reg_weights = true)
        push!(
            ex8, quote
                pu_1 = pointer(uout_1)
                vf_out = vbcast4(reinterpret(Float64, ((u_1 + 1023) % UInt64) << 52))
                vy0 = vmul4((VecElement(x0_1), VecElement(x1_1), VecElement($(rv8[(1, 2)])), VecElement($(rv8[(1, 3)]))), vf_out)
                vstore4!(pu_1, 1, vy0)
                bad_out = vbitcast_i4(vsub4(vy0, vy0))
                vy1 = vmul4((VecElement($(rv8[(1, 4)])), VecElement($(rv8[(1, 5)])), VecElement($(rv8[(1, 6)])), VecElement($(rv8[(1, 7)]))), vf_out)
                vstore4!(pu_1, 5, vy1)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy1, vy1)))
                vy2 = vmul4((VecElement($(rv8[(1, 7)])), VecElement($(rv8[(1, 8)])), VecElement($(rv8[(1, 9)])), VecElement($(rv8[(1, 10)]))), vf_out)
                vstore4!(pu_1, 8, vy2)
                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy2, vy2)))
                return ((bad_out[1].value | bad_out[3].value) | (bad_out[2].value | bad_out[4].value)) == 0
            end
        )
        push!(
            stmts, :(
                if M_ord == 8
                    $(ex8...)
                end
            )
        )
        for k in 8:15
            k > 8 && push!(stmts, :($k > M_ord && @goto done_out))
            emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 15; reg_weights = true)
        end
        push!(stmts, :(@label done_out))
        push!(stmts, :(fout_1 = reinterpret(Float64, ((u_1 + 1023) % UInt64) << 52)))
        push!(stmts, :(return restore_ptr_fast!(pointer(uout_1), pcol_1, order + 1, fout_1)))
    else
        # Any other tape with one tile: all exits share the output.
        if mode === :fast
            for k in 1:27
                emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, B - 1; reg_weights = true)
            end
            ex_stmts = Expr[]
            emit_reg_order!(ex_stmts, plan, ops, outs, N, D, copy(born), copy(reg_vals), true, 28, 28; reg_weights = true)
            push!(ex_stmts, :(@goto done_out))
            push!(
                stmts, :(
                    if M_ord == 28
                        $(ex_stmts...)
                    end
                )
            )
            for k in 28:31
                k > 28 && push!(stmts, :($k > M_ord && @goto done_out))
                emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 31; reg_weights = true)
            end
        else
            for k in 1:7
                emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 15; reg_weights = true)
            end
            ex8 = Expr[]
            emit_reg_order!(ex8, plan, ops, outs, N, D, copy(born), copy(reg_vals), true, 8, 8; reg_weights = true)
            push!(ex8, :(@goto done_out))
            push!(
                stmts, :(
                    if M_ord == 8
                        $(ex8...)
                    end
                )
            )
            for k in 8:15
                k > 8 && push!(stmts, :($k > M_ord && @goto done_out))
                emit_reg_order!(stmts, plan, ops, outs, N, D, born, reg_vals, true, k, 15; reg_weights = true)
            end
        end
        push!(stmts, :(@label done_out))
        for c in 1:N
            fc = Symbol(:fout_, c); uc = Symbol(:u_, c)
            push!(stmts, :($fc = reinterpret(Float64, (($uc + 1023) % UInt64) << 52)))
            push!(stmts, :(restore_ptr_fast!(pointer($(Symbol(:uout_, c))), $(Symbol(:pcol_, c)), order + 1, $fc) || return false))
        end
        push!(stmts, :(return true))
    end
    return quote
        GC.@preserve x rising res begin
            $(stmts...)
        end
    end
end

@noinline @generated function jet_fast_tile0!(
        x::Matrix{Float64}, b::Bound{Float64, Float64}, rising::Vector{Float64},
        stride::Int, order::Int, res, ::Tape{N, D, Ops, Outputs},
        centre::Float64, u::NTuple{M, Float64}, scaled::Bool, scale::Float64
    ) where {N, D, Ops, Outputs, M}
    M == max(N, D) || return :(return false)
    return build_jet_fast_body(tape_lists(Ops, Outputs)..., N, D, :fast)
end

@noinline @generated function jet_fast_small!(
        x::Matrix{Float64}, b::Bound{Float64, Float64}, rising::Vector{Float64},
        stride::Int, order::Int, res, ::Tape{N, D, Ops, Outputs},
        centre::Float64, u::NTuple{M, Float64}, scaled::Bool, scale::Float64
    ) where {N, D, Ops, Outputs, M}
    M == max(N, D) || return :(return false)
    return build_jet_fast_body(tape_lists(Ops, Outputs)..., N, D, :small)
end

@generated function jet_try_fast!(
        x::Matrix{Float64}, b::Bound{Float64, Float64}, rising::Vector{Float64},
        stride::Int, order::Int, res, tape::Tape{N, D, Ops, Outputs},
        centre::Float64, u::NTuple{M, Float64}, scaled::Bool, scale::Float64
    ) where {N, D, Ops, Outputs, M}
    return jet_try_fast_code(tape_lists(Ops, Outputs)..., N, D, M)
end
function jet_try_fast_code(ops::Vector{Operation}, outs::Vector{Int}, N::Int, D::Int, M::Int)
    plan = analyze_tape(ops, outs, N)
    leaf = plan.is_reg_push && plan.tile_size == 32 && D <= 2 && M == max(N, D) && all(is_fast_start_op, ops)
    leaf || return Expr(:block, Expr(:meta, :inline), :(return false))
    return quote
        $(Expr(:meta, :inline))
        last = order - $D
        28 <= last <= 31 && return jet_fast_tile0!(x, b, rising, stride, order, res, tape, centre, u, scaled, scale)
        8 <= last <= 15 && return jet_fast_small!(x, b, rising, stride, order, res, tape, centre, u, scaled, scale)
        return false
    end
end

"Write the code of a tape for every path, without compiling it, so that the writers are in the package image."
function write_all_code(tape::Tape, ::Type{T}) where {T}
    s = Tuple(shape(tape))::NTuple{2, Int}
    ops, outs = tape_lists(operations(tape), outputs(tape))
    plan = analyze_tape(ops, outs, s[1])
    compute_fgains_code(ops, outs, s..., T)
    run_machine_code(ops, outs, s..., T)
    foreach(fused -> run_buf_push_code(ops, outs, s..., fused, T), (true, false))
    T === Float64 && plan.is_reg_push || return
    run_reg_tile0_fast_code(ops, outs, s...)
    run_reg_tile0_small_code(ops, outs, s...)
    run_reg_tileN_loop_code(ops, outs, s...)
    run_reg_tileN_nb_code(ops, outs, s..., 1)
    place_and_start_fast_code(ops, outs, s...)
    jet_try_fast_code(ops, outs, s..., max(s...))
    plan.tile_size == 32 && foreach(mode -> build_jet_fast_body(ops, outs, s..., mode), (:fast, :small))
    return
end

# --- What a jet is computed in ---------------------------------------------

# For numbers that are slow by themselves, and for a single jet, the operations
# are walked as a list. Nothing is compiled anew for an equation then.
struct Listed
    ops::Vector{Operation}
    outputs::Vector{Int}
    shape::NTuple{2, Int}
    tape::Tape
    plan::TapePlan
end
function Listed(@nospecialize(tape::Tape))
    ops = collect(Operation, operations(tape))
    outs = collect(Int, outputs(tape))
    s = Tuple(shape(tape))::NTuple{2, Int}
    return Listed(ops, outs, s, tape, analyze_tape(ops, outs, s[1]))
end
shape(tape::Listed) = tape.shape
outputs(tape::Listed) = tape.outputs

# The part of a workspace that does not depend on the equation, so that the code
# that works on it is compiled once per number type.
struct Buffers{T, S}
    order::Int
    stride::Int
    table::Matrix{T}            # one column per node (padded for Float64); columns 1:N hold the solution
    acc::Matrix{T}              # PUSH accumulators for buffer-backed convolutions
    bound::Bound{T, S}
    rising::Vector{S}           # 1 / ((k+1)⋯(k+D)) at index k + 1
    inv_k::Vector{S}            # 1 / k at index k
    lead::Matrix{T}             # mantissas of the initial coefficients (j, component) …
    lead_binade::Matrix{Int}    # … and their binary exponents
    jets::Vector{Vector{T}}
    live::Vector{NTuple{2, Int}} # the columns that sums read, and the last order in them
end
