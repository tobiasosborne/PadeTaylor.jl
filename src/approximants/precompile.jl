# Building and reading approximants repeatedly uses these method instances.
# Specialise on the field and the density, independently of jet order. The
# 256-bit instances take longer to compile than a whole path takes to run.
if PRECOMPILE_ALL && ccall(:jl_generating_output, Cint, ()) != 0
    for T in (Float64, ComplexF64, BigFloat, Complex{BigFloat})
        S = _measuretype(T)
        P = KernelProfile{T, S}
        D = ReadDomain{P, S}
        precompile(read_domain, (P, Float64))
        precompile(radius_at, (P, Float64))
        precompile(_along, (P, S, S))
        precompile(_along, (P, S, Complex{S}))
        precompile(radial_error, (P, Float64))
        precompile(in, (S, D))
        precompile(in, (Complex{S}, D))
        for k in (TaylorKernel(), PadeKernel(1, 1), TauKernel(SimplePole(-1)), TauKernel(DoublePole()))
            J = LocalJet{Vector{T}, T, S}
            A = Model{typeof(k), T, T, S, P, S}
            precompile(build!, (KernelWorkspace{T, S}, typeof(k), Vector{T}))
            precompile(build!, (KernelWorkspace{T, S}, typeof(k), J))
            precompile(build, (typeof(k), Vector{T}))
            precompile(build, (typeof(k), J))
            precompile(A, (complex(T),))
            precompile(derivatives, (A, T, Val{3}))
            precompile(evaluation_error, (A, T))
            precompile(singularities, (A,))
            precompile(functionzeros, (A,))
        end
    end
end
