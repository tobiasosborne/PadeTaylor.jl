# Chart builders and readers repeatedly use these method instances.
# Specialise on the field and the density, independently of jet order.
if ccall(:jl_generating_output, Cint, ()) != 0
    for T in (Float64, ComplexF64)
        P = KernelProfile{T, Float64}
        precompile(radius_at, (P, Float64))
        precompile(radial_error, (P, Float64))
        for k in (TaylorKernel(), PadeKernel(1, 1), TauKernel(SimplePole(-1)), TauKernel(DoublePole()))
            A = Model{typeof(k), T, T, Float64, P, Float64}
            precompile(build!, (KernelWorkspace{T}, typeof(k), Vector{T}))
            precompile(build!, (KernelWorkspace{T}, typeof(k), LocalJet{Vector{T}, T, Float64}))
            precompile(derivatives, (A, T, Val{3}))
            precompile(evaluation_error, (A, T))
            precompile(singularities, (A,))
            precompile(functionzeros, (A,))
        end
    end
end
