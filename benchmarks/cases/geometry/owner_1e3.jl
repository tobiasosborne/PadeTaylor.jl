"The owner of a point among 1,000 discs of about equal size: all in the inner caches."
module GeometryBenchmarks
    include("../../geometry.jl")
end

query = GeometryBenchmarks.uniformquery(10^3)
counts = GeometryBenchmarks.ownercounts(length(query.index))
BenchmarkCase("owner_1e3", query, Work(counts.derivation; counts.chain, counts.total, counts.loads, counts.reach), 0.0)
