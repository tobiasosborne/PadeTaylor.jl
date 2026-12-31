"Whether a disc adds anything to the covered half of a 60 × 60 box."
module GeometryBenchmarks
    include("../../geometry.jl")
end

query = GeometryBenchmarks.gainquery(60.0)
counts = GeometryBenchmarks.gaincounts(query)
BenchmarkCase("cover_gain", query, Work(counts.derivation; counts.chain, counts.total, counts.loads, counts.reach), 0.0)
