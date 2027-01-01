using Painleve, PadeTaylor, Test

# All topics, or those named as arguments, so that several can run side by side:
# `julia --project=lib/Painleve -e 'using Pkg; Pkg.test(test_args = ["tau"])'`.
const topics = isempty(ARGS) ? ["equations", "functions", "tau", "backlund", "named", "tronquees", "rational", "classical", "closed", "atlases", "surfaces", "pvi", "connection"] : ARGS
for topic in topics
    @testset "$topic" begin
        include("$topic.jl")
    end
end
