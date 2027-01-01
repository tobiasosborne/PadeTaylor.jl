# The first complex pole strings of PII

The logarithmic neighbourhood in [waves.md](waves.md) leaves out
the points where one wave is of order √x. Here is a local chart
for those points. It gives a proof of the pole itself even if the
asymptotic predictor is inaccurate.

Write x=−z, t=2x^(3/2)/3, q=√x u, with the same rotation of
q,z as in the two-wave construction. Direct differentiation gives

    u″ + u = 2u³ − u′/t + u/(9t²) + 2α/(3t).

Discard the vanishing terms to predict the first poles. The growing
harmonic is

    A = M exp(iσ(t−b log(3t/2))) / √(3t/2),

where σ=+1 and M=P for the upper string in z, or σ=−1 and M=Q
for the lower. In a bounded neighbourhood of a distant point the
limiting harmonic obeys A′=iσ A. The zero-energy separatrix
u=A/(1+A²/4) has u′²=u⁴−u², solves u″+u=2u³ and starts with A
at A=0. At A=2i(−1)ⁿ the residue in t is −σ(−1)ⁿ, hence
σ(−1)ⁿ in z. Taking a logarithm gives the predictor equation

    t = nπ + σπ/2 − iσ log(2/M) + (b−iσ/2) log(3t/2).

Use the principal logarithms with a fixed marking. The label n
refers to this convention. The iteration only selects three physical
points on the transverse path. It locates an entrance at t+iσD,
a change of coordinate at t+iσ/2 and the trial centre at t.
Use the rounded points themselves throughout.

At the entrance evaluate the exact Stokes-selected wave solution,
including its derivative, by the balanced tail test. Transfer both
balls along the first segment with validated Taylor discs in the
physical coordinate. At the second point compute the entire lift
of the enclosed state to the [regular pole coordinates](pole_disc.md)
with A₀=σ(−1)ⁿ. This only requires a nonzero finite value there.
The second segment uses Taylor discs of that polynomial system. At
the trial centre, apply the disc-wide contraction and pole count tests.
An accepted disc contains exactly one simple pole, whose residue is
A₀ and whose location is in the returned ball. These conclusions
use no error estimate on the separatrix approximation. The remaining
hypotheses are the wave marking and spectral identification in
waves.md. In particular this test does not count poles between cells,
or certify that all sufficiently distant cells will succeed with
one choice of D and of the working precision.
