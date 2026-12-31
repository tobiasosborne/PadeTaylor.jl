# ADR · One hash grid per octave of radii

Accepted 2026-12-31.

A disc with `2^ℓ ≤ r < 2^(ℓ+1)` is written into the cells it meets, at most nine, of the grid
with spacing `2^(ℓ+1)`. There is a grid for every `ℓ` that occurs and no
other length, so scaling the data by a power of two changes no bit of any answer.
If a cell exists, so do the cells around it at all coarser levels in use. The
finest cell around a point is then found by a search over levels in
`⌈log₅(L + 1)⌉` rounds of four look-ups, and links lead from it to the coarser
cells that store discs. The number of discs does not enter.

Records are copied into the cells: a query follows two dependent loads (cell, records)
instead of three (cell, numbers, records). A layout with numbers and one copy of each
record is a quarter of the size and was slower at every size from 10³ to 10⁶
(45 against 36 ns, 790 against 690 ns).

The hash table is made of cache lines of two slots at a load of at most 1/4. Whether a cell
exists is unpredictable, so slots are compared without a branch. A table with
ordinary probing at load 1/2 spent most of a query in mispredicted branches.

A search for all discs near a region meets most of them in several cells. A disc that reaches
over the left or lower edge of a cell in the range is left to the cell there, so few are
collected twice. That took a search from 0.74 to 0.45 μs.

**Rejected.** A tree over the discs: `O(log n)` dependent loads. A uniform grid: it
has a length scale and fails for radii that span six orders of magnitude.

**Ties.** The owner of a point is the disc of least depth, and among equals the
one inserted first. Records in a cell stay in the order of insertion, also after a
deletion, so the scan needs no comparison of numbers.

**Depth.** For convex domains, the Minkowski gauge about the centre. For annuli,
the distance from the middle circle over half the width. For sectors, a gauge made
from the distance to the boundary. All are 1 exactly on the boundary and move with
the domain (`depth_convex_similarity`, `annulusDepth_similarity`,
`distGauge_similarity`).
