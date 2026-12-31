# Evidence for C4, geometry

Everything here is made by the scripts in this folder and by `benchmarks/geometry.jl`, with
seeds that are written down in them. Run from the root of the repository. Machine: Zen 2, shared with
other jobs (load average 15 to 45 during these runs), Julia 1.13.3.

## The exact cover test against sampling and two independent decisions

`agreement.jl` says what is compared. *Hole seen*: not covered, and a sample of the target
is outside all discs. *Missed*: not covered, no sample is, because the hole is
smaller than the grid. Each missed one has a witness that lies on the target and outside every disc by
exact predicates, and the target is covered when all radii grow by δ = 1.25 h, h being the spacing
of the samples: that is the tolerance band. *Wrong*: any other disagreement, among the
samples, subdivision, the angles in 1024-bit arithmetic, the two kernels, and Float64 data
against their rational copies.

Families: `lattice`, discs and targets with small rational data, where tangencies and
triple points are common. `generic`, Float64 data without structure. `hard`, contacts with every kind
of boundary piece, circles through one point up to 1e-25, pinholes down to 1e-25, triangular
lattices at the critical radius `a/√3` and 1e-12 to each side (`√` exact; the lattice
is equilateral up to a rational approximation of `√3/2`).

### 10⁴ configurations, all checks

    for a in "lattice 4000" "generic 3000" "hard 3000"; do research/evidence/c4/run.sh $a 14; done

    lattice              covered hole seen    missed     wrong
    box                       58       382         5         0
    disc                      57       383         5         0
    segment                  120       318         7         0
    stadium                   12       433         0         0
    annulus                   31       411         2         0
    ellipse                   40       404         0         0
    sector                    69       370         5         0
    polyline                  76       357        11         0
    union of stadiums          7       437         0         0
    total                    470      3495        35         0   4000 configurations from 14 processes, 470 covers also proved by subdivision
    generic              covered hole seen    missed     wrong
    box                       95       236         3         0
    disc                      20       314         0         0
    segment                  211       123         0         0
    stadium                  148       185         0         0
    annulus                   17       315         1         0
    ellipse                  140       191         2         0
    sector                    76       257         0         0
    polyline                 146       185         2         0
    union of stadiums        146       186         1         0
    total                    999      1992         9         0   3000 configurations from 14 processes, 999 covers also proved by subdivision
    hard                 covered hole seen    missed     wrong
    box                      246       188       380         0
    disc                     569       447       266         0
    segment                    9        62        10         0
    stadium                   16       132        32         0
    annulus                    1        85         5         0
    ellipse                   23       104        71         0
    sector                    25       277        52         0
    total                    889      1295       816         0   3000 configurations from 14 processes, 478 covers also proved by subdivision

Disagreements of the exact test with sampling: 860 of 10,000, all *missed* holes, all
explained as above. Wrong: 0. Of the 2,358 covers 1,947 are also proved by subdivision and
all by angles.

### 10⁶ configurations

    for a in "lattice 600000" "hard 250000" "generic 150000"; do research/evidence/c4/run.sh $a 14 quick; done

`quick` asks for the decision by angles only where a cover was not proved by subdivision.

    lattice              covered hole seen    missed     wrong
    box                     8726     56913      1028         0
    disc                    8818     57412       437         0
    segment                18352     46904      1411         0
    stadium                 2254     64329        84         0
    annulus                 4799     61512       356         0
    ellipse                 9135     57407       125         0
    sector                  9063     57105       498         0
    polyline               12542     53001      1123         0
    union of stadiums       1091     65524        51         0
    total                  74780    520107      5113         0   600000 configurations from 14 processes, 74780 covers also proved by subdivision
    hard                 covered hole seen    missed     wrong
    box                    19297     14495     31715         0
    disc                   48994     37531     21025         0
    segment                  467      6441       952         0
    stadium                 1222     11166      2882         0
    annulus                  129      7244       221         0
    ellipse                 1977      8021      5547         0
    sector                  1841     23930      4903         0
    total                  73927    108828     67245         0   250000 configurations from 14 processes, 41167 covers also proved by subdivision
    generic              covered hole seen    missed     wrong
    box                     4948     11685        34         0
    disc                     972     15661        34         0
    segment                10928      5730         9         0
    stadium                 7725      8872        70         0
    annulus                 1003     15633        31         0
    ellipse                 6905      9600       162         0
    sector                  3657     12941        68         0
    polyline                7735      8916        15         0
    union of stadiums       7739      8886        41         0
    total                  51612     97924       464         0   150000 configurations from 14 processes, 51612 covers also proved by subdivision

Wrong: 0 of 1,000,000. Of the 200,319 covers 167,559 were proved by subdivision and the other 32,760
by angles.

### A bug found this way

An earlier version called a sector covered when a circle touched its arc from inside and nothing else
was exposed (`lattice`, seeds 1942 and 2185). The filter was in doubt whether the
circles meet, returned a placeholder for the point, and the next test judged the placeholder.
Now a point is used only when it is known to exist. The test "One point of contact with every kind of
boundary piece" holds all 13 kinds of piece against it.

## The review: an exact oracle of its own

The configurations above did not show four errors, all below the predicates that the Lean development
specifies, in the search for neighbours and in the conversion of numbers. `review/arrangement.jl`
decides coverage by testing every vertex and arc of the arrangement of all curves in ℚ(√D);
for ellipses the crossings are found with 1000 bits and only the arcs are tested exactly.
`review/hunt.jl` and `review/ellipse.jl` put it to random degenerate configurations. On the code before
the review, in 45 s, family 6 gave 107 wrong answers in 2,318 in Float64, and some in rationals.

1. A disc whose edge is a coordinate axis has an edge at -1e-323. That is cell 0 of a coarse grid
   and cell -1 of a fine one, and smaller discs that touch it were not found. Seven discs in Float64
   were said to cover a target with a hole.
2. Two discs that nearly touch, far from the origin, were not neighbours once their rational or BigFloat
   centres were rounded. Six discs were said to cover a target whose centre is in none.
3. The error bound of a converted rational held only at the default precision of BigFloat.
4. BigFloat data of more digits than the precision that is set were rounded before the decision.

    scripts/cap research/evidence/c4/review/hunt.sh 330 700000000 2

    family                     configurations  disagreements
    1 lattice                          26,859              0
    2 through special points           17,983              0
    3 tangent chains                   18,638              0
    4 critical lattice                  3,371              0
    5 coincident, huge, tiny           18,375              0
    6 cusp holes                       29,453              0
    7 tangent to the axes              36,408              0
    8 ellipse                           4,993              0
    total                             156,080              0

`review/determinism.jl` prints the same digest, `f168f95c8ecfa93f`, with 1, 4 and 8 threads, with a task
that keeps changing the precision of BigFloat, and with Julia 1.10.0 and 1.13.3.

## Mutations

    scripts/cap python3 research/evidence/c4/mutate.py

| mutation | file | caught by |
|---|---|---|
| none (control) | `cover.jl` | nothing: the unchanged code passes |
| touching counts as inside, exact stage | `cover.jl` | Circles through one point (degeneracies.jl:75), 2 failures |
| touching counts as inside, after the filter | `cover.jl` | Circles through one point (degeneracies.jl:67), 3 failures |
| touching counts as inside, when pruning | `cover.jl` | Tangent discs (degeneracies.jl:35), 5 failures |
| no crossing where circles touch | `predicates.jl` | One point of contact with every kind of boundary piece (degeneracies.jl:246), 11 failures |
| a doubtful crossing is judged by its placeholder | `pieces.jl` | One point of contact with every kind of boundary piece (degeneracies.jl:17), 16 failures |
| one end of every arc dropped | `cover.jl` | Circles through one point (degeneracies.jl:67), 3 failures |
| circles that cross nothing are not tested | `cover.jl` | Coincident, nested and distant discs (degeneracies.jl:142), 3 failures |
| first boundary piece not tested | `cover.jl` | Tangent discs (degeneracies.jl:34), 17 failures |
| first corner not tested | `cover.jl` | Tangent discs (degeneracies.jl:35), 7 failures |
| opening of a sector reversed | `predicates.jl` | Membership and distance (domains.jl:34), 3 failures |
| arcs run clockwise | `coverage.jl` | The exposed arcs are all that is exposed (cover.jl:164), 1 failures |
| error bound of the filter too small | `numbers.jl` | Error bounds enclose the exact value (numbers.jl:37), 107 failures |
| sign of a surd from the wrong term | `numbers.jl` | Signs of a + b√d, nested twice (numbers.jl:142), 2 failures |
| enclosures rounded inwards | `numbers.jl` | Enclosures contain the number and are narrow (numbers.jl:160), 1 failures |
| a gap between exposed points judged at its end | `coverage.jl` | Tangent discs (degeneracies.jl:50), 6 failures |
| gain: nearest points of circles skipped | `cover.jl` | No missed gain (cover.jl:129), 1 failures |
| ellipse: far circles skipped too early | `cover.jl` | One point of contact with every kind of boundary piece (degeneracies.jl:246), 6 failures |
| deep inside a box: slack forgotten and one side | `cover.jl` | Holes that are single points (degeneracies.jl:17), 2 failures |
| later of equals owns, in a cell | `index.jl` | Points on the edges of discs and cells (index.jl:130), 3 failures |
| later of equals owns, across levels | `index.jl` | Points on the edges of discs and cells (index.jl:136), 3 failures |
| last column of cells left out | `index.jl` | Tangent discs (degeneracies.jl:17), 57 failures |
| cells not linked to a new coarser one | `index.jl` | Insertions, deletions and queries interleaved (index.jl:87), 3 failures |
| neighbours: a disc found in no other cell is skipped | `index.jl` | Tangent discs (degeneracies.jl:17), 56 failures |
| a deletion moves the last record | `index.jl` | Points on the edges of discs and cells (index.jl:143), 1 failures |
| points on the edge owned without exact test | `index.jl` | Discs that touch the axes, and centres that are rounded (index.jl:101), 8 failures |
| bounding box of a sector from its corners | `cover.jl` | One point of contact with every kind of boundary piece (degeneracies.jl:247), 3 failures |
| inversion: exterior and disc confused | `coordinates.jl` | Preimages of discs, half planes and exteriors (coordinates.jl:69), 543 failures |
| filter: rounding constant halved | `numbers.jl` | Error bounds enclose the exact value (numbers.jl:37), 5 failures |
| filter: an error term of the product dropped | `numbers.jl` | Error bounds enclose the exact value (numbers.jl:37), 1 failures |
| filter: error of the square root halved | `numbers.jl` | Error bounds enclose the exact value (numbers.jl:46), 1 failures |
| filter: a difference of coordinates taken as exact | `predicates.jl` | Data enter the filter with their rounding (numbers.jl:86), 1 failures |
| filter: a converted rational taken as exact | `predicates.jl` | Data enter the filter with their rounding (numbers.jl:86), 1 failures |
| surd: no sign when the rational part is 0 | `numbers.jl` | Signs of a + b√d, nested twice (numbers.jl:142), 1 failures |
| surd: root of 0 counted | `numbers.jl` | Signs of a + b√d, nested twice (numbers.jl:142), 1 failures |
| sector: outer arc not in the sector | `predicates.jl` | Small integers: tangencies and triple points everywhere (cover.jl:45), 4 failures |
| sector: inner arc not in the sector | `predicates.jl` | Small integers: tangencies and triple points everywhere (cover.jl:45), 3 failures |
| union: only the first part asked | `cover.jl` | Growing a cover (cover.jl:108), 2 failures |
| a part without area dropped while exposed | `cover.jl` | Tangent discs (degeneracies.jl:17), 2 failures |
| index: cells of a tiny negative number and of 0 confused | `index.jl` | A hole between discs that touch the axes, in Float64 (degeneracies.jl:17), 2 failures |
| index: rounding of the centres ignored | `index.jl` | A hole between discs that nearly touch, far from the origin (degeneracies.jl:17), 3 failures |
| index: no margin at the edge of a disc | `index.jl` | The owner of a point one rounding away from an edge (index.jl:161), 1 failures |
| index: hull not rounded outwards | `index.jl` | One point of contact with every kind of boundary piece (degeneracies.jl:17), 29 failures |
| index: old children kept by a new level between | `index.jl` | Insertions, deletions and queries interleaved (index.jl:87), 2 failures |
| index: a deletion leaves a record | `index.jl` | Insertions, deletions and queries interleaved (index.jl:87), 3 failures |
| gain: first probe skipped | `cover.jl` | Disjoint from, inside of and around a disc (domains.jl:129), 8 failures |
| gain: a point on the circle pruned as inside | `cover.jl` | Discs that touch a domain (domains.jl:138), 3 failures |
| a circle crosses itself | `predicates.jl` | Tangent discs (degeneracies.jl:30), 2 failures |
| BigFloat read at the ambient precision | `numbers.jl` | A BigFloat is read exactly at any precision (numbers.jl:117), 6 failures |
| rational rounded at the ambient precision | `numbers.jl` | Rounding a rational to Float64 (numbers.jl:106), 201 failures |
| box of a sector: slack without the apex | `recttree.jl` | A small sector with a far apex is in its bounding box (domains.jl:174), 4 failures |

50 of 50 turn the suite red, each in bounded time. A first round of 23 found two gaps, now closed:
the exact stage of the test for touching circles, and ties between discs in different grids. The
review found four more: a coordinate difference, a converted rational and the parameter of an ellipse
taken without rounding, and the margin at the edge of an owner's disc. The third can be seen only when
the roots are isolated to fewer than the 60 bits used, so it is not in the table.

Four mutations change no answer and are not in the table: the end of a segment or of the side of a box left out,
and two corners of a stadium or one of an ellipse not tested. That point is tested as another one
too, and on a smooth boundary one corner is enough.

## Time

    scripts/cap julia --project=. -t1 benchmarks/geometry.jl

Floors are integer operation counts times the primitives of `benchmarks/primitives.jl`; the
derivations are in `benchmarks/geometry.jl`. *1 load* is the floor for any index. *2 loads* is
the floor for one that keeps a directory apart from the discs. *Layout* is the floor for the
hash grid used here, through the bytes it occupies.

    Median ns per query, and per load, over runs of 100,000. Floors: one dependent load through
    24 bytes per disc; two; and the layout of DiscIndex.
    family      discs  levels     MB   read insert µs     query  floor, 1 load floor, 2 loads  floor, layout  bytes
    uniform       986       1    0.2    7.2      0.68      39.2     6.0 ×6.52      7.2 ×5.43     17.3 ×2.27       0
    uniform     10000       1    2.4    7.0      1.17      56.1     8.2 ×6.81     11.7 ×4.81     41.3 ×1.36       0
    uniform     99960       1   24.2    7.1      3.68     376.6    61.7 ×6.10    118.5 ×3.18    311.0 ×1.21       0
    uniform   1000000       1  241.7    7.1      5.19     707.6   168.2 ×4.21    331.5 ×2.13    521.3 ×1.36       0
    graded        987      21    0.3    8.1      1.56     180.7     6.1 ×29.76     7.3 ×24.79    24.2 ×7.45       0
    graded       9983      20    2.7    6.9      1.85     323.6     8.4 ×38.37    12.0 ×26.93    99.0 ×3.27       0
    graded      99897      21   26.6    6.7      3.88    1212.8   117.7 ×10.30   230.6 ×5.26    508.5 ×2.38       0
    graded     999542      21  262.5    6.7      5.93    1876.1   210.7 ×8.91    416.3 ×4.51    819.8 ×2.29       0
    both crossings of two circles 18.2 ns, point in disc 15.9 ns
                              discs  covered   time ms   µs/disc  floor ms   ratio   gain µs
    60 × 60 box                5372     true     15.35      2.86      0.79   19.42      1.03
    growth                     1221     true      2.72      2.23      0.18   15.48      0.89
    growth                    10767     true     33.79      3.14      1.59   21.21      1.22
    growth                   102214     true    682.84      6.68     15.25   44.76      4.89
    time grows as discs^1.25

**Point location.** Against the floor of its own layout the index is within 3× at every size for discs
of similar size, and from 10⁵ discs for radii that span six powers of ten. For few discs of such
different sizes it is not: the search over 21 levels takes two rounds of four look-ups with
unpredictable outcomes. Against the strict floor of one load it is within 3× nowhere. The number of
records read does not grow with the number of discs.

**Covers.** The floor counts the crossings of circles, two constructions and two tests for each pair, at the
speed of the package's own error-bounded arithmetic. Finding neighbours is not in it. The
exponent above 1 comes from the caches: the work per disc is constant, and its cost grows from 2.3 to
almost 7 μs when the data leave the shared cache.

