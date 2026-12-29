"""Evaluate the four replica contractions before comparing to any CFT.

Run with --full to reach the reported equal-arc size 294912 and the
unequal-arc size 73728. The default is a smaller smoke test. All estimates
are ordinary double precision. No continuum values enter this calculation.
"""

import argparse
import csv

from ising import projected_blocks, validate
from covers import reduced_overlap


def measure(n, ratio, tol, spacing):
    if n % sum(ratio):
        raise ValueError("Choose a size divisible by the sum of the cut ratios.")
    lengths = [x*(n//sum(ratio)) for x in ratio]
    projected, error = projected_blocks(lengths, tol=tol, spacing=spacing)
    w4 = reduced_overlap(projected, 1)
    ratios = [reduced_overlap(projected, m, b)/w4**m
              for m, b in [(2, 0), (3, 0), (2, 1), (3, 1)]]
    print(n, lengths, ratios, flush=True)
    return [n, n**(-.25), w4, *ratios, *projected[1], error]


def run(name, ratio, sizes, tol=4e-14, spacing=.125):
    with open(name+".csv", "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("N x W4 R20 R30 R21 R31 rankA rankB rankC sample_residual".split())
        for size in sizes:
            writer.writerow(measure(size, ratio, tol, spacing))
            stream.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    validate()
    if args.full:
        run("equal", [1, 1, 1], [1152*(2**j) for j in range(9)])
        run("unequal", [1, 2, 3], [1152*(2**j) for j in range(7)])
        run("alt-rank", [1, 1, 1], [4608, 18432, 73728, 147456], 5e-13, .17)
    else:
        run("smoke", [1, 1, 1], [36, 144, 576, 1152])
