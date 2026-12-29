"""Replica contractions for a periodic critical Ising ground state.

There are three consecutive arcs. A spin permutation and a permutation
of ordered fermion modes differ by an occupation-dependent sign. On the
allowed block parities that sign has just four Fourier components here.
We compute them exactly and evaluate four real Gaussian overlaps.
The file contains no CFT data. The parameter b selects a skew cover.
"""

from functools import lru_cache

import numpy as np


def blocks(m, b=0):
    """Image of each arc of each replica under the chosen permutation."""
    if m not in (1, 2, 3) or b not in (0, 1):
        raise ValueError("This small Walsh implementation supports m=1,2,3 and b=0,1.")
    result = []
    for j in range(m):
        for k in range(4):
            a = 4*j + k
            beta = 4*j + (k+1) % 4
            gamma = 4*((j + [1, b, -1, -b][k]) % m) + (k+2) % 4
            result.extend([3*a, 3*beta+1, 3*gamma+2])
    return np.array(result)


def binary_kernel(matrix):
    """Return free columns and a basis for the nullspace over F_2."""
    a = matrix.copy() % 2
    nr, nc = a.shape
    pivots = []
    for col in range(nc):
        row = len(pivots)
        options = np.flatnonzero(a[row:, col])
        if not len(options):
            continue
        pivot = row + options[0]
        a[[row, pivot]] = a[[pivot, row]]
        eliminate = a[:, col].copy()
        eliminate[row] = 0
        a ^= eliminate[:, None] * a[row, :]
        pivots.append(col)
    free = np.delete(np.arange(nc), pivots)
    basis = np.eye(nc, dtype=int)[free]
    basis[:, pivots] = a[:len(pivots), free].T
    return free, basis


@lru_cache(maxsize=8)
def characters(m, b=0):
    P = blocks(m, b)
    n = 4*m
    even = np.repeat(np.eye(n, dtype=int), 3, axis=1)
    constraints = np.vstack([even, even[:, P]])
    free, basis = binary_kernel(constraints)
    d = len(basis)
    assert d == n+1 and not np.any((constraints @ basis.T) % 2)
    inv = np.triu(P[:, None] > P[None, :], 1).astype(int)
    form = basis @ inv @ basis.T % 2
    vectors = (np.arange(1 << d)[:, None] >> np.arange(d)) & 1
    target = 1 - 2 * (np.sum((vectors @ form)*vectors, axis=1) % 2)
    coeff = target.astype(float)
    for k in range(d):
        pair = coeff.reshape(-1, 2, 1 << k)
        x, y = pair[:, 0].copy(), pair[:, 1].copy()
        pair[:, 0] = .5*(x+y)
        pair[:, 1] = .5*(x-y)
    idx = np.flatnonzero(coeff)
    signs = np.ones((len(idx), 3*n), dtype=int)
    signs[:, free] = 1 - 2*vectors[idx]
    assert len(idx) == 4
    np.testing.assert_array_equal(coeff[idx] @ (1-2*((vectors[idx] @ vectors.T) % 2)),
                                  target)
    return P, signs, coeff[idx]


def dense_overlap(Q, m, b=0):
    """Direct spin invariant using an uncompressed real Majorana matrix."""
    length = len(Q)//3
    P, signs, coeff = characters(m, b)
    idx = (length*P[:, None]+np.arange(length)[None, :]).ravel()
    Qn = np.kron(np.eye(4*m), Q)
    swapped = Qn[np.ix_(idx, idx)]
    values = []
    for sig in signs:
        z = np.repeat(sig, length)
        sg, logdet = np.linalg.slogdet(.5*(Qn + z[:, None]*swapped*z[None, :]))
        if sg <= 0:
            raise ArithmeticError("Unexpected overlap sign. Check the even sector.")
        values.append(np.exp(.5*logdet))
    return coeff @ values


def reduced_overlap(projected, m, b=0):
    """Use det(I+AB)=det(I+BA) on the off-diagonal block subspaces."""
    n = 4*m
    grams, widths = projected
    r = len(grams[0])
    P, signs, coeff = characters(m, b)
    if sum(widths) != r or min(widths) < 1:
        raise ArithmeticError("The projection widths must be supplied explicitly.")
    cuts = np.cumsum([0]+widths)
    values = []
    for sig in signs:
        W = np.zeros((n*r, n*r))
        for arc in range(3):
            for j in range(n):
                u = P[3*j+arc]//3
                W[r*u:r*(u+1), r*j:r*(j+1)] += sig[3*j+arc]*grams[arc]
        # M^T acting within each group of projected rows.
        out = np.empty_like(W)
        for j in range(n):
            for a in range(3):
                u = P[3*j+a]//3
                i, k = cuts[a:a+2]
                out[r*j+i:r*j+k, :] = .5*sig[3*j+a]*W[r*u+i:r*u+k, :]
        out.flat[::len(out)+1] += .5
        sg, logdet = np.linalg.slogdet(out)
        if sg <= 0:
            raise ArithmeticError("Recheck ranks and Majorana convention.")
        values.append(np.exp(.5*logdet))
    return coeff @ values
