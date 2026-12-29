"""Two ways to evaluate a vacuum permutation invariant.

Use the even, antiperiodic Majorana sector of the periodic critical Ising
chain H = -sum(XX + Z). The single orthogonal Toeplitz matrix Q is the
off-diagonal Majorana covariance, up to convention. A spin rotation gives
the equivalent real spin Hamiltonian -sum(ZZ + X) used in the direct test.

Large chains use an approximate low-rank projection only on off-diagonal
blocks. The sampled residuals are diagnostics, not rigorous error bounds.
The dense spin test independently builds a ground state and forms the
operator Schmidt probabilities of the squared partial transpose.
"""

import numpy as np
from scipy import linalg as la
from scipy.fft import fft, ifft
from scipy.sparse.linalg import LinearOperator, eigsh

from covers import blocks, dense_overlap, reduced_overlap


def kernel(N, d):
    return -1 / (N * np.sin(np.pi * (d - .5) / N))


def subspace(N, length, tol, spacing):
    """Sample columns on a log grid near the two ends of a block."""
    a = np.arange(length)[:, None]
    js = np.rint(np.expm1(np.arange(0, np.log(N-length)+.1, spacing))).astype(int)
    js = np.unique(np.r_[0, js, N-length-1])
    js = js[js < N-length]

    def samples(j):
        data = np.hstack([kernel(N, a-length-j[None, :]), kernel(N, a+1+j[None, :])])
        return data / la.norm(data, axis=0)

    U, sv, _ = la.svd(samples(js), full_matrices=False)
    U = U[:, sv > sv[0]*tol].copy()
    check = samples(np.unique(np.rint(np.geomspace(1, N-length, 37)).astype(int))-1)
    residual = la.norm(check - U@(U.T@check))
    if residual > 1e-8:
        raise ArithmeticError("Tighten the projection or sample more densely.")
    return U, residual


def projected_blocks(lengths, tol=4e-14, spacing=.125):
    """Return V^T P_j V for V=Q^T U, the ranks and a sampled residual."""
    N = sum(lengths)
    starts = np.cumsum([0]+list(lengths))
    ix = np.arange(N)
    phase = np.exp(1j*np.pi*ix/N)[:, None]
    symbol = fft(kernel(N, -ix)*phase[:, 0])[:, None]
    widths, residuals, factors = [], [], {}
    for ln in dict.fromkeys(lengths):
        U, error = subspace(N, ln, tol, spacing)
        residuals.append(error)
        k = U.shape[1]
        Y = np.empty((N, k))
        for j in range(0, k, 8):
            f = fft(phase[:ln]*U[:, j:j+8], n=N, axis=0)
            Y[:, j:j+8] = (ifft(symbol*f, axis=0) * phase.conj()).real
        factors[ln] = Y
    widths = [factors[x].shape[1] for x in lengths]
    grams = []
    for left, right in zip(starts[:-1], starts[1:]):
        # Translate the first block by antiperiodicity.
        V = np.empty((right-left, sum(widths)))
        k = 0
        for offset, ln, width in zip(starts, lengths, widths):
            a = (left-offset) % N
            factor = factors[ln][a:a+right-left]
            V[:, k:k+width] = -factor if left < offset else factor
            k += width
        grams.append(V.T@V)
    np.testing.assert_allclose(sum(grams), np.eye(sum(widths)), rtol=0, atol=1e-10)
    return (grams, widths), max(residuals)


def ground(N):
    """Spin-basis diagonalization. Check the known ground energy."""
    states = np.arange(1 << N)
    diagonal = np.zeros_like(states, dtype=float)
    for j in range(N):
        diagonal += 2*((states >> j ^ states >> ((j+1) % N)) & 1)-1

    def apply(v):
        out = diagonal*v
        for j in range(N):
            t = v.reshape(-1, 2, 1 << j)
            out.reshape(t.shape)[:] -= t[:, ::-1, :]
        return out

    H = LinearOperator((1 << N, 1 << N), matvec=apply, dtype=float)
    E, psi = eigsh(H, k=1, which="SA", tol=1e-13, v0=np.ones(len(states)))
    np.testing.assert_allclose(E[0], -2/np.sin(np.pi/(2*N)), rtol=0, atol=1e-10)
    return psi[:, 0]


def omega_spectrum(psi):
    da, db, dc = psi.shape
    amp = psi.transpose(0, 2, 1).reshape(da*dc, db)
    rho = amp@amp.conj().T
    X = rho.reshape(da, dc, da, dc).transpose(2, 1, 0, 3).reshape(da*dc, da*dc)
    F = (X@X).reshape(da, dc, da, dc).transpose(0, 2, 1, 3).reshape(da*da, dc*dc)
    p = la.svdvals(F)**2
    return p / p.sum()


def explicit_replica(psi, m):
    """Contract the permutation word directly. Arc A has identity gluing."""
    rho = np.tensordot(psi, psi.conj(), axes=([0], [0]))
    perms = blocks(m, 0).reshape(-1, 3) // 3
    args = []
    for j, (_, beta, gamma) in enumerate(perms):
        args.extend([rho, [2*j, 2*j+1, 2*beta, 2*gamma+1]])
    return np.einsum(*args, [], optimize="greedy")


def validate():
    rng = np.random.default_rng(349)
    for shape in ((2, 2, 2), (3, 2, 2), (2, 2, 3)):
        v = rng.normal(size=shape) + 1j*rng.normal(size=shape)
        psi = v / np.linalg.norm(v)
        p = omega_spectrum(psi)
        den = explicit_replica(psi, 1)
        for m in (2, 3):
            np.testing.assert_allclose(explicit_replica(psi, m)/den**m,
                                       sum(p**m), rtol=0, atol=1e-11)
    print("Explicit permutations match the operator for complex tensors")
    for length in (1, 2, 3, 4, 5):
        N = 3*length
        p = omega_spectrum(ground(N).reshape([1 << length]*3))
        G, _ = projected_blocks((length,)*3)
        idx = np.arange(N)
        Q = kernel(N, idx[:, None]-idx[None, :])
        den = dense_overlap(Q, 1)
        for m in (1, 2, 3):
            s = dense_overlap(Q, m)/den**m
            np.testing.assert_allclose(s, sum(p**m), rtol=0, atol=1e-11)
            for b in (0, 1):
                np.testing.assert_allclose(dense_overlap(Q, m, b), reduced_overlap(G, m, b),
                                           rtol=1e-11, atol=0)
        print("Checked spin wave function and both Gaussian calculations at N =", N)
    psi = ground(12).reshape(4, 16, 64)
    p = omega_spectrum(psi)
    G, _ = projected_blocks((2, 4, 6))
    for m in (2, 3):
        s = reduced_overlap(G, m)/reduced_overlap(G, 1)**m
        np.testing.assert_allclose(s, sum(p**m), rtol=0, atol=1e-11)
    print("Checked unequal arcs at N = 12")


if __name__ == "__main__":
    validate()
