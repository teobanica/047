# Test of the even level theory on the only available example, G = S_N,
# which first differs from S_N^+ at level k = 4 (r = 2). With v the first new
# vector and T its matrix on 2+2 legs, we check that TT* = lambda P + c T,
# that the entries of TT* having a_1 = b_1 or a_2 = b_2 are those of
# lambda P, and that T has 2 eigenvalues on W_2, with the multiplicities of
# the symmetric and antisymmetric parts. We then check the proof of
# Proposition 4.2: with B = N T, with F the flip and D the projection on
# distinct indices, we have |<FD,B>|^2 = p kappa, with p the probability of
# the antipodal pairing and kappa = N(N-1)/N^2, and the orthogonal projection
# E on End(u x u), spanned by the 15 partitions of 2+2 points, does not
# increase the operator norm, tested on FD and on random matrices.
import numpy as np
from itertools import product
from partitions import partitions, candidates, refinements, blocks, canon, falling

rng = np.random.default_rng(0)
for N in (5, 6, 7, 8):
    K = candidates(4)
    val = {p: mu / falling(N, blocks(p)) for p, mu in refinements(K[0])}
    v = np.zeros((N,) * 4)
    for i in product(range(N), repeat=4):
        v[i] = val.get(canon(i), 0.0)
    v /= np.linalg.norm(v)
    T = v.transpose(0, 1, 3, 2).reshape(N * N, N * N)
    # projection onto W_2: zero diagonal, zero row and column sums
    cons = []
    for a in range(N):
        d = np.zeros((N, N)); d[a, a] = 1; cons.append(d.ravel())
        d = np.zeros((N, N)); d[a, :] = 1; cons.append(d.ravel())
        d = np.zeros((N, N)); d[:, a] = 1; cons.append(d.ravel())
    U, s, Vt = np.linalg.svd(np.array(cons), full_matrices=False)
    W = Vt[s > 1e-9]
    P = np.eye(N * N) - W.T @ W
    d2 = int(round(np.trace(P)))
    TT = T @ T.T
    lam = 1.0 / d2
    c = np.sum((TT - lam * P) * T) / np.sum(T * T)
    err1 = np.abs(TT - lam * P - c * T).max()
    idx = [(a, b) for a in product(range(N), repeat=2) for b in product(range(N), repeat=2)
           if a[0] == b[0] or a[1] == b[1]]
    err2 = max(abs(TT[a[0] * N + a[1], b[0] * N + b[1]] - lam * P[a[0] * N + a[1], b[0] * N + b[1]])
               for a, b in idx)
    ev = np.round(np.linalg.eigvalsh(T) * np.sqrt(d2), 6)
    vals, mult = np.unique(ev[np.abs(ev) > 1e-6], return_counts=True)
    print("N =", N, " d_2 =", d2, " errors: %.1e %.1e" % (err1, err2),
          " multiplicities:", sorted(mult.tolist()), "expected:",
          sorted([N * (N - 3) // 2, (N - 1) * (N - 2) // 2]))
    # Proposition 4.2
    FD = np.zeros((N * N, N * N))
    for a in range(N):
        for b in range(N):
            if a != b:
                FD[a * N + b, b * N + a] = 1
    B = N * T
    kappa = N * (N - 1) / N ** 2
    p = sum(v[i] ** 2 for i in product(range(N), repeat=4) if canon(i) == canon((0, 1, 0, 1)))
    pairing = np.sum(FD * B) / N ** 2
    basis = []
    for q in partitions(4):
        M = np.zeros((N,) * 4)
        for i in product(range(N), repeat=4):
            if all(i[x] == i[y] for x in range(4) for y in range(4) if q[x] == q[y]):
                M[i] = 1
        basis.append(M.transpose(0, 1, 3, 2).reshape(N * N, N * N).ravel())
    Q, _ = np.linalg.qr(np.array(basis).T)
    E = lambda Y: (Q @ (Q.T @ Y.ravel())).reshape(N * N, N * N)
    A = E(FD)
    worst = 0.0
    for _ in range(20):
        Y = rng.standard_normal((N * N, N * N))
        worst = max(worst, np.linalg.norm(E(Y), 2) / np.linalg.norm(Y, 2))
    print("       p = %.4f, |<FD,B>|^2 - p kappa = %.1e, ||A|| = %.4f, ||A-FD||_2^2 = %.1e <= (1-p) kappa = %.4f,"
          " max ||E(Y)||/||Y|| = %.4f" % (p, pairing ** 2 - p * kappa, np.linalg.norm(A, 2),
                                          np.sum((A - FD) ** 2) / N ** 2, (1 - p) * kappa, worst))
