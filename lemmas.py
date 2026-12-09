# Checks of the combinatorial lemmas of the paper.
# (1) The singleton bound (2N-k-2) E(S) <= k(k-4) + 2 E(Z_2), tested in
# floating point at k = 7, 8, 9 on the whole space of S_N-invariant tensors
# which sum up to 0 over each index and vanish when 2 cyclic neighbors are
# equal: we print the smallest eigenvalue of the corresponding quadratic
# form, relative to the norm, which must be positive.
# (2) The parity lemma at k = 2r+1: with distinct cyclic neighbors,
# 2S + Z_2 + ... + Z_{r-1} >= 2. Brute force at k = 7, 9, 11.
# (3) At k = 2r: with distinct cyclic neighbors, and with a kernel which is
# not the antipodal pairing, S + Z_2 + ... + Z_{r-1} >= 2. Brute force at
# k = 6,...,12, with the values of this sum being counted.
import numpy as np
from partitions import partitions, candidates, refinements, blocks, falling

for k in (7, 8, 9):
    K = candidates(k)
    index = {q: n for n, q in enumerate(K)}
    rows = {}
    for q in K:
        for p, mu in refinements(q):
            rows.setdefault(p, np.zeros(len(K)))[index[q]] = mu
    A, BS, BZ = {}, {}, {}
    for p, m in rows.items():
        r = blocks(p)
        for D in (A, BS, BZ):
            D.setdefault(r, np.zeros((len(K), len(K))))
        o = np.outer(m, m)
        cnt = [p.count(a) for a in range(r)]
        A[r] += o
        BS[r] += sum(1 for a in p if cnt[a] == 1) * o
        BZ[r] += sum(p[a] == p[(a + 2) % k] for a in range(k)) * o
    out = []
    for N in (k, k + 1, k + 3, 2 * k, 5 * k):
        w = {r: falling(N, k) / falling(N, r) for r in A}
        AN = sum(w[r] * A[r] for r in A)
        Q = k * (k - 4) * AN + 2 * sum(w[r] * BZ[r] for r in A) - (2 * N - k - 2) * sum(w[r] * BS[r] for r in A)
        ev, U = np.linalg.eigh(AN)
        T = U / np.sqrt(ev)
        out.append("N=%d: %.4f" % (N, np.linalg.eigvalsh(T.T @ Q @ T).min()))
    print("k =", k, " smallest eigenvalue of the form:", ", ".join(out))

for k in (7, 9, 11):
    r, words, bad = (k - 1) // 2, 0, 0
    for w in partitions(k):
        if any(w[a] == w[(a + 1) % k] for a in range(k)):
            continue
        words += 1
        cnt = [w.count(a) for a in range(max(w) + 1)]
        S = sum(1 for a in w if cnt[a] == 1)
        Z = sum(w[a] == w[(a + h) % k] for a in range(k) for h in range(2, r))
        bad += 2 * S + Z < 2
    print("parity lemma, k =", k, ": patterns", words, " violations", bad)

for k in (6, 8, 10, 12):
    r, words, count = k // 2, 0, {}
    for w in partitions(k):
        if any(w[a] == w[(a + 1) % k] for a in range(k)):
            continue
        words += 1
        cnt = [w.count(a) for a in range(max(w) + 1)]
        S = sum(1 for a in w if cnt[a] == 1)
        Z = sum(w[a] == w[(a + h) % k] for a in range(k) for h in range(2, r))
        if S + Z < 3:
            count.setdefault(S + Z, []).append(w)
    print("antipodal lemma, k =", k, ": patterns", words, " with sum 0:", count.get(0, []),
          " with sum 1:", len(count.get(1, [])), " with sum 2:", len(count.get(2, [])))
