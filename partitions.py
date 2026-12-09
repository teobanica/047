# Set partitions as restricted growth words, with the tools used by the other scripts.
from math import factorial
from itertools import product

def partitions(k):
    """All partitions of {0,...,k-1}, as restricted growth tuples."""
    out = []
    def rec(w, m):
        if len(w) == k:
            out.append(tuple(w))
            return
        for a in range(m + 1):
            w.append(a)
            rec(w, max(m, a + 1))
            w.pop()
    rec([], 0)
    return out

def canon(w):
    """Restricted growth form of an arbitrary word."""
    d = {}
    return tuple(d.setdefault(a, len(d)) for a in w)

def blocks(w):
    return max(w) + 1

def sizes(w):
    s = [0] * blocks(w)
    for a in w:
        s[a] += 1
    return tuple(sorted(s, reverse=True))

def rotate(w):
    """Rotation of the legs by 1 position."""
    return canon(w[1:] + w[:1])

def candidate(w):
    """No singleton block, and no 2 cyclic neighbors in the same block."""
    k = len(w)
    if any(w[a] == w[(a + 1) % k] for a in range(k)):
        return False
    return min(sizes(w)) >= 2

def candidates(k):
    return [w for w in partitions(k) if candidate(w)]

def orbits(ws):
    """Orbits of a rotation invariant list of partitions."""
    seen, out = set(), []
    for w in ws:
        if w in seen:
            continue
        o, x = [], w
        while x not in seen:
            seen.add(x)
            o.append(x)
            x = rotate(x)
        out.append(o)
    return out

def block_partitions(n):
    return partitions(n)

def refinements(q):
    """All p <= q, each with the Moebius value mu(p,q)."""
    k, nb = len(q), blocks(q)
    pos = [[a for a in range(k) if q[a] == b] for b in range(nb)]
    choices = [partitions(len(P)) for P in pos]
    out = []
    for ch in product(*choices):
        w, mu, shift = [0] * k, 1, 0
        for P, c in zip(pos, ch):
            h = blocks(c)
            mu *= (-1) ** (h - 1) * factorial(h - 1)
            for a, x in zip(P, c):
                w[a] = shift + x
            shift += h
        out.append((canon(w), mu))
    return out

def falling(N, r):
    x = 1
    for a in range(r):
        x *= N - a
    return x
