# Reversals f_x of r consecutive legs, among n >= r+2 legs: check of the
# words used in the paper, whose product only moves legs inside m <= r-1
# consecutive legs, search for the shortest such words at small r, also
# with more legs, and check of the restricted products used in Theorem 4.5.
from collections import deque
from itertools import product as tuples

def reversal(n, x, r):
    p = list(range(n))
    p[x:x + r] = p[x:x + r][::-1]
    return tuple(p)

def compose(p, q):
    """First q, then p."""
    return tuple(p[i] for i in q)

def product(r, word):
    """Permutation of the r+2 legs given by a word in 1, 2, 3."""
    n = r + 2
    p = tuple(range(n))
    for x in reversed(word):
        p = compose(reversal(n, x - 1, r), p)
    return p

def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen and p[i] != i:
            c, j = [], i
            while j not in seen:
                seen.add(j)
                c.append(j + 1)
                j = p[j]
            out.append(tuple(c))
    return out

def span(p):
    moved = [i for i in range(len(p)) if p[i] != i]
    return max(moved) - min(moved) + 1

def search(r, n):
    """Shortest word in the reversals of r consecutive legs, among n legs,
    whose product is not trivial, and moves legs inside r-1 consecutive legs."""
    gens = [reversal(n, x, r) for x in range(n - r + 1)]
    e = tuple(range(n))
    word = {e: ()}
    queue = deque([e])
    while queue:
        p = queue.popleft()
        if p != e and span(p) <= r - 1:
            return p, word[p], len(word)
        for x, g in enumerate(gens):
            q = compose(g, p)
            if q not in word:
                word[q] = (x + 1,) + word[p]
                queue.append(q)
    return None, None, len(word)

def restricted(r, word, N):
    """Product of the maps F_x D_x on the basis vectors of r+2 legs, with D_x
    killing the vectors having 2 equal indices on the r legs of f_x. Returns
    the numbers of basis vectors: all, with distinct indices, not killed,
    and the number of disagreements with the full product on the latter."""
    n = r + 2
    full = tuple(range(n))
    for x in reversed(word):
        full = compose(full, reversal(n, x - 1, r))
    alive = wrong = distinct = 0
    for i in tuples(range(N), repeat=n):
        j = i
        for x in reversed(word):
            if len(set(j[x - 1:x - 1 + r])) < r:
                j = None
                break
            g = reversal(n, x - 1, r)
            j = tuple(j[g[y]] for y in range(n))
        distinct += len(set(i)) == n
        if j is not None:
            alive += 1
            wrong += j != tuple(i[full[y]] for y in range(n))
        elif len(set(i)) == n:
            wrong += 1
    return N ** n, distinct, alive, wrong

if __name__ == "__main__":
    print("words of the paper:")
    p = product(4, (2, 1, 2, 1, 3, 2, 3, 1))
    print("r = 4, word 21213231:", cycles(p), "legs:", span(p))
    p = product(5, (3, 1, 3, 2, 1))
    print("r = 5, word 31321:", cycles(p), "legs:", span(p))
    ok = True
    for r in range(6, 201):
        p = product(r, (1, 3, 2, 1, 2, 1))
        ok &= sorted(cycles(p)[0]) == [r - 2, r, r + 2] and len(cycles(p)) == 1
        q = product(r, (3, 2, 1, 2))
        ok &= sorted(cycles(q)[0]) == [1, 3, r + 2] and len(cycles(q)) == 1
    print("6 <= r <= 200, word 132121 is a 3-cycle on the legs r-2, r, r+2:", ok)
    print("shortest words, with n legs:")
    for r in range(3, 8):
        for n in range(r + 2, r + 6):
            p, w, size = search(r, n)
            if p is None:
                print("r =", r, "n =", n, ": group of order", size, ", no such permutation")
            else:
                print("r =", r, "n =", n, ": word", "".join(map(str, w)), "of length", len(w), "gives", cycles(p))
    print("restricted products (all, distinct, not killed, disagreements):")
    for r, w, N in ((4, (2, 1, 2, 1, 3, 2, 3, 1), 7), (4, (2, 1, 2, 1, 3, 2, 3, 1), 8),
                    (5, (3, 1, 3, 2, 1), 7), (5, (3, 1, 3, 2, 1), 8)):
        print("r =", r, "N =", N, ":", restricted(r, w, N))
