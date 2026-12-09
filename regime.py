# Even levels k = 2r: evaluation of the inequality of Theorem 4.5,
#   L sqrt(eps) + sqrt(1 - kappa) < delta,
# with (L, m) = (8, 3), (5, 4), (6, 5) at r = 4, r = 5, r >= 6. Here
#   eps   = (k(k-4) + 2k/(N-5))/(2(2N-k-2)) + sum_{h=2}^{r-1} k/(2(N-2h-1))
#   kappa = N(N-1)...(N-r-1)/N^(r+2)
#   delta = sqrt(1 - (4m-2)/N - 4m^2/(N(N-2m+1)))
# The left term decreases with N, and delta increases with N.
# Computations with 40 digits.
from decimal import Decimal as D, getcontext
getcontext().prec = 40

def word(r):
    return (8, 3) if r == 4 else (5, 4) if r == 5 else (6, 5)

def terms(k, N):
    r = k // 2
    L, m = word(r)
    k, N = D(k), D(N)
    eps = ((k * (k - 4) + 2 * k / (N - 5)) / (2 * N - k - 2) + sum(k / (N - 2 * h - 1) for h in range(2, r))) / 2
    kappa = D(1)
    for j in range(r + 2):
        kappa *= (N - j) / N
    left = L * eps.sqrt() + (1 - kappa).sqrt()
    delta = (1 - D(4 * m - 2) / N - D(4 * m * m) / (N * (N - 2 * m + 1))).sqrt()
    return eps, kappa, left, delta

def holds(k, N):
    t = terms(k, N)
    return t[2] < t[3]

def threshold(k):
    lo, hi = 2 * k, 4 * k
    while not holds(k, hi):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if holds(k, mid):
            hi = mid
        else:
            lo = mid
    return hi

if __name__ == "__main__":
    for k in (8, 10, 12, 14, 16, 20, 30, 50, 100, 200, 400):
        N = threshold(k)
        print("k = %3d: the inequality holds from N = %d on, which is %.2f k^2" % (k, N, N / k ** 2))
    for k, N in ((8, 1301), (8, 1302), (10, 1040), (10, 1041), (12, 3168)):
        print("k = %2d, N = %d: eps = %.7f, 1 - kappa = %.7f, left = %.7f, delta = %.7f"
              % ((k, N) + tuple(x if i != 1 else 1 - x for i, x in enumerate(terms(k, N)))))
    for C in (21, 22):
        bad = [k for k in range(8, 3001, 2) if not holds(k, C * k * k)]
        print("even k from 8 to 3000, N = %d k^2: %d failures" % (C, len(bad)), bad[:3])
    # uniform bounds at N >= C k^2, k >= 14 (L = 6, m = 5):
    # eps <= 1/(2C), 1 - kappa <= (k+2)(k+4)/(8 C k^2) <= 9/(49 C)
    C = D(22)
    left = 6 / (2 * C).sqrt() + (D(9) / (49 * C)).sqrt()
    N = C * 196
    delta = (1 - 18 / N - 100 / (N * (N - 9))).sqrt()
    print("uniform bounds at C = 22: left <= %.6f, delta >= %.6f" % (left, delta))
    # limiting constant: 6/sqrt(2C) + sqrt(1 - exp(-1/(8C))) = 1
    lo, hi = D(20), D(22)
    for _ in range(100):
        mid = (lo + hi) / 2
        if 6 / (2 * mid).sqrt() + (1 - (-1 / (8 * mid)).exp()).sqrt() < 1:
            hi = mid
        else:
            lo = mid
    print("limiting constant: %.6f" % hi)
