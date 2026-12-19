"""Plain FFD with exhaustive pattern repetition (no LP). Metrics are computed inside numba (n up to ~5000 types)."""
import numpy as np, numba as nb

@nb.njit(cache=True)
def ffd_metrics(L, l, d):
    """l sorted non-increasing (distinct). Returns bars, loss, leftover, npatterns, ok."""
    n = l.shape[0]
    S = l[n - 1]
    r = d.copy()
    bars = 0; loss = 0; left = 0; npat = 0
    first = 0
    while True:
        while first < n and r[first] == 0:
            first += 1
        if first == n:
            break
        cap = L
        a = np.zeros(n, np.int64)
        f = 1 << 60
        for i in range(first, n):
            if r[i] > 0 and cap >= l[i]:
                k = min(cap // l[i], r[i]); a[i] = k; cap -= k * l[i]
                q = r[i] // k
                if q < f: f = q
        for i in range(first, n):
            if a[i] > 0:
                r[i] -= f * a[i]
        bars += f; npat += 1
        if cap < S: loss += f * cap
        else: left += f * cap
    return bars, loss, left, npat, True
