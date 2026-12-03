import numpy as np
from scipy.spatial import cKDTree
from null_check import null_check

rng = np.random.default_rng(7)
N = 4000
xy = rng.random((N, 2))
segs = []
for _ in range(5):
    a, b = rng.random(2), rng.random(2)
    t = np.linspace(0, 1, 300)[:, None]
    segs.append(a + (b - a) * t)
d = cKDTree(np.vstack(segs)).query(xy)[0]
p = 0.02 + 0.30 * np.exp(-d / 0.04)
u = rng.random(N)
lab = np.zeros(N, dtype=int)
lab[u < p] = 1
lab[(u >= p) & (u < 2 * p)] = 2

res = null_check(xy, lab, 1, 2, d, n_perm=499)
for k, v in res.items():
    print(k, v)
