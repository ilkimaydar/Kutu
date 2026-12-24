"""Proposition 12 (d): C <= rho R for all u, m, c and all shares a_k with K_q <= c; random settings and the corner cases."""
import numpy as np
g = np.random.default_rng(5); bad = 0; worst = 0; N = 40000
for _ in range(N):
    c = int(g.integers(1, 40)); k = int(g.integers(1, c + 1)); m = int(g.integers(1, 200)); u = float(np.exp(g.uniform(np.log(1e-5), 0))); a = u * g.random(k) ** g.uniform(0, 3); a[0] = max(a[0], 0); s = a.sum()
    if s < u: a = np.minimum(a * u / max(s, 1e-300), u); a[0] = min(u, a[0] + max(0, u - a.sum()))            # every undecided box reads at least one value
    rho = a.sum() / u
    if rho < 1 - 1e-12: continue
    R = (1 - (1 - u) ** m) / m; C = (1 - (1 - a) ** (c * m)).sum() / (c * m); worst = max(worst, C / (rho * R)); bad += C > rho * R * (1 + 1e-12)
print(f"{N} settings, violations {bad}, largest C / (rho R) {worst:.6f}")
