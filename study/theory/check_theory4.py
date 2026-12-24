"""Proposition 12: expected pages for rows and columns under random placement, formula against simulation; the two limits."""
import numpy as np
g = np.random.default_rng(12); worst = 0
def rows(n, m, u): return n / m * (1 - (1 - u) ** m)
def cols(n, m, c, a): return n / (c * m) * sum(1 - (1 - x) ** (c * m) for x in a)
for case in range(60):
    m, c = int(g.integers(4, 60)), int(g.integers(2, 13)); n = m * c * int(g.integers(20, 60)); K = int(g.integers(1, c + 1)); u = float(10 ** g.uniform(-3.5, -.3)); share = g.uniform(.2, 1, K); r, q = [], []; T = 400
    for _ in range(T):
        und = g.random(n) < u; r.append(np.count_nonzero(und.reshape(-1, m).any(1))); q.append(0)
        for k in range(K): q[-1] += np.count_nonzero((und & (g.random(n) < share[k])).reshape(-1, c * m).any(1))
    a = u * share; e = (rows(n, m, u), cols(n, m, c, a)); z = max([abs(np.mean(v) - x) / max(np.std(v) / np.sqrt(T), 1e-9) for v, x in ((r, e[0]), (q, e[1])) if np.std(v) > 0]) if max(np.std(r), np.std(q)) > 0 else 0.0; assert all(np.std(v) > 0 or abs(np.mean(v) - x) < 1e-2 for v, x in ((r, e[0]), (q, e[1]))); worst = max(worst, z)
print(f"60 cases, 400 draws each: largest deviation {worst:.2f} standard errors, 120 comparisons"); assert worst < 5
u = 1e-9; a = np.array([.9, .5, .3]) * u; print("limit u -> 0: C/R", round(cols(1e6, 100, 12, a) / rows(1e6, 100, u), 6), "rho", 1.7); assert abs(cols(1e6, 100, 12, a) / rows(1e6, 100, u) - 1.7) < 1e-4
print("limit m -> infinity: C/R", round(cols(1e9, 1e5, 12, [.01, .02, .005]) / rows(1e9, 1e5, .02), 6), "K_q / c", 3 / 12); assert abs(cols(1e9, 1e5, 12, [.01, .02, .005]) / rows(1e9, 1e5, .02) - .25) < 1e-6
print("PASS")
