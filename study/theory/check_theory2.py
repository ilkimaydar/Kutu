"""Second set of brute-force checks: Theorem 3 for non-uniform densities, Corollary 5, Proposition 7, the two-box coverage instance, Specht values."""
import math, itertools
import numpy as np
rng = np.random.default_rng(77); ok = True
def say(n, c, b, x=""):
    global ok; ok &= b == 0; print(f"{n:72s} cases {c:7d} violations {b:3d} {x}", flush=True)
# T3, any density: piecewise constant density on a grid, random prefix codes by random binary splits of boxes
bad = 0; low = 9.9
for t in range(3000):
    K = int(rng.integers(1, 4)); G = {1: 32, 2: 12, 3: 8}[K]; f = rng.dirichlet(np.full(G ** K, 10 ** rng.uniform(-1.5, 1))).reshape((G,) * K); w = np.exp(rng.normal(0, 1, K)); lam = np.exp(rng.normal(0, 1, K)); vol = np.prod(w / G); p = f[f > 0]; h = -(p * np.log2(p / vol)).sum()
    cells = [(tuple((0, G) for _ in range(K)), 0)]
    for _ in range(int(rng.integers(0, 25))):
        i = int(rng.integers(len(cells))); box, L = cells[i]; ks = [k for k in range(K) if box[k][1] - box[k][0] > 1]
        if not ks: continue
        k = ks[int(rng.integers(len(ks)))]; c = int(rng.integers(box[k][0] + 1, box[k][1])); cells.pop(i); a = list(box); b = list(box); a[k] = (box[k][0], c); b[k] = (c, box[k][1]); cells += [(tuple(a), L + 1), (tuple(b), L + 1)]
    U = S = 0.0
    for box, L in cells:
        sub = f[tuple(slice(a, b) for a, b in box)]; m = sub.sum()
        if m <= 0: continue
        r = [(np.flatnonzero(sub.sum(tuple(q for q in range(K) if q != k)) > 0)) for k in range(K)]; U += m * sum(lam[k] * w[k] / G * (r[k].max() - r[k].min() + 1) for k in range(K)); S += m * L
    lb = K * np.exp(np.log(lam).mean()) * 2 ** ((h - S) / K); bad += U < lb * (1 - 1e-9); low = min(low, U / lb)
say("T3 non-uniform densities, prefix codes", 3000, bad, f"lowest ratio {low:.3f}")
# C5: pair code against the bound, uniform corners and uniform extents
bad = 0; mx = 0
for t in range(4000):
    W, V = 1.0, 10 ** rng.uniform(-3, 0); b = int(rng.integers(2, 12)); de = W / 2 ** b
    if V < 4 * de: continue
    S = b + math.ceil(math.log2(math.ceil(V / de) + 2)); U = 2 * de; lb = 2 * math.sqrt(W * V) * 2 ** (-S / 2); bad += U < lb * (1 - 1e-12) or S > math.log2(W / de) + math.log2(V / de + 3) + 1 + 1e-12; mx = max(mx, U / lb)
say("C5 pair code above the bound and inside its bit limit (V >= 4 cells)", 4000, bad, f"largest ratio to the bound {mx:.3f}")
# P7: convexity along random lines, integer optimum above the relaxed optimum
from scipy.optimize import minimize
bad = 0; bad2 = 0; gaps = []
for t in range(400):
    K = int(rng.integers(2, 5)); T = [(sorted(rng.choice(K, int(rng.integers(1, K + 1)), replace=False)), rng.random()) for _ in range(int(rng.integers(1, 5)))]; c = np.exp(rng.normal(-1, 1, K)); a = rng.random(K); d = rng.random(K)
    def F(b): return sum(p * sum(c[k] * 2 ** -b[k] * np.prod([a[i] + d[i] * 2 ** -b[i] for i in tau if i != k]) for k in tau) for tau, p in T)
    x, y = rng.uniform(0, 6, K), rng.uniform(0, 6, K); m = rng.random(); bad += F(m * x + (1 - m) * y) > m * F(x) + (1 - m) * F(y) + 1e-12
    if t < 120:
        S = int(rng.integers(1, 9)); best = min(F(np.array(b, float)) for b in itertools.product(range(S + 1), repeat=K) if sum(b) == S)
        r = min((minimize(F, z, bounds=[(0, None)] * K, constraints=[dict(type="eq", fun=lambda b: b.sum() - S)], method="SLSQP", options=dict(maxiter=300, ftol=1e-12)) for z in (np.full(K, S / K), rng.dirichlet(np.ones(K)) * S)), key=lambda r: r.fun); bad2 += best < r.fun * (1 - 1e-6); gaps.append(best / r.fun)
say("P7 convex along random segments", 400, bad); say("P7 best whole-number allocation >= relaxed optimum", 120, bad2, f"median ratio {np.median(gaps):.4f}, largest {max(gaps):.4f}")
# remark 3 of section 1: two boxes, coverage
bad = 0
for t in range(300):
    K, E = int(rng.integers(2, 6)), int(rng.integers(1, 9)); M = rng.random((E, K)) < 0.45
    for b in itertools.product((0, 1, 2), repeat=K):
        R = 0
        for e in range(E):
            for x in (1.0, 0.0): cell = lambda v, q: min(2 ** q - 1, math.floor(v * 2 ** q)); R += not any(M[e, k] and cell(x, b[k]) > cell(0.25, b[k]) for k in range(K))
        bad += R != E + sum(not any(M[e, k] and b[k] >= 1 for k in range(K)) for e in range(E))
say("S1 remark 3: two boxes, R = |E| + uncovered elements", 300, bad)
s = lambda h: (h - 1) * h ** (1 / (h - 1)) / (math.e * math.log(h)); print("Specht s(2), s(4), s(16):", round(s(2), 4), round(s(4), 4), round(s(16), 4)); print("RESULT:", "PASS" if ok else "FAIL")
