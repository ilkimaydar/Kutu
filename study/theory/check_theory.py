"""Brute-force checks of the statements of DESIGN.md. Every check prints the number of cases and of violations."""
import itertools, math, sys
import numpy as np
rng = np.random.default_rng(2026); out = []
def say(name, cases, bad, note=""): out.append((name, cases, bad)); print(f"{name:66s} cases {cases:9d}  violations {bad:4d}  {note}", flush=True)
def specht(h): return 1.0 if h == 1 else (h - 1) * h ** (1 / (h - 1)) / (math.e * math.log(h))

# ---------------------------------------------------------------- T1: any workload, separate codes: supermodular
def table(x, t, ge, B):
    """for b = 0..B: rejected?, open? of test 'x >= t' (ge) or 'x <= t' for a box value x and a query value t, frame [0,1)"""
    rej, op = [], []
    for b in range(B + 1):
        kx, kt = math.floor(x * 2 ** b), math.floor(t * 2 ** b); rej.append(kx < kt if ge else kx > kt); op.append(kx == kt)
    return rej, op
bad_mono = bad_super = bad_sand = cases = 0; coord_convex_fail = 0; greedy_bad = 0; worst = 1.0; g_cases = 0; one_step_worst = 1.0
for trial in range(400):
    K, B = int(rng.integers(2, 5)), 3; nb, nq = int(rng.integers(1, 6)), int(rng.integers(1, 6)); X = np.round(rng.random((nb, K)) * 64) / 64 * 0.999; T = np.round(rng.random((nq, K)) * 64) / 64 * 0.999; ge = rng.random((nq, K)) < 0.5; use = rng.random((nq, K)) < 0.7
    tab = [[[table(X[o, k], T[q, k], ge[q, k], B) if use[q, k] else None for k in range(K)] for o in range(nb)] for q in range(nq)]
    R, U, O = {}, {}, {}
    for b in itertools.product(range(B + 1), repeat=K):
        r = u = op = 0
        for q in range(nq):
            for o in range(nb):
                rj = [use[q, k] and tab[q][o][k][0][b[k]] for k in range(K)]; oo = [use[q, k] and tab[q][o][k][1][b[k]] for k in range(K)]
                if not any(rj): r += 1; u += sum(oo); op += any(oo)
        R[b], U[b], O[b] = r, u, op
    kap = max(1, int(use.sum(1).max()))
    for b in R:
        cases += 1; bad_sand += not (O[b] <= U[b] <= kap * O[b])
        for i in range(K):
            bi = tuple(b[z] + (z == i) for z in range(K))
            if bi not in R: continue
            bad_mono += R[bi] > R[b] or U[bi] > U[b]
            for j in range(i + 1, K):
                bj = tuple(b[z] + (z == j) for z in range(K)); bij = tuple(b[z] + (z == i) + (z == j) for z in range(K))
                if bj in R and bij in R:
                    for F in (R, U): bad_super += F[bij] - F[bi] - F[bj] + F[b] < 0
            bii = tuple(b[z] + 2 * (z == i) for z in range(K))
            if bii in R: coord_convex_fail += (R[b] - R[bi]) < (R[bi] - R[bii])
    # greedy with steps of any length (best saving per bit) against the best allocation, saving of U
    for S in range(1, K * B + 1, 2):
        best = max(U[(0,) * K] - U[b] for b in U if sum(b) <= S)
        if best == 0: continue
        b = (0,) * K; single = 0
        for k in range(K): single = max(single, U[(0,) * K] - U[tuple(min(S, B) * (z == k) for z in range(K))])
        while True:
            c = [((U[b] - U[n]) / L, n) for k in range(K) for L in range(1, B - b[k] + 1) if sum(b) + L <= S for n in [tuple(b[z] + L * (z == k) for z in range(K))]]
            if not c or max(c)[0] <= 0: break
            b = max(c)[1]
        s = max(U[(0,) * K] - U[b], single) / best; worst = min(worst, s); g_cases += 1; greedy_bad += s < 1 - 1 / math.e - 1e-12
        b = (0,) * K
        for _ in range(S):
            c = [(U[b] - U[n], n) for k in range(K) if b[k] < B for n in [tuple(b[z] + (z == k) for z in range(K))]]
            if c: b = max(c)[1]
        one_step_worst = min(one_step_worst, (U[(0,) * K] - U[b]) / best)
say("T1 open counted with multiplicity: O <= U <= kappa O", cases, bad_sand); say("T1 R and U fall when a bound gets a bit", cases, bad_mono); say("T1 R and U supermodular", cases, bad_super)
print(f"   (one coordinate alone may gain more from the second bit than from the first: {coord_convex_fail} times, so the lattice form is needed)")
say("T1 greedy with jumps reaches 1 - 1/e of the best saving", g_cases, greedy_bad, f"worst ratio seen {worst:.3f}; one bit at a time: {one_step_worst:.3f}")
# hardness: maximum coverage as a bit allocation
bad = 0
for trial in range(300):
    K, E = int(rng.integers(2, 7)), int(rng.integers(1, 12)); M = rng.random((E, K)) < 0.4
    for sel in itertools.product((0, 1), repeat=K):
        # one box, value 0.9 in every bound; query e asks x_k <= 0.1 for all sets k that contain e
        notrej = sum(not any(M[e, k] and math.floor(0.9 * 2 ** sel[k]) > math.floor(0.1 * 2 ** sel[k]) for k in range(K)) for e in range(E)); unc = sum(not any(M[e, k] and sel[k] for k in range(K)) for e in range(E)); bad += notrej != unc
say("T1b coverage instance: boxes not rejected = elements not covered", 300, bad)

# ---------------------------------------------------------------- T2: separable model: greedy and price rule are optimal
def alloc_greedy(N, S):
    b = [0] * len(N)
    for _ in range(S): k = max(range(len(N)), key=lambda i: N[i] * 2.0 ** -b[i]); b[k] += 1
    return b
cost = lambda N, b: sum(n * 2.0 ** -x for n, x in zip(N, b)); bad = bad2 = n2 = 0
for trial in range(600):
    K, S = int(rng.integers(1, 5)), int(rng.integers(0, 9)); N = list(np.exp(rng.normal(0, 2, K))); best = min(cost(N, b) for b in itertools.product(range(S + 1), repeat=K) if sum(b) == S); bad += cost(N, alloc_greedy(N, S)) > best * (1 + 1e-12)
    th = float(np.exp(rng.normal(-2, 1.5))); b = [max(0, math.ceil(math.log2(n / (2 * th)))) for n in N]; s = sum(b)
    if s <= 10: n2 += 1; bad2 += cost(N, b) > min(cost(N, c) for c in itertools.product(range(s + 1), repeat=K) if sum(c) == s) * (1 + 1e-12)
say("T2 greedy = best whole-number allocation", 600, bad); say("T2 price rule = best allocation for the bits it uses", n2, bad2)
def real_opt(N, S):
    """best allocation with real bits >= 0 (water filling), value"""
    N = sorted(N, reverse=True)
    for a in range(len(N), 0, -1):
        th = math.exp((sum(math.log(x) for x in N[:a]) - S * math.log(2)) / a)
        if N[a - 1] >= th * (1 - 1e-12): return a * th + sum(N[a:])
    return sum(N)
bad = 0; w = 1.0
for trial in range(20000):
    K, S = int(rng.integers(1, 13)), int(rng.integers(0, 60)); N = list(np.exp(rng.normal(0, rng.uniform(0, 3), K))); r = cost(N, alloc_greedy(N, S)) / real_opt(N, S); w = max(w, r); bad += r > specht(2) * (1 + 1e-9) or r < 1 - 1e-9
say("T2 whole bits lose at most Specht(2) = 1.0615 against real bits", 20000, bad, f"largest loss seen {w:.4f}")

# ---------------------------------------------------------------- T3: no code with S bits does better
bad = 0; low = 9.9; tries = 0
for trial in range(60):                                                       # arbitrary partitions of a square, improved by local search
    N = np.exp(rng.normal(0, 1, 2)); S = int(rng.integers(1, 4)); G = 8; lab = rng.integers(0, 2 ** S, (G, G))
    if trial % 2 == 0:                                                        # start from a good product partition
        b = alloc_greedy(list(N), S); lab = (np.arange(G)[:, None] >> (3 - min(3, b[0]))) * 2 ** b[1] + (np.arange(G)[None, :] >> (3 - min(3, b[1]))); lab = lab % 2 ** S
    def val(lb):
        v = 0.0
        for c in range(2 ** S):
            i, j = np.nonzero(lb == c)
            if len(i): v += len(i) / G ** 2 * (N[0] * (i.max() - i.min() + 1) / G + N[1] * (j.max() - j.min() + 1) / G)
        return v
    cur = val(lab); Te = 0.05
    for it in range(1500):
        i, j = rng.integers(0, G, 2); old = lab[i, j]; lab[i, j] = rng.integers(0, 2 ** S); nw = val(lab); tries += 1
        if nw <= cur or rng.random() < math.exp((cur - nw) / Te): cur = nw
        else: lab[i, j] = old
        Te *= 0.996
        bad += cur < real_opt(list(N), S) - 1e-9
    low = min(low, cur / real_opt(list(N), S))
say("T3 any partition into 2^S cells >= bound (K = 2, local search)", tries, bad, f"best ratio to the bound found {low:.4f}")
bad = 0; low = 9.9
for trial in range(4000):                                                     # random binary splits: prefix codes of unequal length, K up to 5
    K = int(rng.integers(1, 6)); N = np.exp(rng.normal(0, 1, K)); cells = [(np.ones(K), 0)]
    for _ in range(int(rng.integers(0, 40))):
        p = np.array([np.prod(c[0]) for c in cells]); i = rng.choice(len(cells), p=p / p.sum()); s, L = cells.pop(i); k = int(np.argmax(N * s)) if rng.random() < 0.7 else int(rng.integers(K)); u = 0.5 if rng.random() < 0.5 else rng.uniform(0.05, 0.95)
        a, c = s.copy(), s.copy(); a[k] *= u; c[k] *= 1 - u; cells += [(a, L + 1), (c, L + 1)]
    p = np.array([np.prod(c[0]) for c in cells]); S = sum(p[i] * cells[i][1] for i in range(len(cells))); U = sum(p[i] * (N * cells[i][0]).sum() for i in range(len(cells))); lb = real_opt(list(N), S); lb2 = K * np.exp(np.log(N).mean()) * 2 ** (-S / K)
    bad += U < lb * (1 - 1e-9) or lb < lb2 * (1 - 1e-9); low = min(low, U / lb)
say("T3 variable-length codes >= bound at their mean length", 4000, bad, f"lowest ratio {low:.4f}")

# ---------------------------------------------------------------- T4: price of equal bits and of a wrong workload = AM / GM
bad = 0; bad2 = 0
for trial in range(5000):
    K = int(rng.integers(2, 13)); N = np.exp(rng.normal(0, 1.5, K)); Nb = N * np.exp(rng.normal(0, 1, K)); S = 400.0; b = np.log2(Nb) - np.log2(Nb).mean() + S / K; r = N / Nb
    U = (N * 2.0 ** -b).sum(); opt = K * np.exp(np.log(N).mean()) * 2 ** (-S / K); bad += abs(U / opt - r.mean() / np.exp(np.log(r).mean())) > 1e-9
    rho = 2.0; r = rho ** rng.uniform(-1, 1, K) if trial % 2 else rho ** rng.choice([-1.0, 1.0], K); bad2 += r.mean() / np.exp(np.log(r).mean()) > specht(rho ** 2) * (1 + 1e-12)
say("T4 open boxes / optimum = AM(r) / GM(r), r = true / assumed weight", 5000, bad); say("T4 weights wrong by at most 2 either way cost at most Specht(4) = %.4f" % specht(4), 5000, bad2)

# ---------------------------------------------------------------- T5: the second corner
bad = 0; cases = 0; bad_iv = 0
for trial in range(4000):
    W, V, Em = np.exp(rng.normal(0, 1)), np.exp(rng.normal(-2, 2)), np.exp(rng.normal(-2, 2)); n = int(rng.integers(2, 60)); l = rng.random(n) * W; e = Em + rng.random(n) * V; h = l + e; b = int(rng.integers(0, 10)); a = l.min(); de = (l.max() - a) * (1 + 1e-9) / 2 ** b
    kl, kh = np.floor((l - a) / de), np.floor((h - a) / de); D = kh - kl; c = int(D.max() - D.min()).bit_length(); cases += 1; bad += c > math.ceil(math.log2(math.ceil((e.max() - e.min()) / de) + 2) + 1e-12)
    s = int(rng.integers(0, 6)); g = ((D - D.min()).astype(int) >> s) << s; lo, hi = kl + D.min() + g, kl + D.min() + g + 2 ** s - 1; bad_iv += int(((kh < lo) | (kh > hi)).sum())
say("T5 bits of the second corner <= ceil(log2(ceil(V/delta) + 2))", cases, bad); say("T5 its cell lies in the interval that the search uses", cases, bad_iv)
print("RESULT:", "PASS" if not any(b for _, _, b in out) else "FAIL")
