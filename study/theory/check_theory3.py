"""Numerical test of Proposition 10: least number of bits per box for a given number of open cases, and its growth with the number of boxes."""
import numpy as np
g = np.random.default_rng(10); worst = [0.0] * 4; tests = 0
def least(N, m, U):
    """least bits per box (real, >= 0) with m * sum N 2^-b <= U, by bisection on the price; N: blocks x bounds"""
    lo, hi = 1e-300, N.max()
    for _ in range(400):
        t = np.sqrt(lo * hi); b = np.maximum(0, np.log2(np.maximum(N, 1e-300) / t)); u = m * (N * 2.0 ** -b).sum(); lo, hi = (t, hi) if u <= U else (lo, t)
    b = np.maximum(0, np.log2(np.maximum(N, 1e-300) / lo)); return b.sum() / len(N), b
for _ in range(400):
    B, K, m, delta = int(g.integers(3, 60)), int(g.integers(2, 12)), 512, float(g.uniform(1.5, 12)); N = np.exp(g.normal(-4, 1.5, (B, K))) * (g.random((B, K)) < g.uniform(.2, 1)); N[0, 0] = max(N[0, 0], 1e-3); cut = N > 0; Kb = cut.sum() / B; G = np.exp(np.log(N[cut]).mean()); Am = N[cut].mean()
    U = m * cut.sum() * N[cut].min() * float(g.uniform(.05, .9)); S, b = least(N, m, U); f = Kb * np.log2(m * B * Kb * G / U); worst[0] = max(worst[0], abs(S - f) / max(1, f)); assert (b[cut] > 0).all()
    t = int(g.integers(2, 9)); N2 = np.repeat(N, t, 0) * t ** (-1 / delta)                                                      # t blocks for one, frames smaller by t^(-1/delta), same cut sides
    S2, b2 = least(N2, m, U)
    if (b2[N2 > 0] > 0).all(): worst[1] = max(worst[1], abs((S2 - S) - Kb * (1 - 1 / delta) * np.log2(t)) / max(1, S2))
    eq = lambda Q: K * np.log2(m * Q.sum() / U); worst[2] = max(worst[2], abs(eq(N2) - eq(N) - K * (1 - 1 / delta) * np.log2(t)) / max(1, eq(N2)))
    worst[3] = max(worst[3], abs((eq(N) - S) - ((K - Kb) * np.log2(m * B * Kb * Am / U) + Kb * np.log2(Am / G))) / max(1, eq(N))); tests += 1
print("instances", tests, "largest relative error: (a) %.2e  (b) ours %.2e  equal %.2e  (c) %.2e" % tuple(worst)); print("RESULT:", "PASS" if max(worst) < 1e-6 else "FAIL")
