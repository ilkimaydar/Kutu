"""python -m kutu.selftest: builds the index library (once, up to a minute), then compares every answer with a plain loop over all boxes."""
import sys

import numpy as np

from . import Index, __version__, gulls
from .index import RULES, library


def truth(low, high, q, relation):
    """row numbers by the definition, in double precision"""
    ok = np.ones(len(low), bool)
    for j, (a, b) in q.items():
        l, h = low[:, j].astype(float), high[:, j].astype(float)
        if a is not None:
            ok &= {"intersects": h >= a, "inside": l >= a, "contains": l <= a, "equals": l == a}[relation]
        if b is not None:
            ok &= {"intersects": l <= b, "inside": h <= b, "contains": h >= b, "equals": h == b}[relation]
    return np.flatnonzero(ok)


def sample(n, d, seed):
    """boxes with clusters, a dimension of whole numbers, a dimension of points, copies"""
    g = np.random.default_rng(seed)
    low = (g.random((n, d)) ** 2).astype(np.float32)
    high = low + g.exponential(0.02, (n, d)).astype(np.float32)
    low[:, 1], high[:, 1] = g.integers(0, 40, n), 0
    high[:, 1] = low[:, 1] + g.integers(0, 3, n)
    high[:, 2] = low[:, 2]
    low[1::7], high[1::7] = low[::7][: len(low[1::7])], high[::7][: len(high[1::7])]
    return g, low, high


def asked(g, low, high, relation, k):
    Q = []
    for _ in range(k):
        i, q = int(g.integers(len(low))), {}
        for j in g.permutation(low.shape[1])[: int(g.integers(1, 4))]:
            l, h = float(low[i, j]), float(high[i, j])
            w = float(g.random()) * 0.1 * (40 if j == 1 else 1)
            a, b = (l, h) if relation == "equals" else (l + (h - l) / 3, l + (h - l) / 2) if relation == "contains" else (l - w, h + w)
            side = 0.5 if relation == "equals" else g.random()                  # one query end in six is open
            q[int(j)] = (None if side < 0.08 else a, None if side > 0.92 else b)
        Q.append(q)
    return Q


def main():
    ok = []

    def check(name, good):
        ok.append(bool(good))
        print(f"{'PASS' if good else 'FAIL'}  {name}", flush=True)
    print("building the library (once per version, up to a minute)", flush=True)
    library()
    check("the library is built", True)
    for relation in ("intersects", "inside", "contains", "equals"):
        g, low, high = sample(6_000, 5, 7)
        log, later = asked(g, low, high, relation, 40), asked(g, low, high, relation, 40)
        same = []
        for rule in RULES:
            r = Index(low, high, log, bits=40, relation=relation, rule=rule).search(later, relation)
            same.append(all(np.array_equal(a, truth(low, high, q, relation)) for a, q in zip(r.ids, later)))
            found, read = r.counts.sum(), r.undecided.mean()
        check(f"{relation}: {len(RULES)} rules, 40 queries each, {found} boxes, every answer equals the loop", all(same) and found > 0)
    g, low, high = sample(6_000, 5, 8)
    i = Index(low, high, (), bits=30, names=["x", "count", "y", "z", "t"])
    a, b = i.search({"x": (0.1, 0.2), "count": (3, 5)}), truth(low, high, {0: (0.1, 0.2), 1: (3, 5)}, "intersects")
    check("without a log, dimensions by name", np.array_equal(a, b))
    a = i.search([{"x": (0.1, 0.2)}, {}])
    check("ends that no 32-bit float can hold, a query without limits", np.array_equal(a.ids[0], truth(low, high, {0: (0.1, 0.2)}, "intersects")) and a.counts[1] == len(low))
    few = [Index(low, high, asked(np.random.default_rng(3), low, high, "intersects", 80), bits=b).search(asked(np.random.default_rng(4), low, high, "intersects", 40), ids=False).undecided.mean() for b in (20, 40, 80)]
    check(f"more bits leave fewer boxes undecided: {', '.join(f'{x:.1f}' for x in few)} at 20, 40, 80 bits", few[0] > few[2])
    low, high = gulls()
    q = {1: (40943, 42861)}
    check("boxes of the gulls", len(low) == 16384 and np.array_equal(Index(low, high, [{1: (y, y + 2000)} for y in range(0, 60000, 300)], bits=16).search(q), truth(low, high, q, "intersects")))
    for name, bad in (("a bound that needs 64 bits is refused", lambda: Index(np.array([[0.1]]), np.array([[0.2]]))), ("a box turned round is refused", lambda: Index(np.ones((2, 1), "f4"), np.zeros((2, 1), "f4"))),
                      ("an unknown dimension is refused", lambda: i.search({"speed": (0, 1)})), ("a number in place of a pair is refused", lambda: i.search({"x": 0.3})), ("an unknown relation is refused", lambda: i.search({"x": (0, 1)}, "within"))):
        try:
            bad()
            check(name, False)
        except ValueError as e:
            check(name, len(str(e)) > 20)
    print(f"kutu {__version__}: {sum(ok)} of {len(ok)} checks passed")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
