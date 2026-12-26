"""The set gbifK (PLAN_S4.md): the records of the manuscript without those that lack a day, a place or a taxon. Where the elevation, the depth or the uncertainty is missing, the value moves up to the next number below the smallest known value of the
dimension (in gbif8 it lies five percent of the range below it), so it still never qualifies. Log and test requests are the files of the manuscript, unchanged. Called by prep.py after gbif8 is written."""
import json, os
import numpy as np
OUT, UP = ("lon", "lat", "date", "month", "taxon"), ("elevation", "depth", "uncertainty")
def write(p, q, sha, step=1 << 18):
    F = json.load(open(p + ".json")); n, d = F["n"], F["d"]; X = np.memmap(p + ".box", np.float32, "r", 16, (n, 2 * d)); ix = {x["name"]: j for j, x in enumerate(F["dims"])}; miss, low, seen = {}, {}, {}
    for name, j in ix.items():
        c = np.asarray(X[:, j]); m = c.min(); gone = c == m; miss[name] = float(m); seen[name] = int(gone.sum()); low[name] = np.nextafter(c[~gone].min(), np.float32(-np.inf)) if (~gone).any() and F["dims"][j]["missing"] else None
        assert not F["dims"][j]["missing"] or seen[name] == F["dims"][j]["missing"], f"{name}: {seen[name]} values at the minimum, {F['dims'][j]['missing']} missing"          # the smallest value of a dimension with gaps is the mark of a gap, and only that
    has = [x for x in OUT if F["dims"][ix[x]]["missing"]]; keep = np.ones(n, bool)
    for name in has: keep &= np.asarray(X[:, ix[name]]) != np.float32(miss[name])
    k = int(keep.sum())
    with open(q + ".box", "wb") as f:
        np.array([k, d], np.int64).tofile(f)
        for s in range(0, n, step):
            Y = np.array(X[s:s + step][keep[s:s + step]])
            for name in UP:
                j = ix[name]
                if low[name] is not None: g = Y[:, j] == np.float32(miss[name]); Y[g, j] = Y[g, j + d] = low[name]
            Y.tofile(f)
    for e in (".tr", ".te"): os.path.exists(q + e) or os.link(p + e, q + e)
    G = dict(n=k, d=d, from_n=n, left_out=n - k, left_out_by=has, missing=seen, mark_before=miss, mark_after={a: (None if low[a] is None else float(low[a])) for a in UP}, sha256=sha(q + ".box"), sha256_train=F["sha256_train"], sha256_test=F["sha256_test"], dims=F["dims"]); json.dump(G, open(q + ".json", "w"))
    print("gbifK n", k, "of", n, "| left out", n - k, f"({100 * (n - k) / n:.2f} percent) for a gap in", ", ".join(has), "| marks of a gap now", G["mark_after"], "| sha256", G["sha256"], flush=True)
