"""The set gbifW (PLAN_S6.md): all records of the manuscript; only the mark of a missing value moves. In gbif8 it lies five percent of the range below the smallest known value, which is no whole number for the day (-33198.3) and the taxon (-7226.6), so the
program does not take these two dimensions for whole numbers. Here day and taxon get the whole number that comes next below their smallest known value, the others the float that comes next below it (the month keeps 0). It never qualifies, as before.
Log and test requests are the files of the manuscript."""
import json, os
import numpy as np
def write(p, q, sha, step=1 << 18):
    F = json.load(open(p + ".json")); n, d = F["n"], F["d"]; X = np.memmap(p + ".box", np.float32, "r", 16, (n, 2 * d)); old, new, low = {}, {}, {}
    for j, x in enumerate(F["dims"]):
        if not x["missing"]: continue
        c = np.asarray(X[:, j]); m = c.min(); gone = c == m; assert int(gone.sum()) == x["missing"] and (np.asarray(X[:, j + d])[gone] == m).all(), x["name"]; k = c[~gone].min(); h = np.asarray(X[:, j + d])[~gone]; whole = bool((c[~gone] == np.floor(c[~gone])).all() and (h == np.floor(h)).all())
        old[x["name"]], low[x["name"]] = float(m), float(k); new[x["name"]] = float(k - 1) if whole else float(np.nextafter(k, np.float32(-np.inf)))
    with open(q + ".box", "wb") as f:
        np.array([n, d], np.int64).tofile(f)
        for s in range(0, n, step):
            Y = np.array(X[s:s + step])
            for j, x in enumerate(F["dims"]):
                if x["name"] in old: g = Y[:, j] == np.float32(old[x["name"]]); Y[g, j] = Y[g, j + d] = np.float32(new[x["name"]])
            Y.tofile(f)
    for e in (".tr", ".te"): os.path.exists(q + e) or os.link(p + e, q + e)
    G = dict(n=n, d=d, from_n=n, mark_before=old, mark_after=new, smallest_known=low, sha256=sha(q + ".box"), sha256_train=F["sha256_train"], sha256_test=F["sha256_test"], dims=F["dims"]); json.dump(G, open(q + ".json", "w"))
    print("gbifW n", n, "| marks of a gap before", old, "| now", new, "| sha256", G["sha256"], flush=True)
