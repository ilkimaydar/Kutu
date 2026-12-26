"""The marks of PLAN_M.md. usage: marks.py PREFIX [SHA256] [PREFIX ...]      PREFIX.box and PREFIX.json as prep.py (or prep100.py) wrote them; further prefixes are sets that share the boxes of the first one
Before: a missing value lies five percent of the range below the smallest known value. For the day and the taxon that is no whole number, so the program does not take these two dimensions for whole numbers.
Now (as in BOX-S6_marks): for day, month and taxon the whole number that comes next below the smallest known value, for all others the float that comes next below it. It never qualifies, as before. Records, their order, log and test requests stay as they are.
The new boxes are written beside the old ones and take their name in one step. SHA256: what the new file has to be (the one of BOX-S6_marks)."""
import hashlib, json, os, sys
import numpy as np
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def move(p, more, want, step=1 << 18):
    F = json.load(open(p + ".json")); n, d = F["n"], F["d"]; X = np.memmap(p + ".box", np.float32, "r", 16, (n, 2 * d)); old, new, low, before = {}, {}, {}, F["sha256"]
    for j, x in enumerate(F["dims"]):
        if not x["missing"]: continue
        c = np.asarray(X[:, j]); m = c.min(); gone = c == m; assert int(gone.sum()) == x["missing"] and (np.asarray(X[:, j + d])[gone] == m).all(), x["name"]; k = c[~gone].min(); h = np.asarray(X[:, j + d])[~gone]; whole = bool((c[~gone] == np.floor(c[~gone])).all() and (h == np.floor(h)).all())
        old[x["name"]], low[x["name"]] = float(m), float(k); new[x["name"]] = float(k - 1) if whole else float(np.nextafter(k, np.float32(-np.inf))); assert np.float32(new[x["name"]]) < k
    with open(p + ".box.new", "wb") as f:
        np.array([n, d], np.int64).tofile(f)
        for s in range(0, n, step):
            Y = np.array(X[s:s + step])
            for j, x in enumerate(F["dims"]):
                if x["name"] in old: g = Y[:, j] == np.float32(old[x["name"]]); Y[g, j] = Y[g, j + d] = np.float32(new[x["name"]])
            Y.tofile(f)
    del X; os.replace(p + ".box.new", p + ".box"); now = sha(p + ".box"); assert os.path.getsize(p + ".box") == 16 + 8 * n * d
    for q in [p] + more:
        if q != p: os.unlink(q + ".box"); os.link(p + ".box", q + ".box")
        G = json.load(open(q + ".json")); assert G["sha256"] == before; G.update(sha256=now, sha256_before=before, mark_before=old, mark_after=new, smallest_known=low); json.dump(G, open(q + ".json", "w"))
    print("CHECK marks:", p, "n", n, "| a gap before", old, "| now", new, "| sha256", now, "" if not want else "| the records of BOX-S6_marks: " + ("PASS" if now == want else "FAIL"), flush=True)
if __name__ == "__main__": a = sys.argv[1:]; w = [x for x in a if len(x) == 64 and "/" not in x]; v = [x for x in a if x not in w]; move(v[0], v[1:], w[0] if w else None)
