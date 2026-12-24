"""Puts the cold-disk run of the revision (BOX-R2x: ours by price and along the Hilbert curve, best other code, equal bits, R-tree with its cache filled up; all in one run) in the place of BOX-S2, so that the evaluation programs of the short set run on it unchanged.
usage: merge_r2.py TARGET R2x_FOLDER      writes TARGET/S2/out/{gbif50,ais9}/{result.json,per_query.npz}
R2x has no block index without codes. Its row and its times are taken over from BOX-S2 and marked run = "S2"; the manuscript compares them only with the R-tree of BOX-S2. Checked here: the same 300 queries, the same answers, the same data."""
import json, os, sys
import numpy as np
S2 = os.path.join(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results"), "S2"); OUT, NEW = sys.argv[1], sys.argv[2]; t = f"{OUT}/S2/out"
assert not os.path.islink(t), "the link to the first run has to be renamed before"
for s in ("gbif50", "ais9"):
    A, a = json.load(open(f"{S2}/{s}/result.json")), np.load(f"{S2}/{s}/per_query.npz"); B, b = json.load(open(f"{NEW}/{s}/result.json")), np.load(f"{NEW}/{s}/per_query.npz"); assert all(np.array_equal(a[k], b[k]) for k in ("unit", "index", "answers")) and A["budget"] == B["budget"] and A["facts"]["sha256"] == B["facts"]["sha256"], "other queries or other data"
    zone = A["part"]["none"][1]; assert zone[0] == "Z"; r = dict(next(r for r in A["rows"] if r["method"] == zone), run="S2"); B["rows"].append(r); B["part"]["none"] = [B["part"]["none"][0], zone]; z = {k: b[k] for k in b.files}; z.update({k: a[k] for k in a.files if k.startswith(zone + "|")}); B["note"] = "BOX-R2x; the row of the block index without codes comes from BOX-S2"
    os.makedirs(f"{t}/{s}", exist_ok=True); json.dump(B, open(f"{t}/{s}/result.json", "w")); np.savez_compressed(f"{t}/{s}/per_query.npz", **z); print(s, "taken from", NEW, "block index from BOX-S2:", zone)
