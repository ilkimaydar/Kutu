"""Puts the rivals of the revision (BOX-R1a, R1b) in the place of the older ones in copies of the results of BOX-S1a, S1b and S3, so that the evaluation programs of the short set run on them unchanged.
usage: merge_r1.py TARGET R1_FOLDER [R1_FOLDER ...]     writes TARGET/S1a/out, TARGET/S1b/out, TARGET/S3/out (result.json, per_query.npz). Nothing is computed here but the choice of the 983 counted requests out of the stream and means over them.
Replaced for every set that a folder holds: R-tree and block index without codes (caches filled up, on GBIF behind the whole stream), CR-tree, query-driven blocks, zone maps, byte scan (packed pages). Everything of our codes and of the other codes stays."""
import json, os, sys
import numpy as np
SH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results"); OUT = sys.argv[1]; NEW = {}
for d in sys.argv[2:]:
    for top, _, fs in sorted(os.walk(d), reverse=True):
        if "result.json" in fs and "per_query.npz" in fs:
            J = json.load(open(os.path.join(top, "result.json"))); z = np.load(os.path.join(top, "per_query.npz"))
            if "from_S" in J: [NEW.__setitem__(s, (J, z)) for s in J["sets"]]
for f in ("S1a", "S1b", "S3"):
    J = json.load(open(f"{SH}/{f}/result.json")); z = np.load(f"{SH}/{f}/per_query.npz"); z = {k: z[k] for k in z.files}; done = []
    for s in [s for s in J["budgets"] if s in NEW]:
        N, y = NEW[s]; G = N["from_S"][s]; rows = {r["method"]: r for r in N["sets"][s]}; B = J["budgets"][s]["bare"]; ix = y[f"{s}|which"] if f"{s}|which" in y.files else slice(None); keep = [r for r in J["sets"][s] if r["method"][0] not in "ZK" and not r["method"].startswith("R:packed:64:")]; [z.pop(k) for k in list(z) if k.startswith((f"{s}|Z:", f"{s}|K:", f"{s}|R:packed:64:"))]
        assert np.array_equal(y[f"{s}|unit"][ix], z[f"{s}|unit"]), "other queries"
        for S, b in B.items():
            mem = G["memory"][S]; name = dict(tree=b["tree"], zone=next((m for m in rows if m.startswith(f"Z:zone:{mem:.3f}")), None), **{k: next((m for m in rows if m == f"K:{k}:{mem + (2 * G['d'] if k == 'colscan8' else 0):.3f}"), None) for k in ("crtree", "qdtree", "zonemap", "colscan8")})
            for k, m in name.items():
                if m is None or m not in rows: print("missing", s, S, k); continue
                r = dict(rows[m]); a = {c: y[f"{s}|{m}|{c}"][ix].astype(np.float32) for c in ("pages", "joined", "near", "fetch", "fnear") if f"{s}|{m}|{c}" in y.files}; [z.__setitem__(f"{s}|{m}|{c}", v) for c, v in a.items()]
                r.update(prof_pages=float(a["pages"].mean()), prof_joined=float(a["joined"].mean()), near=float(a["near"].mean()), either_pages=float(a["fetch"].mean()) if "fetch" in a else 0, either_joined=float(a["fnear"].mean()) if "fnear" in a else 0, kept=r["kept"].split(";")[0] if k in ("tree", "zone") else r["kept"], queries=len(a["pages"]), run="R1"); keep.append(r)
                if k in ("tree", "zone"): b[k] = m
                else: b.setdefault("kit", {})[k] = m
        J["sets"][s] = keep; done.append(s)
    os.makedirs(f"{OUT}/{f}/out", exist_ok=True); J["rivals_of_the_revision"] = done; json.dump(J, open(f"{OUT}/{f}/out/result.json", "w")); np.savez_compressed(f"{OUT}/{f}/out/per_query.npz", **z); print(f, "replaced:", done)
