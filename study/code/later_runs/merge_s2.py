"""Puts rows of BOX-S2c_packing_order (PLAN_S2y.md) into the merged results of BOX-S1a, S1b and S3: our codes along the Hilbert curve and in the order of an R-tree, with and without the sorted side, every rule starting from the order of the packing.
usage: merge_s2.py TARGET FOLDER      after merge_r1.py. A row that the first runs hold is replaced in its place, a new one (H:autou everywhere, H:auto on the ship windows) is added at the end. Boxes, queries and memory sizes have to be the same. Prints every row whose counts change."""
import json, os, sys
import numpy as np
OUT, NEW = sys.argv[1:3]; N = json.load(open(f"{NEW}/result.json")); y = np.load(f"{NEW}/per_query.npz"); assert all(N["same_data"].values()) and not N["stopped"] and not N["failed"], "BOX-S2c_packing_order is not complete"
for f in ("S1a", "S1b", "S3"):
    J = json.load(open(f"{OUT}/{f}/out/result.json")); z = np.load(f"{OUT}/{f}/out/per_query.npz"); z = {k: z[k] for k in z.files}; moved, added, same = [], [], 0
    for s in [s for s in J["budgets"] if s in N["sets"]]:
        assert all(N["budgets"][s][k] == J["budgets"][s][k] for k in ("L/4", "L/2")); at = {r["method"]: i for i, r in enumerate(J["sets"][s])}
        for r in N["sets"][s]:
            m = r["method"]; a = {k: y[k] for k in y.files if k.startswith(f"{s}|{m}|")}; assert a and r["wrong"] == 0 and r["queries"] == J["facts"][s]["test"]; r = dict(r, run="S2c_packing_order")
            if m in at:
                if all(np.array_equal(v, z[k]) for k, v in a.items()): same += 1
                else: moved.append((s, m, round(float(z[f"{s}|{m}|cpages"].mean()), 4), round(float(y[f"{s}|{m}|cpages"].mean()), 4)))
                J["sets"][s][at[m]] = r
            else: J["sets"][s].append(r); added.append((s, m))
            z.update(a)
    J["packing_order"] = dict(same=same, moved=moved, added=added); json.dump(J, open(f"{OUT}/{f}/out/result.json", "w")); np.savez_compressed(f"{OUT}/{f}/out/per_query.npz", **z); print(f, "unchanged:", same, "moved:", moved, "new:", added)
