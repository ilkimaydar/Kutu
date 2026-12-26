"""PLAN_M.md, control before the marks move: records and requests of the manuscript as they were, two rows of our index have to come out as stored (control.json; the control of BOX-S3, S4 and S6). usage: control.py DATADIR OUTDIR"""
import hashlib, json, os, subprocess, sys
import numpy as np
D, O = sys.argv[1:3]; P = lambda s, e: os.path.join(D, s + e); C = json.load(open("control.json")); F = json.load(open(P("gbif8", ".json"))); d = F["d"]; same = {k: F[k] == C[k] for k in ("n", "sha256", "sha256_train", "sha256_test")}; W = np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))])
q = np.fromfile(P("gbif8", ".te"), W, offset=16)[::3]; t = "gbif8c"; M = list(C["rows"]); od = P("orders_", t); os.makedirs(od, exist_ok=True)
for e in (".box", ".tr"): os.path.exists(P(t, e)) and os.unlink(P(t, e)); os.link(P("gbif8", e), P(t, e))
with open(P(t, ".te"), "wb") as f: np.array([len(q), d], "<i8").tofile(f); q.tofile(f)
o = dict(out=P("control", ".pq"), maxtrain=2048, reps=0, prof=1, dir=D, tune_blocks=2048, orderdir=od, tunefile=od + ".tuned"); r = subprocess.run(["./bbcli", P(t, ".box"), P(t, ".tr"), P(t, ".te"), ",".join(M)] + [f"{k}={v}" for k, v in o.items()], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
R = [json.loads(l) for l in r.stdout.splitlines() if l.startswith("{")]; raw = np.fromfile(o["out"]); z = dict(zip(M, raw.reshape(len(M), len(q), 24))) if len(raw) == len(M) * len(q) * 24 else {}; col = dict(fpages=7, rpages=14, rjoined=15, rnear=19, cpages=21, cjoined=22, cnear=23, fetch=18, fnear=20)
bad = [k for k, h in C["arrays"].items() if k.split("|")[1] not in z or hashlib.sha256(z[k.split("|")[1]][:, col[k.split("|")[2]]].astype(np.int32).tobytes()).hexdigest() != h]; json.dump(dict(same_data=same, rows=len(R), arrays=len(C["arrays"]), different=bad, wrong=sum(x["wrong"] for x in R)), open(os.path.join(O, "control.json"), "w"))
print("CHECK control: same records and requests as in the paper:", same, "| stored rows of our index:", len(C["arrays"]) - len(bad), "of", len(C["arrays"]), "arrays equal", "PASS" if not bad and all(same.values()) else "FAIL", flush=True); r.returncode and print(r.stdout[-1500:])
