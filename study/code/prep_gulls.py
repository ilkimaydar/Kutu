"""Gull tracks (public sample of MovingPandas) with three new pairs of query draws. usage: prep_gulls.py OUTDIR
Same boxes as in the pilot (89,631 pieces of tracks, 6 dimensions); the draws f, g, h use seeds that no run before has used (a 51/52, b 61/62, c 111/112, d 121/122, e 141/142).
Writes gull_f.box/.tr/.te/.json and the same for g and h; the three box files are one file."""
import hashlib, json, os, sys, urllib.request
import numpy as np
def fetch(name):
    """the file from its public address. The address sometimes answers "too many requests" (HTTP 429): a pause and another try, and at last the same file through git"""
    import subprocess, tempfile, time
    for wait in (5, 15, 40, 0):
        try:
            return urllib.request.urlopen("https://raw.githubusercontent.com/movingpandas/movingpandas-examples/main/data/" + name, timeout=120).read()
        except OSError as e:
            print("again:", name, repr(e)[:120], flush=True)
            time.sleep(wait)
    with tempfile.TemporaryDirectory() as t:
        subprocess.run(["git", "clone", "-q", "--depth", "1", "--filter=blob:none", "--no-checkout", "https://github.com/movingpandas/movingpandas-examples", t + "/r"], check=True)
        return subprocess.run(["git", "-C", t + "/r", "show", "HEAD:data/" + name], check=True, capture_output=True).stdout


out = sys.argv[1]; os.makedirs(out, exist_ok=True); LOCAL = os.environ.get("BOX_LOCAL_GPKG"); f, h = "gulls.gpkg", "b80fdde29becb33f75db5def654e017adc5435fd86788cad11112ebc3ef7ce90"
b = open(os.path.join(LOCAL, f), "rb").read() if LOCAL else fetch(f); s = hashlib.sha256(b).hexdigest(); print(f, len(b), "bytes, sha256", s, flush=True); assert s == h, "checksum differs"; open(os.path.join(out, f), "wb").write(b)
import gulls as D; W = D
from tobin import wbox, wq
D.DATA = out; code = {"not_disjoint": 0, "covered_by": 1, "covers": 2, "equal": 3}; sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
def f32(x, up):
    y = x.astype(np.float32); bad = (y.astype(np.float64) < x) if up else (y.astype(np.float64) > x); y[bad] = np.nextafter(y[bad], np.float32(np.inf if up else -np.inf)); return y
lo, hi, meta = D.gull(6); lo32, hi32 = f32(lo, False), f32(hi, True); base = os.path.join(out, "gull_f.box"); wbox(base, lo32, hi32); print("boxes", lo.shape, "sha256", sha(base), flush=True)
for t, s1, s2 in (("f", 151, 152), ("g", 161, 162), ("h", 171, 172)):
    p = os.path.join(out, "gull_" + t)
    if t != "f": os.link(base, p + ".box")
    for e, seed, m in ((".tr", s1, 256), (".te", s2, 600)): ql, qh, rel = W.gull_workload(lo, hi, meta["rg"], m, seed); wq(p + e, ql, qh, np.array([code[r] for r in rel]))
    nd = np.where(rel == "covers", 6, ((ql > 0) | (qh < 1)).sum(1)); json.dump(dict(n=int(lo.shape[0]), d=6, queries=856, train=256, test=600, dims=[dict(name=x) for x in ("time", "x", "y", "speed", "cos_course", "sin_course")], groups_test=list(range(600)), ndims_test=[int(x) for x in nd], sha256=sha(p + ".box"), sha256_train=sha(p + ".tr"), sha256_test=sha(p + ".te"), seeds=[s1, s2], source=dict(url="https://raw.githubusercontent.com/movingpandas/movingpandas-examples/main/data/gulls.gpkg", bytes=len(b), sha256=s)), open(p + ".json", "w")); print("draw", t, "seeds", s1, s2, "train", sha(p + ".tr")[:16], "test", sha(p + ".te")[:16], flush=True)
