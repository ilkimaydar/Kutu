"""Running case of the BOX paper: real GBIF records with stated uncertainty, real requests from the public download log.
1. lets the design step's prep.py for BOX-02 build the boxes and queries (GBIF: the box file of BOX-DATA-09, oldest 30 percent of the requests train; vessels: five zones train, five test)
2. case.cpp (engine of the design step, version 9 of BOX-03c, unchanged) orders the boxes, counts for every block how many limits of the training requests cut through each side, and proposes blocks
3. writes the proposed blocks in full, with names of taxa, source file and row of every record, and the limits that cut through them
usage: python3 run.py OUT [--sets gbif,ais]      BOX_FILES=dir uses local files instead of the public bucket (test)"""
import argparse, glob, gzip, hashlib, io, json, os, struct, subprocess, sys, tarfile, time
import numpy as np
import loaders as L
import box_probe as P
A = argparse.ArgumentParser(); A.add_argument("out"); A.add_argument("--sets", default="gbif,ais"); A.add_argument("--cand", type=int, default=32); a = A.parse_args(); T0 = time.time(); os.makedirs(a.out, exist_ok=True); W = "work"; os.makedirs(W, exist_ok=True)
say = lambda *x: print(f"[{time.time() - T0:6.0f} s]", *x, flush=True); LOCAL = os.environ.get("BOX_FILES"); res = dict(started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), sets={})
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
res["code"] = {f: sha(f) for f in ("run.py", "case.cpp", "boxbits.hpp", "prep.py", "loaders.py", "box_probe.py", "gbif_queries.json.gz") if os.path.exists(f)}
MAXTRAIN = 2048                                                       # as in the design step's run.py for BOX-02
# ---- the data come from the design step's prep.py for BOX-02, run unchanged up to its last line: same boxes, same queries, same order of the log, same split. Two wrappers keep what it writes.
KEPT = {}
def prep(part, small=None):
    """the functions of prep.py; write_queries and raw also note what they were called with"""
    src = open("prep.py").read(); cut = src.rindex("\nres = {}; tmp = "); ns = {"__name__": "prep"}; old = sys.argv; sys.argv = ["prep.py", part, W]; exec(compile(src[:cut], "prep.py", "exec"), ns); sys.argv = old; wq, rw, info = ns["write_queries"], ns["raw"], []
    def raw(box, Q): r = rw(box, Q); info.append(r[6]); return r
    def write_queries(path, a_, b, g, rel, idx): name, end = os.path.basename(path).rsplit(".", 1); KEPT.setdefault(name, {}).update({end: np.array(idx), "a": a_, "b": b, "g": g, "rel": rel, "info": info[-1]}); return wq(path, a_, b, g, rel, idx)
    ns["raw"], ns["write_queries"] = raw, write_queries; return ns
def files(tag):
    F = KEPT[tag]; J = json.load(open(os.path.join(W, tag + ".json"))); F.update(p=os.path.join(W, tag), sha256=J["sha256"], known=J.get("limits_known_from_training")); say(tag, "n", J["n"], "d", J["d"], "train", J["train"], "test", J["test"]); return F
def program(tag, F, d, mins, maxtrain):
    p = os.path.join(W, tag); subprocess.run(["./case", p + ".box", p + ".tr", p + ".te", p, str(8 * d), "4", str(maxtrain), str(a.cand), str(mins)], check=True, env=dict(os.environ, OMP_NUM_THREADS=str(os.cpu_count()))); return json.load(open(p + ".json"))
def propose(tag, F, d):
    """blocks in which the request leaves at least three dimensions in doubt; two or one if there are fewer than six such proposals"""
    for mins in (3, 2, 1):
        J = program(tag, F, d, mins, MAXTRAIN); J["least_dimensions_in_doubt"] = mins; say(tag, "dimensions in doubt at least", mins, "proposals", J["candidates"], "pooled gain", J["pooled_gain"])
        if J["candidates"] >= 6: break
    return J
def read_sides(tag, J):
    B, d = J["blocks"], J["d"]; r = open(os.path.join(W, tag + ".sides.bin"), "rb").read(); o = 0; out = []
    for t, s in (("u2", (B,)), ("u2", (B, 2 * d)), ("u2", (B, 2 * d)), ("f4", (B, 2 * d)), ("f4", (B, d)), ("f4", (B, d)), ("u1", (B, d, 4)), ("u1", (B, 2 * d)), ("u1", (B, 2 * d))):
        n = int(np.prod(s)) * np.dtype(t).itemsize; out.append(np.frombuffer(r[o:o + n], t).reshape(s)); o += n
    assert o == len(r); return dict(zip(("requests_that_reach", "cuts_all", "cuts_reaching", "weight_exact", "n1", "n2", "code", "one_value", "bits_fair"), out))
def cuts(F, J, block, maxtrain):
    """every limit of a training request inside the range of a side of this block: [side, value, number of the request, request reaches the block]"""
    d = J["d"]; mn, mx = block.min(0), block.max(0); out = []
    tr = F["tr"] if len(F["tr"]) <= maxtrain else F["tr"][np.arange(maxtrain) * len(F["tr"]) // maxtrain]                       # the same choice as in case.cpp
    for i in tr:
        T = []
        for j in range(d):
            R = int(F["rel"][i, j]); A_, B_ = F["g"][i, j] & 1, F["g"][i, j] & 2; lo, hi = float(F["a"][i, j]), float(F["b"][i, j])
            if R == 0: T += ([(j, 0, 0, hi)] if B_ else []) + ([(j, 1, 1, lo)] if A_ else [])
            elif R == 1: T += ([(j, 0, 1, lo)] if A_ else []) + ([(j, 1, 0, hi)] if B_ else [])
            else: T += ([(j, 0, 0, lo)] if A_ else []) + ([(j, 1, 1, hi)] if B_ else [])
        und, dead = [], False
        for j, c, ge, t in T:
            l, h = mn[j + c * d], mx[j + c * d]
            if (h < t) if ge else (l > t): dead = True
            elif not ((l >= t) if ge else (h <= t)): und.append((j + (0 if J["same"][j] else c * d), t))
        out += [[int(s), float(t), int(i), int(not dead)] for s, t in und]
    return out
def keep(tag, F, J, S):
    """arrays of all blocks, small types; the pairs that qualify; the proposed blocks"""
    X = {"requests_that_reach": S["requests_that_reach"], "cuts_all": S["cuts_all"], "cuts_reaching": S["cuts_reaching"], "weight_exact": S["weight_exact"].astype(np.float16), "code": S["code"], "one_value": S["one_value"], "bits_fair": S["bits_fair"]}; E = np.concatenate([S["n1"], S["n2"]], 1)
    pr = np.fromfile(os.path.join(W, tag + ".pairs.bin"), "i4").reshape(-1, 10); X["pairs"] = pr[np.argsort(-pr[:, 9], kind="stable")][:3000].astype(np.int32); X["answers_test"] = np.fromfile(os.path.join(W, tag + ".answers.bin"), "u4"); np.savez(os.path.join(a.out, tag + "_sides.npz"), **X); d = J["d"]
    w = S["cuts_reaching"].astype(float); q = lambda z: [round(float(v), 3) for v in np.quantile(z, (.1, .25, .5, .75, .9, .99))]
    return dict(json=J, sha256=F["sha256"], limits_known_from_training=F["known"], dims=F["info"], queries=len(F["a"]), train=len(F["tr"]), side_names=[("low " if s < d else "high ") + F["info"][s % d]["name"] for s in range(2 * d)], quantiles_cuts_reaching=[q(w[:, s]) for s in range(2 * d)], share_of_blocks_without_cut=[round(float((w[:, s] == 0).mean()), 4) for s in range(2 * d)], share_of_blocks_with_one_value=[round(float((S["one_value"][:, s] == 1).mean()), 4) for s in range(2 * d)],
                quantiles_requests_that_reach=q(S["requests_that_reach"]), correlation_engine_weight_exact=round(float(np.corrcoef(E.astype(float).ravel(), S["weight_exact"].astype(float).ravel())[0, 1]), 4))
def candidates(tag, F, J, S, extra, maxtrain):
    r = open(os.path.join(W, tag + ".cand.bin"), "rb").read(); o, d, out, R, I = 0, J["d"], [], [], []
    while o < len(r):
        h = np.frombuffer(r[o:o + 40], "i4"); m = int(np.frombuffer(r[o + 40:o + 44], "i4")[0]); ids = np.frombuffer(r[o + 44:o + 44 + 4 * m], "u4"); rows = np.frombuffer(r[o + 44 + 4 * m:o + 44 + 4 * m + 8 * d * m], "f4").reshape(m, 2 * d); o += 44 + 4 * m + 8 * d * m; op = np.frombuffer(r[o:o + 1024], "u1").reshape(2, 512); o += 1024; pages = np.frombuffer(r[o:o + 2048], "i4")[:m]; o += 2048; v = int(h[1]); i = int(F["te"][h[0]])
        c = dict(zip(("test_request", "block", "undecided_dimensions", "sides_without_cut", "largest_cut", "answers_in_block", "open_equal", "open_ours", "requests_that_reach", "open_equal_fair"), (int(z) for z in h))); c.update(request=i, records=m, limits={F["info"][j]["name"]: [float(F["a"][i, j]) if F["g"][i, j] & 1 else None, float(F["b"][i, j]) if F["g"][i, j] & 2 else None, int(F["rel"][i, j])] for j in range(d) if F["g"][i, j]}, cuts_reaching=S["cuts_reaching"][v].tolist(), cuts_all=S["cuts_all"][v].tolist(),
                 weight_exact=[round(float(z), 3) for z in S["weight_exact"][v]], weight_engine=[round(float(z) * J["train_used"], 3) for z in np.concatenate([S["n1"][v], S["n2"][v]])], code=S["code"][v].tolist(), one_value=S["one_value"][v].tolist(), bits_fair=S["bits_fair"][v].tolist(), open_rows_fair=np.flatnonzero(op[0]).tolist(), open_rows_ours=np.flatnonzero(op[1]).tolist(), page_of_box=pages.tolist(), cuts=cuts(F, J, rows, maxtrain)); chk = np.bincount([z[0] for z in c["cuts"] if z[3]], minlength=2 * d); assert (chk == S["cuts_reaching"][v]).all(), (tag, v, chk, S["cuts_reaching"][v]); c.update(extra(ids, rows, i)); out.append(c); R.append(rows); I.append(ids)
    np.savez(os.path.join(a.out, tag + "_blocks.npz"), ids=np.concatenate(I) if I else np.zeros(0, "u4"), rows=np.concatenate(R) if R else np.zeros((0, 2 * d), "f4"), size=np.array([len(z) for z in I])); return out
subprocess.run("g++ -O3 -march=native -std=c++17 -fopenmp -Wno-misleading-indentation -o case case.cpp", shell=True, check=True)
if "gbif" in a.sets:
    HOLD, counts = {}, []; g0, r0 = L.gbif_boxes, L.read_query_list
    def note(*x):
        say(*x); t = str(x[0]).split(": ")
        if len(t) > 1 and t[1].split()[1:2] == ["records,"]: counts.append(int(t[1].split()[0]))
    def boxes(f, **k): HOLD["files"] = list(f); HOLD["boxes"] = g0(f, **dict(k, verbose=note)); return HOLD["boxes"]
    def listed(*x): HOLD["list"] = r0(*x); return HOLD["list"]
    L.gbif_boxes, L.read_query_list = boxes, listed; ns, r = prep("gbif"), {}
    if LOCAL:                                                         # test: synthetic rows and requests, same functions
        B, info = L.gbif_boxes(sorted(glob.glob(os.path.join(LOCAL, "*")))); B.check(); tx = info["taxa"]; Q, rows = L.Queries(B), []; z0 = np.random.default_rng(5); nd = [x for x in tx.nodes if len(x) in (3, 5, 6)]
        for i in range(400): x, y, t = z0.uniform(-100, 60), z0.uniform(-40, 40), tx.interval(nd[z0.integers(len(nd))]); Q.add("log", dict(lon=(x, x + 30), lat=(y, y + 20), taxon=t) | (dict(date=(60000, 110000 + i)) if i % 2 else {}), str(i)); rows.append(dict(key=str(i), created="2020", page=0, delivered=0, equal_requests=1))
        HOLD["list"] = Q, rows; ns["grab"](B, Q, W, r, "gbif8", rows=rows)
    else: tmp = os.path.join(W, "raw_gbif"); os.makedirs(tmp, exist_ok=True); P.PARTS["gbif"](tmp, r)
    loc, (B, info), (Q, rows) = HOLD["files"], HOLD["boxes"], HOLD["list"]; tx = info["taxa"]; res["files"] = r.get("files", loc); assert sum(counts) == B.n, (counts, B.n); first = np.concatenate([[0], np.cumsum(counts)])
    F = files("gbif8"); J = propose("gbif8", F, B.d); S = read_sides("gbif8", J)
    def extra(ids, rows_, i):
        f = np.searchsorted(first, ids, "right") - 1; t = rows_[:, 7]; u, c = np.unique(t, return_counts=True); lim = F["b"][i, 7], F["a"][i, 7]; name = None
        if F["g"][i, 7]:
            z = int(lim[1]); w = tx.nodes[z] if 0 <= z < len(tx.nodes) else None; name = dict(path=list(w), exact=bool(tx.interval(w) == (z, int(lim[0])))) if w else None
        ctry = sorted((x for x, e in info["countries"].items() if e[0] <= float(np.median(rows_[:, 0])) <= e[2] and e[1] <= float(np.median(rows_[:, 1])) <= e[3]), key=lambda x: (info["countries"][x][2] - info["countries"][x][0]) * (info["countries"][x][3] - info["countries"][x][1]))[:4]
        return dict(key=rows[i]["key"], created=rows[i]["created"], page=rows[i]["page"], delivered=rows[i]["delivered"], taxon_asked=name, taxa=[["/".join(tx.nodes[int(v)]) if 0 <= int(v) < len(tx.nodes) else "none", int(n)] for v, n in sorted(zip(u, c), key=lambda e: -e[1])[:25]], taxa_in_block=len(u), taxon_first="/".join(tx.nodes[int(u[u >= 0][0])]) if (u >= 0).any() else None, taxon_last="/".join(tx.nodes[int(u[-1])]) if u[-1] >= 0 else None, source=[[os.path.basename(loc[k]), int((f == k).sum())] for k in np.unique(f)], country_boxes_around_the_middle=ctry)
    res["sets"]["gbif8"] = dict(keep("gbif8", F, J, S), rows_per_file=counts, candidates=candidates("gbif8", F, J, S, extra, MAXTRAIN)); say("gbif8 done"); del B, F, S
class Enough(Exception): pass
if "ais" in a.sets:
    ns, r, HOLD = prep("ais"), {}, {}; tmp = os.path.join(W, "raw_ais"); os.makedirs(tmp, exist_ok=True)
    def finish(box, Q, o, r_, tag, *x, **k):
        if tag == "ais9": HOLD.update(B=box, Q=Q); ns["grab"](box, Q, o, r_, tag, *x, **k); raise Enough                 # the other vessel sets are not needed here
    P.finish = finish
    try: P.PARTS["ais"](tmp, r)
    except Enough: pass
    B, Q = HOLD["B"], HOLD["Q"]; F = files("ais9"); J = propose("ais9", F, B.d); S = read_sides("ais9", J)
    res["sets"]["ais9"] = dict(keep("ais9", F, J, S), files=r.get("files"), candidates=candidates("ais9", F, J, S, lambda ids, rows_, i: dict(family=Q.family[i], tag=Q.tags[i]), MAXTRAIN)[:12]); say("ais9 done")
res["seconds"] = round(time.time() - T0)
# limits of the packing tool: result.json at most 900 kB, the packed folder about 2.4 MB. The long lists of the proposed blocks go to a file of their own; arrays that no figure needs are dropped if the folder is still too large.
def packed():
    b = io.BytesIO()
    with tarfile.open(fileobj=b, mode="w:xz") as t: t.add(a.out, "out")
    return len(b.getvalue())
for t, s_ in res["sets"].items():
    json.dump(s_["candidates"], open(os.path.join(a.out, t + "_candidates.json"), "w")); s_["candidates"] = [{k: v for k, v in c.items() if k not in ("cuts", "page_of_box", "open_rows_fair", "open_rows_ours", "taxa")} for c in s_["candidates"]]; s_["candidates_file"] = t + "_candidates.json"
json.dump(res, open(os.path.join(a.out, "result.json"), "w")); res["dropped"] = []
for t, k in (("ais9", "cuts_all"), ("ais9", "weight_exact"), ("gbif8", "cuts_all"), ("ais9", "bits_fair"), ("gbif8", "weight_exact")):
    f = os.path.join(a.out, t + "_sides.npz")
    if not os.path.exists(f) or packed() <= 2_200_000: continue
    X = dict(np.load(f)); X.pop(k, None); np.savez(f, **X); res["dropped"].append(t + ":" + k)
res["packed_bytes"] = packed(); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); size = os.path.getsize(os.path.join(a.out, "result.json"))
if size >= 880_000:                                                   # the full lists are in the files of the candidates
    for s_ in res["sets"].values(): s_["candidates"] = s_["candidates"][:6]
    json.dump(res, open(os.path.join(a.out, "result.json"), "w")); size = os.path.getsize(os.path.join(a.out, "result.json"))
say("written", size, "bytes, packed folder", res["packed_bytes"], "bytes, dropped", res["dropped"], "" if size < 900_000 and res["packed_bytes"] < 2_400_000 else "WARNING: larger than a notebook takes")
for t, s in res["sets"].items():
    print(t, "blocks", s["json"]["blocks"], "candidates", len(s["candidates"]))
    for c in s["candidates"][:32]: print("  block", c["block"], "request", c["request"], c.get("created", c.get("tag")), "limits", c["limits"], "| cuts", c["cuts_reaching"], "| bits", [x[1] + x[2] for x in c["code"]], "| open: equal, equal fair, ours", c["open_equal"], c["open_equal_fair"], c["open_ours"], "| taxon", (c.get("taxon_asked") or {}).get("path"), "| from", c.get("taxon_first"), "to", c.get("taxon_last"), c.get("country_boxes_around_the_middle"))
