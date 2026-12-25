"""Short counts: pages per query for every kind of index, main table first, with a time limit of its own. usage: runs.py BIN DATADIR OUTDIR "stage:set,stage:set,..." --threads T [--stop MINUTES]
Stages (each one is saved when it ends; the time counts from JOB_T0, the start of the job):
main    size L of the exact boxes in packed pages (checked against the boxes themselves), then at L/2 and L/4: ours; equal bits, shares of Rotem et al. with the second corner from the first, best weight per column, each in the orders
        B (split by the parts that logged queries cut), H (Hilbert curve), R (split by the cost of an R-tree); without codes, the same memory as directory and page cache: packed R-tree and block index; published methods with their own code: query-driven blocks, zone maps, CR-tree, scan of one byte per side
parts   what each step adds; older: eight older rules at L/2 in the orders R and H; curve: five more budgets; floors: lower bounds of the open tests
years   GBIF: index of the old log against an index that learned from requests of the test years; dims: a log that knows one family of queries only, asked with the other families; growth: random subsets of the boxes
ends    synthetic boxes at L/4, one property changes at a time
All settings are chosen on the logged queries. Block index and published methods: settings on a sample of about one million boxes, then built on all boxes (the block index chooses its group size there).
Per query and method the file keeps the pages in every form; the comparison itself is made by eval_s.py."""
import argparse, json, os, struct, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("bin", "data", "out", "plan")]; A.add_argument("--threads", type=int, default=2); A.add_argument("--stop", type=float, default=26.5)
a = A.parse_args(); os.makedirs(a.out, exist_ok=True); T0 = float(os.environ.get("JOB_T0", time.time())); SMALL = os.environ.get("BOX_SMALL") == "1"; COL = 24; ORD = ("B", "H", "R"); MAIN = ("eqv", "rot2", "col2"); MORE = ("eqs", "iq", "asym", "atree", "var", "rotem", "all", "epr"); PARTS = (("R", "asep"), ("R", "autou"), ("R", "auto"), ("H", "auto"), ("P", "autou"), ("P", "col2"), ("P", "eqv"))
FR = (1 / 16, 1 / 8, 3 / 8, 3 / 4, 1.0); KIT = ("qdtree", "crtree", "zonemap"); TB = os.environ.get("BOX_TUNE_BLOCKS", "2048"); left = lambda: a.stop * 60 - (time.time() - T0); K = lambda m, S, t: f"{t}:{m}:{S}:b"; OURS = lambda S: K("auto", S, "P")
res = dict(sets={}, facts={}, budgets={}, stages=[], stopped=[], failed=[], kit={}, zone={}, years={}, dims={}, growth={}, ends=[]); arrays, ST = {}, {}
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
def save(): res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez(os.path.join(a.out, "per_query.npz"), **arrays)
SHOW = (("bits", "bits_per_box"), ("bytes", "mem_bytes_per_box"), ("disk", "row_bytes_per_box"), ("ans", "answers"), ("open", "open"), ("floor", "floor_with_sorted"), ("floats", "prof_pages"), ("rows", "packed_pages"), ("req", "packed_joined"), ("cols", "col_pages"), ("req", "col_joined"), ("order", "order_s"), ("code", "code_build_s"))
def bb(name, methods, tag, te=None, tr=None, **o):
    """one run of the engine; ended 80 s after the time limit, whatever is complete by then is kept"""
    methods = list(dict.fromkeys(methods)); P = lambda e: os.path.join(a.data, name + e)
    if left() < 8 or not methods: say("no time left:", tag, methods[:3]) if methods else None; return [], {}
    te = te or P(".te"); nq = int(np.fromfile(te, "<i8", 1)[0]); pq = os.path.join(a.data, tag + ".pq"); od = os.path.join(a.data, "orders_" + (o.pop("log", None) or name)); os.makedirs(od, exist_ok=True); t0 = time.time()
    base = dict(out=pq, maxtrain=2048, reps=0, prof=1, dir=a.data, tune_blocks=TB, orderdir=od, tunefile=od + ".tuned"); base.update(o); cmd = [a.bin, P(".box"), tr or P(".tr"), te, ",".join(methods)] + [f"{k}={v}" for k, v in base.items()]; R = []
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(1 if methods[0][0] == "K" else a.threads))); w = threading.Timer(max(5, left() + 80), p.kill); w.start()
    for l in p.stdout:
        if not l.startswith("{"): say("   ", l.rstrip()[:230]); continue
        r = json.loads(l); keep = r["method"].startswith("P:auto:"); r = {k: v for k, v in r.items() if k in ("wrong", "answers", "dir_bytes_per_box", "kept", "open") or (o.get("cert") and k.startswith("floor")) or (v not in (0, -1, "", [], "ram") and (keep or k not in ("side_bits", "side_weight")))}; R.append(r); say(f"{name:11s} {r['method']:22s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if v in r), r.get("kept", ""), "wrong", r["wrong"])
    rc = p.wait(); w.cancel(); raw = np.fromfile(pq) if os.path.exists(pq) else np.zeros(0); k = min(len(R), len(raw) // (nq * COL)); Q = raw[: k * nq * COL].reshape(k, nq, COL)
    if rc: (res["stopped"] if rc == -9 else res["failed"]).append([name, tag, rc, k, len(methods)]); say("STOPPED BY THE TIME LIMIT" if rc == -9 else "FAILED", name, tag, rc, f"{k} of {len(methods)} methods complete")
    say(f"   {tag}: {k} methods, {time.time() - t0:.0f} s"); return R[:k], {m: Q[i] for i, m in enumerate(methods[:k])}
def state(s):
    if s not in ST: F = json.load(open(os.path.join(a.data, s + ".json"))); ST[s] = dict(d=F["d"], n=F["n"], by={}, q={}, unit=np.array(F["groups_test"]), F=F); res["facts"][s] = {k: v for k, v in F.items() if k not in ("answers_test", "groups_test", "groups_cold", "seen_test", "ndims_test")}; arrays[s + "|unit"] = np.array(F["groups_test"], np.int32); arrays[s + "|limited"] = np.array(F["ndims_test"], np.int8)
    return ST[s]
CODE = (("fpages", 7), ("rpages", 14), ("rjoined", 15), ("rnear", 19), ("cpages", 21), ("cjoined", 22), ("cnear", 23)); FETCH = (("fetch", 18), ("fnear", 20)); BARE = (("pages", 7), ("joined", 8), ("near", 12))
def add(s, R, z):
    """keeps the rows and, per query, pages and requests: rows (whole boxes in a page), columns (one side in a page); fetch = requests if the boxes themselves are returned"""
    X = ST[s]; X["by"].update({r["method"]: r for r in R}); X["q"].update(z); main = {X.get("S2"), X.get("S4")}
    for m, v in z.items():
        f = m.split(":"); keep = CODE + (FETCH if int(f[2]) in main and f[1] in ("eqv", "rot2", "col2", "auto", "autou") else ()) if m.endswith(":b") else BARE + ((("fetch", 11), ("fnear", 13)) if f[1] == "packed" else ())
        for nm, c in keep: arrays[f"{s}|{m}|{nm}"] = v[:, c].astype(np.int32)
    res["sets"][s] = list(X["by"].values())
def low(X, m, x=0): r, c = X["q"][m][:, (14, 15, 19)[x]], X["q"][m][:, (21, 22, 23)[x]]; return min(float(r.mean()), float(c.mean()))
def have(X, S, rules, orders=ORD): return [K(m, S, t) for t in orders for m in rules if K(m, S, t) in X["q"]]
def best(X, S, rules): h = have(X, S, rules); return min(h, key=lambda m: low(X, m)) if h else None
def table(s):
    """a first look, no verdict: that is made by eval_s.py"""
    X = ST[s]
    for S, tag in ((X["S2"], "L/2"), (X["S4"], "L/4")):
        if OURS(S) not in X["q"]: continue
        o = X["q"][OURS(S)]; own = float(o[:, 21 if X["by"][OURS(S)]["kept"][:4] == "cols" else 14].mean()); y = {m: low(X, m) for m in have(X, S, MAIN + MORE)}; y.update({m: float(v[:, 7].mean()) for m, v in X["q"].items() if m[0] in "ZK" or m.startswith("R:packed:64:")}); say(f"LOOK {s} {tag} = {S} bits: ours {own:.4g} |", " ".join(f"{m} {v:.4g}" for m, v in sorted(y.items(), key=lambda t: t[1])[:26]))
def main(s):
    X = state(s); d = X["d"]; R, z = bb(s, ["R:packed:64"], "a_" + s, brute=1, reffile=os.path.join(a.data, s + ".ref"))
    if not R: return
    L = 8 * R[0]["row_bytes_per_box"]; X.update(L=L, S4=max(d, round(L / 4)), S2=round(L / 2)); add(s, R, z); ans = z["R:packed:64"][:, 6]; arrays[s + "|answers"] = ans.astype(np.int32); S2, S4 = X["S2"], X["S4"]; res["budgets"][s] = {"L": round(L, 2), "L/4": S4, "L/2": S2}
    if "answers_test" in X["F"]: k = int((ans.astype(np.int64) != np.array(X["F"]["answers_test"])).sum()); res["facts"][s]["answers_that_differ_from_the_loader"] = k; say(s, "queries whose answer size differs from the loader's own count:", k)
    say(f"{s}: {X['n']} boxes, {len(ans)} test queries, L = {L:.1f} bits per box, L/2 = {S2}, L/4 = {S4}"); ref = dict(reffile=os.path.join(a.data, s + ".ref"))
    add(s, *bb(s, [OURS(S2), OURS(S4)], "o_" + s, **ref)); save()
    for t in ORD: add(s, *bb(s, [K(m, S, t) for S in (S2, S4) for m in MAIN], f"r{t}_{s}", **ref)); save()
    table(s); bare(s, ref); table(s)
def sample(s):
    """about one million boxes, evenly spaced, with the same log and the first eight test queries"""
    X = ST[s]; n, d, step = X["n"], X["d"], -(-X["n"] // (20_000 if SMALL else 1_000_000)); m = np.memmap(os.path.join(a.data, s + ".box"), np.float32, "r", 16, (n, 2 * d))[::step]; t = os.path.join(a.data, s + "_s")
    with open(t + ".box", "wb") as f: np.array([len(m), d], np.int64).tofile(f); [np.asarray(m[i:i + (1 << 18)]).tofile(f) for i in range(0, len(m), 1 << 18)]
    if not os.path.exists(t + ".tr"): os.link(os.path.join(a.data, s + ".tr"), t + ".tr")
    raw = open(os.path.join(a.data, s + ".te"), "rb").read(16 + 8 * (1 + 9 * d)); open(t + ".te", "wb").write(struct.pack("<qq", min(8, (len(raw) - 16) // (1 + 9 * d)), d) + raw[16:]); return s + "_s", step
def bare(s, ref, budgets=None):
    """without codes: the memory of ours as directory and page cache that the log has filled"""
    X = ST[s]; Ss = [S for S in budgets or (X["S2"], X["S4"]) if OURS(S) in X["by"]]; own_dir = X["by"]["R:packed:64"]["dir_bytes_per_box"]; mem = {S: X["by"][OURS(S)]["mem_bytes_per_box"] for S in Ss}; names = res["budgets"][s].setdefault("bare", {}); par = max(1, min(4, a.threads // 2)); big = X["n"] > (5_000 if SMALL else 2_000_000)
    for S in Ss: names.setdefault(str(S), {})["tree"] = f"R:packed:64:{max(.01, mem[S] - own_dir):.3f}"; names[str(S)]["memory_bits"] = round(8 * mem[S], 2)
    add(s, *bb(s, [names[str(S)]["tree"] for S in Ss], f"c{len(names)}_{s}", **ref)); kit = {(m, S): f"K:{m}:{mem[S]:.3f}" for S in Ss for m in KIT} if budgets is None else {}; zone = {S: f"Z:zone:{mem[S]:.3f}" for S in Ss}; save()
    if big and budgets is None:                                                              # settings on the sample, both kinds side by side; the code of the kit has one thread
        ss, step = sample(s); say(f"{s}: settings of the block index and of the published methods on every {step}-th box")
        with ThreadPoolExecutor(1 + par) as ex:
            jz = ex.submit(bb, ss, list(zone.values()), "zs_" + s); jk = {k: ex.submit(bb, ss, [m], f"ks{i}_{s}") for i, (k, m) in enumerate(kit.items())}; R, _ = jz.result(); found = {r["method"]: r["kept"] for r in R}; X["zone"] = {S: found.get(zone[S], "cols:128:R") for S in Ss}; kit = {k: kit[k] + ":" + j.result()[0][0]["kept"].strip() for k, j in jk.items() if j.result()[0]}
        res["zone"][s] = {str(S): v for S, v in X["zone"].items()}; res["kit"][s] = {f"{m} {S}": x for (m, S), x in kit.items()}; say(s, "chosen on the sample:", X["zone"], list(kit.values()))
    if big: ref_zone = X.get("zone", {}); S_ = X["S2"]; zone = {S: f"{zone[S]}:{(ref_zone.get(S) or ref_zone[S_]).split(':')[0]}:0:{(ref_zone.get(S) or ref_zone[S_]).split(':')[2]}" for S in Ss}       # layout and order from the sample, group size by the log on all boxes
    if budgets is None: kit["colscan8", X["S2"]] = f"K:colscan8:{2 * X['d'] + mem[X['S2']]:.3f}" if X["S2"] in mem else ""
    with ThreadPoolExecutor(1 + par) as ex:
        jz = ex.submit(bb, s, list(zone.values()), f"z{len(names)}_{s}", **ref); jk = {k: ex.submit(bb, s, [m], f"k{i}_{s}", **ref) for i, (k, m) in enumerate(kit.items()) if m}; add(s, *jz.result())
        for S in Ss: names[str(S)]["zone"] = zone[S]
        for (m, S), j in jk.items():
            R, z = j.result(); add(s, R, z)
            if R: names[str(S)].setdefault("kit", {})[m] = R[0]["method"]
    save()
def refs(s): return dict(reffile=os.path.join(a.data, s + ".ref"))
def parts(s): X = ST[s]; add(s, *bb(s, [K(m, S, t) for t, m in PARTS for S in (X["S2"], X["S4"])], "p_" + s, **refs(s)))
def codes(s):
    """the first part of main: packed size, ours, and equal bits and the two weights per dimension in the three orders at both main budgets (the same calls in the same order, so that the settings are the same)"""
    X = state(s); d = X["d"]; R, z = bb(s, ["R:packed:64"], "a_" + s, brute=1, reffile=os.path.join(a.data, s + ".ref"))
    if not R: return
    L = 8 * R[0]["row_bytes_per_box"]; X.update(L=L, S4=max(d, round(L / 4)), S2=round(L / 2)); add(s, R, z); S2, S4 = X["S2"], X["S4"]; res["budgets"][s] = {"L": round(L, 2), "L/4": S4, "L/2": S2}; say(f"{s}: {X['n']} boxes, L = {L:.1f} bits per box, L/2 = {S2}, L/4 = {S4}")
    for t in ORD: add(s, *bb(s, [K(m, S, t) for S in (S2, S4) for m in MAIN], f"r{t}_{s}", **refs(s))); save()
def orders(s):
    """equal bits and the two weights per dimension in all three orders at the other budgets of Fig. 3 (PLAN_R5.md)"""
    X = ST[s]; new = [S for S in dict.fromkeys(max(X["d"], round(X["L"] * x)) for x in FR) if S not in (X["S2"], X["S4"])]; res["budgets"][s]["curve"] = new
    for t in ORD: add(s, *bb(s, [K(m, S, t) for S in new for m in MAIN], f"q{t}_{s}", **refs(s))); save()
def older(s): X = ST[s]; add(s, *bb(s, [K(m, X["S2"], t) for t in ("H", "R") for m in MORE], "m_" + s, **refs(s))); table(s)
def curve(s):
    X = ST[s]; e, w = best(X, X["S2"], ("eqv",)), best(X, X["S2"], ("rot2", "col2")); f = lambda m, S: ":".join([*m.split(":")[:2], str(S), "b"]); new = [S for S in dict.fromkeys(max(X["d"], round(X["L"] * x)) for x in FR) if S not in (X["S2"], X["S4"])]; res["budgets"][s].update(curve=new, equal=e, weight=w)
    if not e or not w: return
    add(s, *bb(s, [OURS(S) for S in (new[2], new[1], new[3], new[0], *new[4:])], "u_" + s, **refs(s))); Q = [f(m, S) for m in (e, w) for S in new]; Q.sort(key=lambda m: m[0]); add(s, *bb(s, Q, "v_" + s, **refs(s))); bare(s, refs(s), [S for S in new if OURS(S) in X["by"]])
def floors(s): X = ST[s]; M = [m for S in (X["S2"], X["S4"]) for m in (OURS(S), best(X, S, ("eqv",)), best(X, S, ("rot2", "col2"))) if m]; R, _ = bb(s, [m[:-2] for m in M], "f_" + s, cert=1, prof=0, **refs(s)); res.setdefault("floors", {})[s] = [{k: r.get(k) for k in ("method", "bits_per_box", "open", "open_sides", "first_sides", "floor_sides", "floor_all_codes", "floor_with_sorted", "wrong")} for r in R]
def dt(d): return np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))])
def rq(p): d = int(np.fromfile(p, "<i8", 2)[1]); return np.fromfile(p, dt(d), offset=16)
def wq(p, q):
    with open(p, "wb") as f: np.array([len(q), q["has"].shape[1]], "<i8").tofile(f); q.tofile(f)
def thin(s, step):
    """every step-th test query (GBIF: requests in the order of the log, all pages of the log stay in the test)"""
    F = json.load(open(os.path.join(a.data, s + ".json"))); q = rq(os.path.join(a.data, s + ".te"))
    if len(q) != F["test"]: return
    os.rename(os.path.join(a.data, s + ".te"), os.path.join(a.data, s + "_all.te")); wq(os.path.join(a.data, s + ".te"), q[::step]); F["groups_all"] = F["groups_test"]
    for k in ("answers_test", "groups_test", "ndims_test", "seen_test"): F[k] = F[k][::step]
    F["test_all"], F["test"] = F["test"], len(q[::step]); json.dump(F, open(os.path.join(a.data, s + ".json"), "w")); say(f"{s}: every {step}-th test query, {F['test']} of {F['test_all']}, {len(set(F['groups_test']))} units")
def years(s):
    """the test requests fall into two halves by every other page of the log; an index learns from the requests of the other half (all of them, same years) and is asked the requests of this half"""
    X = ST[s]; full = os.path.join(a.data, s + "_all.te"); T = rq(full if os.path.exists(full) else os.path.join(a.data, s + ".te")); U = np.array(X["F"].get("groups_all", X["F"]["groups_test"])); te, un = rq(os.path.join(a.data, s + ".te")), X["unit"]; pg = list(dict.fromkeys(U.tolist())); hf = lambda u: np.array([pg.index(x) % 2 for x in u])
    for h in (0, 1):
        i = np.flatnonzero(hf(un) == h); wq(os.path.join(a.data, f"y{h}.te"), te[i]); wq(os.path.join(a.data, f"y{h}.tr"), T[hf(U) != h]); R, z = bb(s, [x for S in (X["S2"], X["S4"]) for x in (OURS(S), K("auto", S, "H"))], f"y{h}_{s}", te=os.path.join(a.data, f"y{h}.te"), tr=os.path.join(a.data, f"y{h}.tr"), log=f"year{h}"); res["years"][str(h)] = R; arrays[f"{s}|years{h}|which"] = i.astype(np.int32); res["facts"][s][f"years{h}"] = [len(i), int((hf(U) != h).sum())]
        for m, v in z.items(): [arrays.__setitem__(f"{s}|years{h}|{m}|{nm}", v[:, c].astype(np.int32)) for nm, c in CODE]
        save()
def dims(s):
    """the log holds one family of queries only; the test asks the other families in the places that were never logged"""
    X = ST[s]; tr, te = rq(os.path.join(a.data, s + ".tr")), rq(os.path.join(a.data, s + ".te")); sg = lambda q: np.array([bytes((x > 0).astype(np.uint8)).hex() for x in q["has"]]); a1, a2 = sg(tr), sg(te); nm = sorted(set(a1) | set(a2))
    for h, x in enumerate(nm):
        i = np.flatnonzero(a2 != x)
        if not (a1 == x).any() or not len(i): continue
        wq(os.path.join(a.data, f"{s}_d{h}.tr"), tr[a1 == x]); wq(os.path.join(a.data, f"{s}_d{h}.te"), te[i]); R, z = bb(s, [m for S in (X["S2"], X["S4"]) for m in (OURS(S), K("auto", S, "H"))], f"d{h}_{s}", te=os.path.join(a.data, f"{s}_d{h}.te"), tr=os.path.join(a.data, f"{s}_d{h}.tr"), log=f"{s}_dims{h}"); res["dims"].setdefault(s, {})[str(h)] = dict(rows=R, logged=int((a1 == x).sum()), asked=len(i), family=x); arrays[f"{s}|dims{h}|which"] = i.astype(np.int32)
        for m, v in z.items(): [arrays.__setitem__(f"{s}|dims{h}|{m}|{n_}", v[:, c].astype(np.int32)) for n_, c in CODE]
        save()
def growth(s):
    """nested random subsets with a quarter, a sixteenth and a 64th of the boxes (small sets: a half, a quarter, an eighth); same log, same test queries; budgets as shares of the size of each subset"""
    X = ST[s]; n, d = X["n"], X["d"]; B = np.memmap(os.path.join(a.data, s + ".box"), np.float32, "r", 16, (n, 2 * d)); perm = np.random.default_rng(7).permutation(n); e, w = best(X, X["S2"], ("eqv",)), best(X, X["S2"], ("rot2", "col2"))
    for h in ((6, 4, 2) if n > 1_000_000 else (3, 2, 1)):
        m = n >> h; name = f"{s}_g{h}"; ix = np.sort(perm[:m])
        with open(os.path.join(a.data, name + ".box"), "wb") as f: np.array([m, d], np.int64).tofile(f); [np.asarray(B[ix[i:i + (1 << 18)]]).tofile(f) for i in range(0, m, 1 << 18)]
        [os.link(os.path.join(a.data, s + x), os.path.join(a.data, name + x)) for x in (".tr", ".te") if not os.path.exists(os.path.join(a.data, name + x))]; R0, z0 = bb(name, ["R:packed:64"], f"g{h}a_{s}", brute=1, reffile=os.path.join(a.data, name + ".ref"))
        if not R0: return
        L = 8 * R0[0]["row_bytes_per_box"]; Ss = [max(d, round(L * x)) for x in (1 / 8, 1 / 4, 3 / 8, 1 / 2, 3 / 4)]; M = [OURS(S) for S in Ss] + sorted([f"{x.rsplit(':', 2)[0]}:{S}:b" for x in (e, w) for S in Ss]); R, z = bb(name, M, f"g{h}_{s}", **refs(name)); res["growth"].setdefault(s, {})[str(m)] = dict(L=L, budgets=Ss, equal=e, weight=w, rows=R)
        for x, v in z.items(): [arrays.__setitem__(f"{name}|{x}|{nm}", v[:, c].astype(np.int32)) for nm, c in CODE if nm in ("rpages", "cpages")]
        save()
def growthall(s):
    """growth with equal bits and the two weights per dimension in all three orders, on the same parts of a small set (a half, a quarter, an eighth) at the same budgets (PLAN_R5b.md)"""
    X = ST[s]; n, d = X["n"], X["d"]; B = np.memmap(os.path.join(a.data, s + ".box"), np.float32, "r", 16, (n, 2 * d)); perm = np.random.default_rng(7).permutation(n)
    for h in ((6, 4, 2) if n > 1_000_000 else (3, 2, 1)):
        m = n >> h; name = f"{s}_g{h}"; ix = np.sort(perm[:m])
        with open(os.path.join(a.data, name + ".box"), "wb") as f: np.array([m, d], np.int64).tofile(f); [np.asarray(B[ix[i:i + (1 << 18)]]).tofile(f) for i in range(0, m, 1 << 18)]
        [os.link(os.path.join(a.data, s + x), os.path.join(a.data, name + x)) for x in (".tr", ".te") if not os.path.exists(os.path.join(a.data, name + x))]; R0, z0 = bb(name, ["R:packed:64"], f"g{h}a_{s}", brute=1, reffile=os.path.join(a.data, name + ".ref"))
        if not R0: return
        L = 8 * R0[0]["row_bytes_per_box"]; Ss = [max(d, round(L * x)) for x in (1 / 8, 1 / 4, 3 / 8, 1 / 2, 3 / 4)]; M = [OURS(S) for S in Ss] + sorted([f"{t}:{r}:{S}:b" for t in ORD for r in MAIN for S in Ss]); R, z = bb(name, M, f"g{h}_{s}", **refs(name)); res["growth"].setdefault(s, {})[str(m)] = dict(L=L, budgets=Ss, rows=R)
        for x, v in z.items(): [arrays.__setitem__(f"{name}|{x}|{nm}", v[:, c].astype(np.int32)) for nm, c in CODE if nm in ("rpages", "cpages")]
        save()
def make(name, d, spread, skew, kind, n, seed=11, nq=400):
    """synthetic boxes in 50 clusters; 12 templates of three limited dimensions; the generator of BOX-06c with fewer boxes and queries"""
    g = np.random.default_rng(seed); k = 50; cen = g.random((k, d)); sd = np.exp(g.uniform(np.log(.01), np.log(.2), (k, d))); w = g.dirichlet(np.ones(k)); c = g.choice(k, n, p=w); x = np.clip(cen[c] + sd[c] * g.standard_normal((n, d)), 0, 1); u = g.random(n) < .2; x[u] = g.random((int(u.sum()), d)); med = np.exp(g.uniform(np.log(.002), np.log(.02), d)); e = med * np.exp(spread * g.standard_normal((n, d))); lo = np.clip(x - e / 2, 0, 1).astype(np.float32); hi = np.maximum(np.clip(x + e / 2, 0, 1).astype(np.float32), lo); P = lambda e_: os.path.join(a.data, name + e_)
    with open(P(".box"), "wb") as f: np.array([n, d], "<i8").tofile(f); np.concatenate([lo, hi], 1).tofile(f)
    p = 1 / np.arange(1, d + 1) ** skew; p = p[g.permutation(d)]; p /= p.sum(); tm = [(g.choice(d, min(d, 3), replace=False, p=p), np.exp(g.uniform(np.log(.02), np.log(.3), min(d, 3)))) for _ in range(12)]
    for e2, m, sd2 in ((".tr", 256, 1), (".te", nq, 2)):
        h = np.random.default_rng(seed * 100 + sd2); q = np.zeros(m, dt(d))
        for i in range(m):
            D, W = tm[int(h.integers(len(tm)))]; j = int(h.integers(n)); q["pred"][i] = dict(intersects=0, contained=1, contains=2)[kind]; q["has"][i][D] = 3; mid = (lo[j, D].astype(float) + hi[j, D]) / 2
            if kind == "contains": q["a"][i][D] = q["b"][i][D] = mid
            else: s = W * np.exp(.5 * h.standard_normal(len(D))); lo2 = mid - s * h.random(len(D)); q["a"][i][D], q["b"][i][D] = np.maximum(lo2, 0), np.minimum(lo2 + s, 1)
        wq(P(e2), q)
def ends(_):
    global TB
    TB = "1024"; n = 20_000 if SMALL else 1_000_000; base = dict(d=8, spread=1.0, skew=1.0, kind="intersects"); sweeps = [("dimensions", "d", (4, 8, 16, 32)), ("spread of the box sizes (standard deviation of the logarithm)", "spread", (0.0, 1.0, 2.0, 3.0)), ("how unequally dimensions are asked (Zipf exponent)", "skew", (0.0, 1.0, 2.0, 3.0)), ("predicate", "kind", ("intersects", "contained", "contains"))]; done = {}
    for title, key, vals in sweeps:
        for v in vals:
            c = dict(base, **{key: v}); k = json.dumps(c, sort_keys=True)
            if k not in done:
                nm = f"syn{len(done)}"
                if left() < 30: say("no time left for", title, v); return
                make(nm, n=n * 8 // max(8, c["d"]), **c); ref = refs(nm); R0, z0 = bb(nm, ["R:packed:64"], "e0_" + nm, brute=1, **ref)
                if not R0: return
                L = 8 * R0[0]["row_bytes_per_box"]; S4 = max(c["d"], round(L / 4)); M = [OURS(S4)] + [K(m, S4, t) for t in ORD for m in MAIN]; R, z = bb(nm, M, "e1_" + nm, **ref); done[k] = nm; res["sets"][nm] = R0 + R; res["facts"][nm] = dict(c, n=R0[0]["n"], L=L, S4=S4, answers=R0[0]["answers"]); arrays[nm + "|answers"] = z0["R:packed:64"][:, 6].astype(np.int32)
                for m, x in z.items(): [arrays.__setitem__(f"{nm}|{m}|{n_}", x[:, i].astype(np.int32)) for n_, i in CODE if n_ in ("rpages", "cpages")]
            res["ends"].append(dict(sweep=title, value=v, set=done[k])); save()
for step in [x for x in a.plan.split(",") if x]:
    st, s = step.split(":")[:2]; t0 = time.time()
    if st == "thin": thin(s, int(step.split(":")[2])); continue
    if left() < 20 or (st not in ("main", "codes", "ends") and "S2" not in ST.get(s, {})): say("SKIPPED", step, f"{left():.0f} s left"); res["stages"].append([step, "skipped", round(time.time() - T0)]); save(); continue
    say("==", step, f"{left():.0f} s left")
    try: globals()[st](s); res["stages"].append([step, round(time.time() - t0), round(time.time() - T0)])
    except Exception as x: import traceback; traceback.print_exc(); res["failed"].append([step, repr(x)[:300]]); res["stages"].append([step, "failed", round(time.time() - T0)])
    save()
bad = {s: sum(r.get("wrong", 0) for r in R) for s, R in res["sets"].items()}; res["wrong"] = bad; save(); say("wrong answers per set, all methods and queries:", bad); say("stages:", res["stages"]); say("stopped by the limit:", res["stopped"], "failed:", res["failed"]); say("done")
