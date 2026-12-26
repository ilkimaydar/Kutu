"""Second count of eval_returning.py with other lines of code: plain Python, other random numbers, the second sample matched from its end. usage: recount_returning.py EVAL.csv"""
import csv, datetime, gzip, json, lzma, math, os, random, statistics, sys
import numpy as np
L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..") + "/"; E = {(r["part"], r["sample"], r["bits"], r["group"], r["measure"]): r for r in csv.DictReader(open(sys.argv[1]))}; J1 = L + "code/"; bad = []; n = 0; big = 0.0
place = lambda b: ((json.dumps(b["taxon"]),) if "taxon" in b else (None,)) + ((json.dumps((b.get("lon"), b.get("lat"))),) if ("lon" in b or "lat" in b) else (None,))
def back(log, test):
    T, G = set(), set()
    for b in log: x, y = place(b); x and T.add(x); y and G.add(y)
    return [bool((place(b)[0] in T and place(b)[0]) or (place(b)[1] in G and place(b)[1])) for b in test]
def compare(part, sample, bits, what, units, flag, p, h):
    global n, big
    for g, want in (("returning", True), ("others", False)):
        q = [i for i in range(len(p)) if flag[i] is want]; a, b = {}, {}
        for i in q: a[units[i]] = a.get(units[i], 0.0) + float(p[i]); b[units[i]] = b.get(units[i], 0.0) + float(h[i])
        U = sorted(set(units)); r = sum(a.values()) / sum(b.values()); R = random.Random(11); c = []
        for _ in range(3000): d = [U[int(R.random() * len(U))] for _ in U]; y = sum(b.get(u, 0.0) for u in d); c.append(sum(a.get(u, 0.0) for u in d) / y if y else 0.0)
        c.sort(); lo, hi = c[75], c[2924]; e = E[(part, sample, str(bits), g, what)]; n += 1; big = max(big, abs(r - float(e["ratio"]))); v = "clearly below" if hi < 1 else "clearly above" if lo > 1 else "not clear"
        if abs(r - float(e["ratio"])) > 1e-6 * max(1, r) and sample == "first" or abs(r - float(e["ratio"])) > .01 or v != e["verdict"] or int(e["requests"]) != len(q) and sample == "first": bad.append((part, sample, bits, g, what, round(r, 4), round(lo, 3), round(hi, 3), e["ratio"][:7], e["low"][:6], e["high"][:6], e["verdict"]))
        if what in ("time (ms)", "read operations"): print(f"{part} {sample} {bits} {g:9s} {len(q):5d} {what:16s} {r:.3f} [{lo:.3f}, {hi:.3f}]")
Q = json.load(gzip.open(J1 + "gbif_queries.json.gz", "rt"))["queries"]; k = round(len(Q) * .3); f = back([r[4] for r in Q[:k]], [r[4] for r in Q[k:]]); z = np.load(L + "results/R2x/gbif50/per_query.npz"); ix = z["index"].tolist(); un = [Q[k + i][2] for i in ix]; fl = [f[i] for i in ix]
for w, c, d in (("time (ms)", "us", 1000), ("read operations", "requests", 1), ("pages", "pages", 1)): compare("A", "first", 53, w, un, fl, [v / d for v in z["P:auto:53:c|" + c].tolist()], [v / d for v in z["H:auto:53:c|" + c].tolist()])
sl = {}
for o in "PH":
    X = [(t / 1000, r) for t, r in zip(z[o + ":auto:53:c|us"].tolist(), z[o + ":auto:53:c|requests"].tolist())]; Y = [x for x in X if 1 <= x[1] <= 40]; s = statistics.median((b[0] - a[0]) / (b[1] - a[1]) for i, a in enumerate(Y) for b in Y[i + 1:] if a[1] != b[1]); sl[o] = [(x[0] if x[1] == 0 else max(0.0, x[0] - s * x[1]), x[1]) for x in X]; print("slope", o, round(s, 3))
for g, want in (("returning", True), ("others", False)): q = [i for i in range(300) if fl[i] is want]; m = {o: [statistics.fmean(sl[o][i][j] for i in q) for j in (0, 1)] for o in "PH"}; star = (m["P"][0] - m["H"][0]) / (m["H"][1] - m["P"][1]); e = E[("B", "first", "53", g, "change point (ms per read operation)")]; n += 1; print(f"B {g}: change point {star:.3f}, evaluation {float(e['ratio']):.3f}"); abs(star - float(e["ratio"])) > 1e-3 and bad.append(("B", g, star, e["ratio"]))
A = np.load(L + "results/S1a/per_query.npz"); kept = {r["method"]: r["kept"] for r in json.load(open(L + "results/S1a/result.json"))["sets"]["gbif8"] if "kept" in r}; col = lambda Z, s, m, w, K: Z[f"{s}|{m}|{'c' if K[m].startswith('cols') else 'r'}{w}"].tolist()
for b in (22, 43): [compare("C", "first", b, n_, [Q[k + 3 * i][2] for i in range(983)], [f[3 * i] for i in range(983)], col(A, "gbif8", f"P:auto:{b}:b", w, kept), col(A, "gbif8", f"H:auto:{b}:b", w, kept)) for n_, w in (("read operations", "near"), ("pages", "pages"))]
D = [r for x in ("later_runs/last_runs/second_sample/requests.json.xz",) for r in json.loads(lzma.open(J1 + x).read())["requests"] if r[2] == -1]; B = np.load(L + "results/second_sample/per_query.npz"); monday = lambda t: (datetime.date.fromisoformat(t[:10]) - datetime.date(1970, 1, 1)).days + 3
def used(w, s):
    pool = sorted((r for r in D if r[0] == w), key=lambda r: (r[3], r[1])); out = []; want = list(zip(B[s + "|week"].tolist(), B[s + "|limited"].tolist(), B[s + "|delivered"].tolist()))
    while want: r = pool.pop(); (monday(r[3]) // 7, len(r[5]), r[4]) == want[-1] and (out.append(r), want.pop())
    return out[::-1]
lg, te = used("logged", "gbifB"), used("asked", "gbifA"); f2 = back([r[5] for r in lg], [r[5] for r in te]); wk = B["gbifA|week"].tolist(); kept = {r["method"]: r["kept"] for r in json.load(open(L + "results/second_sample/result.json"))["sets"]["gbifA"] if "kept" in r}
odd = [r for r, a, b in zip(te, B["gbifA|logged"].tolist(), f2) if a and not b]; print("whole box logged, not returning by the rule:", len(odd), "| of these without taxon and region:", sum(place(r[5]) == (None, None) for r in odd))
for b in (11, 22, 43): [compare("C", "second", b, n_, wk, f2, col(B, "gbifA", f"P:auto:{b}:b", w, kept), col(B, "gbifA", f"H:auto:{b}:b", w, kept)) for n_, w in (("read operations", "near"), ("pages", "pages"))]
print(n, "numbers counted again, largest difference of a ratio", round(big, 5), "| other values or verdicts:", bad or "none"); print("RECOUNT:", "PASS" if not bad else "LOOK")
