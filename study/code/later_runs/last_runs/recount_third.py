"""Third count of BOX-S3_second_sample (2026-12-26), written without a look back into eval_s3.py while writing and without numpy: own reader of the stored arrays, plain loops over single requests, two kinds of intervals.
usage: recount_third.py FOLDER EVAL.csv OUT.json
FOLDER/out holds result.json, per_query.npz (pages per request) and weekly.npz (sums per week). For every main comparison: ratio of the sums, 95 percent interval from 6,000 samples of whole weeks (Python's own random numbers) and from the jackknife over weeks (leave one week out, t value for 52 degrees of freedom).
The best other rule is found anew among ALL rules of the run by the means that the programs printed (result.json), so an older rule that is better would be seen. Then every row of EVAL.csv with the same names is compared."""
import ast, csv, json, math, random, statistics, struct, sys, zipfile
import gbif_sizes
folder, table, target = sys.argv[1:4]
def load(path):
    out = {}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            b = z.read(name); assert b[:6] == b"\x93NUMPY"; h = struct.unpack("<H", b[8:10])[0]; head = ast.literal_eval(b[10:10 + h].decode("latin1")); kind = {"<i4": "i", "<i8": "q", "<f8": "d", "<f4": "f"}[head["descr"]]; assert len(head["shape"]) == 1 and not head["fortran_order"]
            out[name[:-4]] = list(struct.unpack(f"<{head['shape'][0]}{kind}", b[10 + h:]))
    return out
one, week = load(folder + "/per_query.npz"), load(folder + "/weekly.npz"); info = json.load(open(folder + "/result.json")); T52 = 2.0066
class Sums:
    """sums of a method per week"""
    def __init__(self, weeks): self.names = sorted(set(weeks)); self.at = [self.names.index(w) for w in weeks]
    def of(self, v, use=None):
        s = [0.0] * len(self.names)
        for i, w in enumerate(self.at):
            if use is None or use[i]: s[w] += v[i]
        return s
def ratio(a, b, seed):
    A, B = math.fsum(a), math.fsum(b); n = len(a); g = random.Random(seed); d = []
    for _ in range(6000):
        x = y = 0.0
        for _ in range(n): j = int(g.random() * n); x += a[j]; y += b[j]
        d.append(x / y if y else float("inf"))
    d.sort(); r = A / B if B else float("nan"); lo = [(A - x) / (B - y) for x, y in zip(a, b)]; m = math.fsum(lo) / n; se = math.sqrt((n - 1) / n * math.fsum((x - m) ** 2 for x in lo))
    return dict(ratio=r, low=d[149], high=d[5849], jack_low=r - T52 * se, jack_high=r + T52 * se)
SIZE = dict(zip(gbif_sizes.second(folder), ("1/8", "1/4", "1/2"))); res, bad = {}, []
for s in sorted(info["sets"]):
    rows = {}; [rows.setdefault((r["method"], r.get("size"), r.get("mark", "")), r) for r in info["sets"][s]]; W = Sums(one[s + "|week"]); n = len(W.at); lim = one[s + "|limited"]; assert n == info["facts"][s]["test"] and [sum(1 for w in W.at if w == i) for i in range(len(W.names))] == [int(x) for x in week[s + "|requests"]]
    def single(key): return [x / 5 for x in one[f"{s}|{key}5"]] if f"{s}|{key}5" in one else [float(x) for x in one[f"{s}|{key}"]] if f"{s}|{key}" in one else None
    for b, size in SIZE.items():
        for me, f_rule, f_cache in (("pages", {"r": "packed_pages", "c": "col_pages"}, "pages"), ("read operations", {"r": "packed_near", "c": "col_near"}, "near")):
            tail = {"pages": "pages", "read operations": "near"}[me]; best = min(((rows[k][f_rule[p]], k[0], p) for k in rows if k[2] == "" and k[1] is None and k[0].count(":") == 3 and k[0].split(":")[2] == str(b) and not k[0].split(":")[1].startswith("auto") for p in "rc"))      # every other rule, order and page form
            cache = min((week_sum, k) for k in ("tree", "zone") for week_sum in [math.fsum(week[f"{s}|{k}:{b}|{f_cache}"])]); riv = {"best other rule": f"{best[1]}|{best[2]}{tail}", "no codes": f"{cache[1]}:{b}|{f_cache}", "CR-tree": f"crtree:{b}|{f_cache}", "zone maps": f"zonemap:{b}|{f_cache}", "query-driven blocks": f"qdtree:{b}|{f_cache}"}
            mine = {who: f"{t}:auto:{b}:b|{'c' if rows[f'{t}:auto:{b}:b', None, '']['kept'].startswith('cols') else 'r'}{tail}" for who, t in (("price", "P"), ("curve", "H"))}; pairs = [(who, name, mine[who], k) for who in mine for name, k in riv.items()] + [("price", "curve", mine["price"], mine["curve"])]
            if me == "pages": pairs.append(("curve alone", "learned weight, same blocks", f"H:autou:{b}:b|{'c' if rows.get((f'H:autou:{b}:b', None, ''), dict(kept='cols'))['kept'].startswith('cols') else 'r'}{tail}", min((f"H:col2:{b}:b|{p}{tail}" for p in "rc"), key=lambda k: math.fsum(week[f"{s}|{k}"]))))
            for who, name, a, k in pairs:
                if f"{s}|{a}" not in week: continue
                x, y = single(a), single(k); X, Y = (W.of(v) if v else week[f"{s}|{m}"] for v, m in ((x, a), (y, k)))
                for v, m in ((X, a), (Y, k)):
                    if max(abs(p - q) for p, q in zip(v, week[f"{s}|{m}"])) > 1e-6 * max(1, max(v)): bad.append((s, m, "weekly sums"))
                q = dict(ratio(X, Y, f"{s}{size}{me}{who}{name}"), ours_mean=math.fsum(X) / n, other_mean=math.fsum(Y) / n, which=k, own=a, requests=n, weeks=len(W.names))
                if x and y:
                    q.update(ours_fewer=100 * sum(u < v - 1e-6 for u, v in zip(x, y)) / n, other_fewer=100 * sum(v < u - 1e-6 for u, v in zip(x, y)) / n, ours_median=statistics.median(x), other_median=statistics.median(y))
                    if me == "pages" and name in ("no codes", "best other rule"):
                        for h, use in ((1, [l == 1 for l in lim]), (2, [l == 2 for l in lim]), (3, [l == 3 for l in lim]), (4, [l >= 4 for l in lim])): q[f"limits_{h}"] = dict(ratio(W.of(x, use), W.of(y, use), f"{s}{b}{who}{name}{h}"), requests=sum(use))
                res[f"{s} {size} {me} {who} / {name}"] = q
        for who, t in (("price", "P"), ("curve", "H")):                                                   # the whole log in place of 2,048 of its requests (weekly sums only)
            r = rows.get((f"{t}:auto:{b}:b", None, " whole log")); z = [(math.fsum(week[k]), k) for k in (f"{s}|tree:{b} whole log|pages", f"{s}|zone:{b} whole log|pages") if k in week]
            if not r or len(z) < 2: continue
            own = f"{s}|{t}:auto:{b}:b whole log|{'c' if r['kept'].startswith('cols') else 'r'}pages"; rule = min((math.fsum(week[k]), k) for o in "HB" for p in "rc" for k in [f"{s}|{o}:col2:{b}:b whole log|{p}pages"])[1]; first = f"{s}|{t}:auto:{b}:b|{'c' if rows[f'{t}:auto:{b}:b', None, '']['kept'].startswith('cols') else 'r'}pages"
            for name, k in (("ours from 2,048 logged requests", first), ("learned weight from the whole log", rule), ("no codes, whole log", min(z)[1])): res[f"{s} {size} pages {who}, whole log / {name}"] = dict(ratio(week[own], week[k], f"w{s}{size}{who}{name}"), ours_mean=math.fsum(week[own]) / n, other_mean=math.fsum(week[k]) / n, which=k.split("|", 1)[1], own=own, requests=n, weeks=len(W.names))
json.dump(res, open(target, "w"), indent=0); far, seen, jack = [], 0, []
for r in csv.DictReader(open(table)):
    q = res.get(f"{r['set']} {r['size']} {r['measure']} {r['ours']} / {r['against']}")
    if q is None: continue
    seen += 1; ok = abs(float(r["ratio"]) / q["ratio"] - 1) < 1e-9 and abs(float(r["ours_mean"]) / q["ours_mean"] - 1) < 1e-9 and abs(float(r["other_mean"]) / q["other_mean"] - 1) < 1e-9 and r["which"].split(" whole")[0].split("|")[0] == q["which"].split(" whole")[0].split("|")[0]
    ok &= all(abs(float(r[k]) / q[k] - 1) < .05 for k in ("low", "high")) and (float(r["high"]) < 1, float(r["low"]) > 1) == (q["high"] < 1, q["low"] > 1)
    if r.get("ours_fewer") and "ours_fewer" in q: ok &= all(abs(float(r[k]) - q[k]) < 1e-6 for k in ("ours_fewer", "other_fewer", "ours_median", "other_median"))
    if r.get("by_limits") and "limits_1" in q: ok &= all(abs(float(t.split(":")[1].split()[0]) - q[f"limits_{t.split(':')[0].strip()}"]["ratio"]) < .0051 for t in r["by_limits"].split(";"))
    if not ok: far.append((r["set"], r["size"], r["measure"], r["ours"], r["against"], r["ratio"], r["low"], r["high"], q))
    if (q["high"] < 1, q["low"] > 1) != (q["jack_high"] < 1, q["jack_low"] > 1): jack.append(f"{r['set']} {r['size']} {r['measure']} {r['ours']} / {r['against']}: samples [{q['low']:.3f}, {q['high']:.3f}], jackknife [{q['jack_low']:.3f}, {q['jack_high']:.3f}]")
print("PASS" if not bad else "FAIL", "sums over single requests equal the stored weekly sums", bad[:3]); print("PASS" if not far else "FAIL", seen, "rows of the evaluation come out again (ratios, means, rival, shares, medians, limits; intervals within 5 percent and on the same side of one)", far[:3]); print("the jackknife puts", len(jack), "of", seen, "on the other side of one:", *jack, sep="\n  ")
