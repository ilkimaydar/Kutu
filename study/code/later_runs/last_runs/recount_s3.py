"""Second count of the main numbers of BOX-S3_second_sample, written on its own (no line of eval_s3.py is used): plain loops over the pages per request, other random numbers, another way to draw the samples.
usage: recount_s3.py FOLDER EVAL.csv      Compares means with the numbers that the programs printed (result.json), weekly sums with sums over the single requests, and ratios, intervals and shares with EVAL.csv."""
import collections, csv, json, random, re, sys
import numpy as np
import gbif_sizes
folder, table = sys.argv[1:3]; q = np.load(folder + "/per_query.npz"); wk = np.load(folder + "/weekly.npz"); info = json.load(open(folder + "/result.json")); bad = []
def check(ok, *what):
    print("PASS" if ok else "FAIL", *what)
    if not ok: bad.append(what)
rows = {}
for name, lst in info["sets"].items():
    for r in lst: rows[name, r["method"], r.get("size"), r.get("mark", "")] = r
names = [n for n in ("gbifA", "gbifB") if n in info["sets"]]; out = {}
for s in names:
    week = q[s + "|week"].tolist(); order = sorted(set(week)); per_week = collections.defaultdict(list)
    for i, w in enumerate(week): per_week[w].append(i)
    n = len(week)
    # 1. every array of pages per request against the weekly sums and the printed means
    worst, compared = 0.0, 0
    for k in q.files:
        a, m, nm = (k.split("|") + ["", ""])[:3]
        if a != s or not nm: continue
        v = q[k].astype(float) / (5 if nm.endswith("5") else 1); nm = nm.rstrip("5"); t = wk[f"{s}|{m}|{nm}"]; mine = np.array([sum(v[i] for i in per_week[w]) for w in order]); compared += 1; worst = max(worst, float(np.max(np.abs(t - mine) / np.maximum(1, np.abs(mine)))))
        r = rows.get((s, m, None, "")) or next((x for (a_, _, z, _), x in rows.items() if a_ == s and z is not None and m.split(":")[-1] == str(z) and x["method"].split(":")[0 if m.split(":")[0] in ("tree", "zone") else 1] == {"tree": "R", "zone": "Z"}.get(m.split(":")[0], m.split(":")[0])), None)
        f = {"rpages": "packed_pages", "cpages": "col_pages", "rnear": "packed_near", "cnear": "col_near", "pages": "prof_pages", "near": "near"}[nm]
        if r is None or f not in r: bad.append((k, "no printed mean")); continue
        if abs(r[f] - v.mean()) > 2e-3 * max(1, v.mean()): bad.append((k, "printed", r[f], "mine", v.mean()))
    check(worst < 1e-6 and not bad, s, compared, "arrays: weekly sums and printed means equal the sums over single requests", bad[:3])
    # 2. ratios of the main comparisons, chosen anew
    def pages(m, nm): return q[f"{s}|{m}|{nm}5"].astype(float) / 5 if f"{s}|{m}|{nm}5" in q.files else q[f"{s}|{m}|{nm}"].astype(float)
    rng = random.Random(4711)
    def interval(x, y, times=4000):
        X, Y = [sum(x[i] for i in per_week[w]) for w in order], [sum(y[i] for i in per_week[w]) for w in order]; r = []
        for _ in range(times): d = rng.choices(range(len(order)), k=len(order)); r.append(sum(X[j] for j in d) / max(sum(Y[j] for j in d), 1e-9))
        r.sort(); return sum(X) / max(sum(Y), 1e-9), r[int(.025 * times)], r[int(.975 * times) - 1]
    for bits, size in zip(gbif_sizes.second(folder), ("1/8", "1/4", "1/2")):
        for who, t in (("price", "P"), ("curve", "H")):
            m = f"{t}:auto:{bits}:b"; f = "c" if rows[s, m, None, ""]["kept"].startswith("cols") else "r"; x = pages(m, f + "pages"); cand = {}
            for o in "BHR":
                for r in ("rot2", "col2"):
                    for g in "rc": cand[f"{o}:{r}:{bits}:b|{g}pages"] = pages(f"{o}:{r}:{bits}:b", g + "pages")
            lists = {"best other rule": cand, "no codes": {k: pages(f"{k}:{bits}", "pages") for k in ("tree", "zone")}, "CR-tree": {"crtree": pages(f"crtree:{bits}", "pages")}, "zone maps": {"zonemap": pages(f"zonemap:{bits}", "pages")}}
            for name, c in lists.items(): k = min(c, key=lambda k: float(np.sum(c[k]))); out[s, size, who, name] = (*interval(x, c[k]), float(np.mean(x)), float(np.mean(c[k])), 100 * sum(a < b - 1e-6 for a, b in zip(x, c[k])) / n, 100 * sum(b < a - 1e-6 for a, b in zip(x, c[k])) / n)
E_ = {(r["set"], r["size"], r["ours"], r["against"]): r for r in csv.DictReader(open(table)) if r["measure"] == "pages"}; far = []
for k, v in out.items():
    r = E_[k]; same = abs(float(r["ratio"]) - v[0]) < 1e-9 and abs(float(r["ours_mean"]) - v[3]) < 1e-9 * max(1, v[3]) and abs(float(r["other_mean"]) - v[4]) < 1e-9 * max(1, v[4]); near = all(abs(float(r[a]) / v[i] - 1) < .05 for a, i in (("low", 1), ("high", 2))); side = (float(r["low"]) > 1, float(r["high"]) < 1) == (v[1] > 1, v[2] < 1); sh = not r["ours_fewer"] or (abs(float(r["ours_fewer"]) - v[5]) < 1e-6 and abs(float(r["other_fewer"]) - v[6]) < 1e-6)
    if not (same and near and side and sh): far.append((k, r["ratio"], r["low"], r["high"], v))
check(not far, len(out), "main ratios, intervals (within 5 percent, same side of one) and shares of requests agree with", table, far[:4])
print("RESULT:", "FAIL" if bad else "PASS")
