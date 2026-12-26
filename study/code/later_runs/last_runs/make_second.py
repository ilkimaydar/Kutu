"""The second sample of GBIF requests (plan: PLAN_S3.md; runs BOX-S3_second_sample and BOX-S3b_whole, joined by merge_s3.py). Writes results/second.csv (numbers of the text) and results/second_rows.csv (rows of Table S9); make_numbers.py reads both.
Ratios of means and 95 percent intervals as in eval_s3.py: 10,000 samples of whole calendar weeks, seed 1. Every ratio that stands in its table eval.csv is compared with it here. Ours takes the page form that the log chose, a rival the better one on the test requests.
Run: python3 -B make_second.py RESULTS OUT; evaluate.sh does it."""
import csv, json, os, re
import numpy as np
import sys; import gbif_sizes
D, OUT = sys.argv[1:3]; J = json.load(open(f"{D}/result.json")); W, Z = np.load(f"{D}/weekly.npz"), np.load(f"{D}/per_query.npz"); W, Z = {k: W[k] for k in W.files}, {k: Z[k] for k in Z.files}
E = {(r["set"], r["size"], r["measure"], r["ours"], r["against"]): r for r in csv.DictReader(open(f"{OUT}/second_eval.csv"))}; SIZE = dict(zip(gbif_sizes.second(D), (("1/8", "eighth"), ("1/4", "quarter"), ("1/2", "half")))); WEIGHT = ("rot2", "col2"); OLDER = ("eqs", "iq", "asym", "atree", "var", "rotem", "all", "epr"); q, rows, KEEP = [], [], {}
def boot(x, y):
    U = len(x)
    if U not in KEEP: KEEP[U] = np.random.default_rng(1).multinomial(U, np.full(U, 1 / U), size=10000)
    r = (KEEP[U] @ x) / np.maximum(KEEP[U] @ y, 1e-9); return float(x.sum() / max(y.sum(), 1e-9)), float(np.quantile(r, .025)), float(np.quantile(r, .975))
def key(name, v, rnd, unit=""): q.append(dict(key="second." + name, value=v, round=rnd, unit=unit, status="final"))
def three(name, t, rnd=".2f"): [key(name + e, x, rnd) for e, x in zip(("", "_ci_lo", "_ci_hi"), t)]
for s, pre in (("gbifA", ""), ("gbifB", "before_")):
    kept = {r["method"] + r.get("mark", ""): r["kept"] for r in J["sets"][s]}; n = int(W[s + "|requests"].sum()); ix = np.unique(Z[s + "|week"], return_inverse=True)[1]; U = ix.max() + 1; lim = Z[s + "|limited"]; w = lambda k: W[f"{s}|{k}"].astype(float)
    own = lambda t, b, me="pages", rule="auto", mark="": f"{t}:{rule}:{b}:b{mark}|{'c' if kept[f'{t}:{rule}:{b}:b{mark}'].startswith('cols') else 'r'}{me}"
    low = lambda ks: min((k for k in ks if f"{s}|{k}" in W), key=lambda k: w(k).sum()); rule = lambda b, rs, me="pages", mark="": low([f"{t}:{r}:{b}:b{mark}|{f}{me}" for t in "BHR" for r in rs for f in "rc"]); none = lambda b, me="pages", mark="": low([f"{k}:{b}{mark}|{me}" for k in ("tree", "zone")])
    one = lambda k: Z[f"{s}|{k}5"] / 5 if f"{s}|{k}5" in Z else Z[f"{s}|{k}"].astype(float)
    def ratio(a, b, *known):
        t = boot(w(a), w(b))
        if known: e = E[(s,) + known]; assert all(abs(float(e[k]) - x) < 1e-9 * max(1, x) for k, x in zip(("ratio", "low", "high"), t)), known
        return t
    for b, (share, name) in SIZE.items():
        every = ("eqv",) + WEIGHT + (OLDER if share == "1/2" else ()); P, H, C, B = own("P", b), own("H", b), rule(b, every), none(b); mean = lambda k: w(k).sum() / n
        r = dict(sample="Main test" if s == "gbifA" else "A year earlier", share=share, equal=mean(rule(b, ("eqv",))), code=mean(rule(b, WEIGHT)), crtree=mean(f"crtree:{b}|pages"), blocks=mean(f"qdtree:{b}|pages"), zonemaps=mean(f"zonemap:{b}|pages"), bare=mean(B), ours=mean(P), hilbert=mean(H))
        for col, a, k, who, what in (("over_code", P, C, "price", "best other rule"), ("over_bare", P, B, "price", "no codes"), ("curve_code", H, C, "curve", "best other rule"), ("curve_bare", H, B, "curve", "no codes")): t = ratio(a, k, share, "pages", who, what); r.update({col: t[0], col + "_low": t[1], col + "_high": t[2]}); three(f"{pre}{ {'over_code': 'other', 'over_bare': 'bare', 'curve_code': 'curve_other', 'curve_bare': 'curve_bare'}[col]}_{name}", t)
        rows.append(dict(r, status="final")); three(f"{pre}crtree_{name}", ratio(P, f"crtree:{b}|pages", share, "pages", "price", "CR-tree")); three(f"{pre}zonemaps_{name}", ratio(P, f"zonemap:{b}|pages", share, "pages", "price", "zone maps")); three(f"{pre}price_curve_{name}", ratio(P, H)); x, y = one(P), one(B); key(f"{pre}more_{name}", 100 * float((y < x - 1e-6).mean()), ".0f", "percent"); key(f"{pre}fewer_{name}", 100 * float((x < y - 1e-6).mean()), ".0f", "percent")
        for h, i in (("one", lim == 1), ("four", lim >= 4)): three(f"{pre}{h}_{name}", boot(np.bincount(ix[i], x[i], U), np.bincount(ix[i], y[i], U)))
        for a, t_ in (("ops_other", ratio(own("P", b, "near"), rule(b, every, "near"), share, "read operations", "price", "best other rule")), ("ops_bare", ratio(own("P", b, "near"), none(b, "near"), share, "read operations", "price", "no codes")), ("ops_curve_other", ratio(own("H", b, "near"), rule(b, every, "near"), share, "read operations", "curve", "best other rule")), ("ops_curve_bare", ratio(own("H", b, "near"), none(b, "near"), share, "read operations", "curve", "no codes")), ("ops_order", ratio(own("P", b, "near"), own("H", b, "near")))): three(f"{pre}{a}_{name}", t_)
        if s == "gbifA": three(f"count_{name}", ratio(own("H", b, rule="autou"), low([f"H:col2:{b}:b|{f}pages" for f in "rc"]), share, "pages", "curve alone", "learned weight, same blocks"))
        if s == "gbifA" and f"zone:{b} whole log" in {f"zone:{r_['size']}{r_['mark']}" for r_ in J["sets"][s] if r_.get("mark") and r_["method"].startswith("Z:")}:
            m = " whole log"; three(f"whole_self_{name}", ratio(own("P", b, mark=m), P, share, "pages", "price, whole log", "ours from 2,048 logged requests")); three(f"whole_bare_{name}", ratio(own("P", b, mark=m), none(b, mark=m), share, "pages", "price, whole log", "no codes, whole log")); three(f"whole_other_{name}", ratio(own("P", b, mark=m), rule(b, ("col2",), mark=m), share, "pages", "price, whole log", "learned weight from the whole log")); three(f"whole_curve_bare_{name}", ratio(own("H", b, mark=m), none(b, mark=m), share, "pages", "curve, whole log", "no codes, whole log"))
    if s == "gbifA":
        L = J["facts"][s]["left_out"]; key("absent", sum(L[k]["taxon: absent"] for k in ("logged", "asked")), ",d", "requests"); key("drawn", sum(L[k]["used"] + L[k]["taxon: absent"] for k in ("logged", "asked")), ",d", "requests"); key("past", J["facts"][s]["train"], ",d", "requests"); key("test", n, ",d", "requests"); key("one_requests", int((lim == 1).sum()), ",d", "requests"); key("four_requests", int((lim >= 4).sum()), ",d", "requests"); key("weeks", int(U), "d", "weeks")
    else: key("before_past", J["facts"][s]["train"], ",d", "requests")
with open(os.path.join(OUT, "second_all.csv"), "w", newline="") as h: c = csv.DictWriter(h, list(q[0])); c.writeheader(); c.writerows(q)
for name, r in (("second_rows.csv", rows),):
    with open(os.path.join(OUT, name), "w", newline="") as h: c = csv.DictWriter(h, list(r[0])); c.writeheader(); c.writerows(r)
print(len(q), "numbers,", len(rows), "rows of Table S9; whole log:", "yes" if any("whole" in r["key"] for r in q) else "NOT YET")
