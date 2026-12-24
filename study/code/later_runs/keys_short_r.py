"""Values for the number keys of the draft from the CSV files of eval_short.py, each with its source row. usage: keys_short.py CSVDIR [OUT.json]    A key whose run is missing is not written and is named."""
import csv, json, os, sys
D = sys.argv[1]; K, MISS = {}, []
def rows(n):
    p = os.path.join(D, n); R = list(csv.DictReader(open(p))) if os.path.exists(p) else []
    for r in R:
        for k, v in r.items():
            try: r[k] = float(v)
            except (TypeError, ValueError): pass
    return R
def put(k, v, unit, src): K[k] = dict(value=v, unit=unit, source=f"results/csv/{src}", status="final") if v is not None and v == v else MISS.append(k) or K.get(k); (K[k] is None) and K.pop(k)
def one(R, **c): r = [x for x in R if all(x.get(k) == v for k, v in c.items())]; return r[0] if r else None
RA, SEL, MEM, PA, FL, NE, NR, SL, CH, CO, CR, CS, EN, BL, ST = (rows(x + ".csv") for x in ("ratios", "selective", "memory", "parts", "floor", "need", "need_ratios", "growth_slopes", "change", "cold", "cold_ratios", "cost", "ends", "by_limited", "sets"))
short = {"GBIF records": "gbif", "Ship tracks": "ships", "Ship windows": "windows", "Gull tracks": "gulls"}; AG = {"equal bits": "equal", "one weight per dimension": "code", "best other code": "other", "no codes": "bare", "best published method": "published", "CR-tree": "crtree", "query-driven blocks": "blocks", "zone maps": "zonemaps", "byte scan": "scan"}
for tag, w in (("L/4", "quarter"), ("L/2", "half")):
    for a, n in AG.items():
        q = [r for r in RA if r["share"] == tag and r["measure"] == "pages" and r["against"] == a]
        for r in q: s = short[r["set"]]; src = f"ratios.csv: {r['set']}, {tag}, pages, {a} ({r['which']})"; put(f"main.{s}.{n}_{w}", r["ratio"], "ratio", src); put(f"main.{s}.{n}_{w}_ci_lo", r["low"], "ratio", src); put(f"main.{s}.{n}_{w}_ci_hi", r["high"], "ratio", src); put(f"main.{s}.{n}_{w}_pages", r["other"], "pages", src)
        if q: put(f"main.{n}_{w}_lo", min(r["ratio"] for r in q), "ratio", f"ratios.csv: smallest over {len(q)} sets, {tag}, {a}"); put(f"main.{n}_{w}_hi", max(r["ratio"] for r in q), "ratio", f"ratios.csv: largest over {len(q)} sets, {tag}, {a}")
    for r in {r["set"]: r for r in RA if r["share"] == tag and r["measure"] == "pages"}.values(): put(f"main.{short[r['set']]}.ours_{w}_pages", r["ours"], "pages", f"ratios.csv: {r['set']}, {tag}, ours")
    for r in SEL:
        if r["share"] == tag: put(f"few.{short[r['set']]}.{AG[r['against']]}_{w}", r["ratio"], "ratio", f"selective.csv: {r['set']}, {tag}, {r['against']}")
    r = one(SEL, set="Ship tracks", share=tag, against="equal bits"); put(f"main.few_{w}", r and r["ratio"], "ratio", f"selective.csv: Ship tracks, {tag}, equal bits"); r = one(RA, set="Ship tracks", share=tag, measure="pages", against="equal bits"); put(f"main.all_{w}", r and r["ratio"], "ratio", f"ratios.csv: Ship tracks, {tag}, equal bits")
    f = "1/" + tag[2:]
    for s, n in short.items():
        for st in ("sides", "corner", "sorted", "blocks"): r = one(PA, set=s, share=f, step=st); r and put(f"parts.{n}.{st}_{w}", r["percent"], "percent", f"parts.csv: {s}, {f}, {st}")
        for ru in ("ours", "equal", "code"): r = one(FL, set=s, share=f, rule=ru); r and r["floor"] and put(f"floor.{n}.{ru}_{w}", r["open_tests"] / r["floor"], "ratio", f"floor.csv: {s}, {f}, {ru}, open_tests / floor")
    for wh, n in (("log of 2015 to 2022 / requests of the test years", "gbif"), ("log of one family, asked with the others / equal bits on a Hilbert curve", "ships_other"), ("right log / equal bits on a Hilbert curve, same queries", "ships_right")):
        for ix, m in (("ours", ""), ("ours on a Hilbert curve", "_hilbert")): r = one(CH, share=f, what=wh, index=ix); r and [put(f"change.{n}{m}_{w}{e}", r[c], "ratio", f"change.csv: {f}, {wh}, {ix}") for e, c in (("", "ratio"), ("_ci_lo", "low"), ("_ci_hi", "high"))]
    for s, n in short.items():
        q = [r for r in MEM if r["set"] == s and r["kind"] == "fetching"]; g = lambda ru: min((r for r in q if r["rule"] == ru), key=lambda r: abs(r["share"] - (.25 if w == "quarter" else .5)), default=None)
        for ru in ("ours", "code", "equal", "bare"): r = g(ru); r and [put(f"fetch.{n}.{ru}_{w}", r["pages"], "pages", f"memory.csv: {s}, fetching, {ru}, share {r['share']:.3f}"), put(f"fetch.{n}.{ru}_{w}_requests", r["requests"], "requests", f"memory.csv: {s}, fetching, {ru}, share {r['share']:.3f}")]
for s, n in short.items():
    for ru in ("ours", "code", "equal", "packed"): r = one(NE, set=s, rule=ru); r and [put(f"need.{n}.{ru}{e}", r[c], "bits", f"need.csv: {s}, {ru}") for e, c in (("", "bits"), ("_ci_lo", "bits_lo"), ("_ci_hi", "bits_hi")) if r.get(c) not in ("", None)]
    for ru in ("equal", "code"): r = one(NR, set=s, against=ru); r and put(f"need.{n}.over_{ru}", r["ratio"], "ratio", f"need_ratios.csv: {s}, {ru}")
    for ru in ("ours", "code", "equal", "packed"): r = one(SL, set=s, rule=ru); r and [put(f"need.{n}.slope_{ru}{e}", r[c], "bits", f"growth_slopes.csv: {s}, {ru}") for e, c in (("", "bits_per_doubling"), ("_ci_lo", "bits_per_doubling_lo"), ("_ci_hi", "bits_per_doubling_hi")) if r.get(c) not in ("", None)]
    r = one(ST, set=s); r and [put(f"sets.{n}.{k}", r[k], u, f"sets.csv: {s}") for k, u in (("packed_bits", "bits"), ("quarter", "bits"), ("half", "bits"), ("test", "count"), ("logged", "count"), ("units", "count"), ("mean_answers", "count"))]
for s, n in (("GBIF, 50 million", "scale50"), ("Ship tracks", "ships"), ("GBIF, 100 million", "scale100")):
    for e in (11.0, 9.0):
        for f, w in (("1/4", "quarter"), ("1/2", "half")):
            for ru in ("ours", "curve", "code", "equal", "tree", "zone", "bare", "best other code"):
                r = one(CO, set=s, engine=e, share=f, rule=ru)
                if r: b = f"cold.{n}.v{int(e)}.{ru.replace(' ', '_')}_{w}"; src = f"cold.csv: {s}, engine {int(e)}, {f}, {ru} ({r['method']})"; [put(b + x, r[c], u, src) for x, c, u in (("_ms", "ms", "ms"), ("_ms_ci_lo", "ms_lo", "ms"), ("_ms_ci_hi", "ms_hi", "ms"), ("_ms_median", "ms_median", "ms"), ("_requests", "requests", "requests"), ("_pages", "pages", "pages"), ("_ratio", "ours_over_this", "ratio"), ("_ratio_ci_lo", "low", "ratio"), ("_ratio_ci_hi", "high", "ratio"), ("_build", "build_seconds", "s"), ("_memory", "memory_bytes_per_box", "bytes"), ("_disk", "disk_bytes_per_box", "bytes")) if r.get(c) not in ("", None)]
    r = one(CO, set=s, engine=11.0, rule="ours"); r and [put(f"cold.{n}.queries", r["queries"], "count", f"cold.csv: {s}"), put(f"cold.{n}.control_ms", r["control_ms"], "ms", f"cold.csv: {s}, control read after the filler")]
for r in EN: k = {"dimensions": "dims", "spread of the box sizes (standard deviation of the logarithm)": "spread", "how unequally dimensions are asked (Zipf exponent)": "skew", "predicate": "relation"}[r["panel"]]; x = r["x"] if isinstance(r["x"], str) else f"{r['x']:g}"; [put(f"ends.{k}.{x}.{n}", r[c], "ratio", f"ends.csv: {r['panel']} = {x}") for n, c in (("over_best", "over_best"), ("over_equal", "over_equal"), ("over_best_ci_lo", "over_best_low"), ("over_best_ci_hi", "over_best_high"))]
json.dump(K, open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(D, "keys.json"), "w"), indent=0); print(len(K), "keys written; without a value:", sorted(set(MISS)))
