"""Table of all rules for the supplement: pages per query of every rule at a quarter and at half of the packed size, best order and form on the test queries, and ours. Descriptive, no verdict rests on it.
usage: rules_short.py CSVDIR FOLDER [FOLDER ...]   (uses the classes of eval_short.py on the same folders)"""
import csv, io, os, sys, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, HERE); OUT = sys.argv[1]; tmp = os.path.join(OUT, "again"); argv = sys.argv; sys.argv = ["eval_short.py", tmp, *argv[2:]]
with contextlib.redirect_stdout(io.StringIO()): import eval_short as E
NAMES = dict(eqv="equal bits", asym="one corner finer", eqs="best subset of the sides", all="exact values for a few sides", iq="one number per block (IQ-tree)", atree="edge lengths (A-tree)", var="spread (VA+-file)", rotem="how often asked (Rotem et al., first step)", epr="no log, second corner from the first", rot2="one weight per dimension, how often asked", col2="one weight per dimension, learned"); R = []
for X in E.SETS:
    for tag in E.TAGS:
        o = X.kept("P", "auto", tag, "pages")
        if o is None: continue
        for m, nm in NAMES.items():
            w, y = X.best((m,), tag, "pages")
            if w is None: continue
            t = E.boot(o, y, X.unit); j = X.best((m,), tag, "joined")[1]; R.append(dict(set=X.name, share="1/" + tag[2:], rule=nm, name=m, order_and_form=w.split(":")[0] + " " + w.split(" ")[1], pages=t["other"], requests=float(j.mean()), ours_over_this=t["ratio"], low=t["low"], high=t["high"], units=t["units"], status="final"))
        R.append(dict(set=X.name, share="1/" + tag[2:], rule="our index", name="auto", order_and_form="P", pages=float(o.mean()), requests=float(X.kept("P", "auto", tag, "joined").mean()), ours_over_this=1, low=1, high=1, units="", status="final"))
with open(os.path.join(OUT, "rules.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(R[0]) if R else ["set"]); w.writeheader(); w.writerows(R)
print(len(R), "rows written to", os.path.join(OUT, "rules.csv")); [print(f"  {r['set']:13s} {r['share']} {r['rule']:44s} {r['order_and_form']:10s} pages {r['pages']:.4g} requests {r['requests']:.4g} ours / this {r['ours_over_this']:.3f} [{r['low']:.3f}, {r['high']:.3f}]") for r in R]
