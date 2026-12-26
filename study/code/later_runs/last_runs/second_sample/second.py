"""The second sample of real GBIF requests (PLAN_S3.md, points 2 and 3): a frozen list (requests.json.xz; drawn at random by the numbers of the downloads, none of them in the first list)
become log and test files for the records of the manuscript (gbif8.box, unchanged).
Both lists were made with numbers of the taxa in the same way: all name paths from the kingdom down to the species that occur in the records, sorted as text, so that a taxon with everything below it is an interval. The numbers differ, because each one
loaded other files of the snapshot. The lists hold names, so every request gets the numbers of our records here. Rules as for the list of the manuscript: a path that our records lack is looked up by its last name at the same rank;
a request that names only taxa that no record has is left out; a list of taxa takes the numbers from its first to its last entry.
Called by prep.py after the set gbif8 is written: write(B, info, P) -> gbifA (log: logged, test: asked) and gbifB (log: before, test: logged)."""
import bisect, collections, hashlib, json, lzma, os
import numpy as np
import loaders as L
SEAL = {"requests.json.xz": "b5da994774d893e81ff7c987b16cfd6c14a4fe7af8c64018c00b53403a350c8b"}
PAIRS = {"gbifA": ("logged", "asked"), "gbifB": ("before", "logged")}
TOP = "\U0010ffff"
def week(s): return (int(np.datetime64(s[:10], "D").astype(np.int64)) + 3) // 7                     # calendar week, from Monday on
def load(folder="."):
    rows = []
    for f, h in SEAL.items():
        raw = open(os.path.join(folder, f), "rb").read(); assert hashlib.sha256(raw).hexdigest() == h, f + " is not the sealed file"; rows += json.loads(lzma.decompress(raw))["requests"]
    return rows
def place(taxa, v):
    """numbers of a request's taxa in the tree of the records: (first, last), how; v: one path, or the first and the last path of a list"""
    v = [tuple(x) for x in v]; nodes = taxa.nodes
    if len(v) == 1:
        p, how = v[0], "path"
        if p not in taxa.id: p, how = taxa.by_name(len(p), p[-1]) if p[-1] else None, "name"
        return (taxa.interval(p), how) if p else (None, "absent")
    a, b = bisect.bisect_left(nodes, v[0]), bisect.bisect_right(nodes, v[-1] + (TOP,)) - 1
    return ((a, b), "list") if a <= b else (None, "absent")
def boxes(rows, window, taxa, count):
    """requests of one window in the order of time: [created, key, delivered, {dimension: (low, high)}]"""
    out = []
    for w, key, run, created, delivered, box, note in rows:
        if w != window or run != -1: continue
        c = {k: (None if x[0] is None else float(x[0]), None if x[1] is None else float(x[1])) for k, x in box.items() if k != "taxon"}
        if "taxon" in box:
            t, how = place(taxa, box["taxon"]); count[window]["taxon: " + how] += 1
            if t is None: continue
            c["taxon"] = (float(t[0]), float(t[1]))
        else: count[window]["no taxon"] += 1
        out.append([created, key, delivered, c])
    count[window]["used"] = len(out); return sorted(out, key=lambda z: (z[0], z[1]))
def write(B, info, P, out, raw, write_queries, sha, few=1000):
    """P: prefix of the finished set gbif8; raw, write_queries, sha: functions of prep.py"""
    taxa, count = info["taxa"], collections.defaultdict(collections.Counter); rows = load(); first = json.load(open(P + ".json")); assert taxa.nodes == sorted(taxa.nodes) and len(set(taxa.nodes)) == len(taxa.nodes)
    W = {w: boxes(rows, w, taxa, count) for w in dict.fromkeys(w for v in PAIRS.values() for w in v)}
    print("taxa of our records:", len(taxa.nodes), "| requests:", json.dumps({w: dict(c) for w, c in count.items()}), flush=True)
    Q, at = L.Queries(B), {}
    for w, R in W.items():
        at[w] = np.arange(len(Q.family), len(Q.family) + len(R))
        for r in R: Q.add(w, r[3], r[1])
    lo, hi, a, b, g, rel, dims = raw(B, Q); assert [x["whole_scale"] for x in dims] == [x["whole_scale"] for x in first["dims"]] and (rel == 0).all(); del lo, hi
    same = [hashlib.md5(a[i].tobytes() + b[i].tobytes() + g[i].tobytes()).hexdigest() for i in range(len(g))]
    for tag, (log, test) in PAIRS.items():
        p = os.path.join(out, tag); tr, te = at[log], at[test]
        if not os.path.exists(p + ".box"): os.link(P + ".box", p + ".box")
        write_queries(p + ".tr", a, b, g, rel, tr); write_queries(p + ".te", a, b, g, rel, te); known, seen, new = {same[i] for i in tr}, set(), []
        for i in te: new.append(same[i] not in seen); seen.add(same[i])
        pick = np.sort(np.random.default_rng(20261225).permutation(len(te))[:few]); Q1 = L.Queries(B); [Q1.add("check", W[test][k][3]) for k in pick]; n = L.eval_queries(B, Q1)["count"]          # answers of a random part, counted by the loader, a program of its own
        F = dict(n=int(B.n), d=int(B.d), log=log, asked=test, train=len(tr), test=len(te), sha256=first["sha256"], sha256_train=sha(p + ".tr"), sha256_test=sha(p + ".te"), weeks=[week(r[0]) for r in W[test]], limited=[int(x) for x in (g[te] > 0).sum(1)], delivered=[int(r[2]) for r in W[test]],
                 first=[int(x) for x in new], logged=[int(same[i] in known) for i in te], check=[int(k) for k in pick], answers_check=[int(x) for x in n], left_out={w: dict(count[w]) for w in (log, test)}, begin=[W[w][0][0] for w in (log, test)], end=[W[w][-1][0] for w in (log, test)])
        json.dump(F, open(p + ".json", "w")); print(tag, "log", len(tr), F["begin"][0], "to", F["end"][0], "| test", len(te), F["begin"][1], "to", F["end"][1], "| weeks", len(set(F["weeks"])), "| test requests whose box was logged", sum(F["logged"]), "| that came before in the test", len(te) - sum(new), flush=True)
