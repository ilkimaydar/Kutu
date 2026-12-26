"""Draws all figures of the paper from results/. Run it again whenever a result changes: python3 -B figs/make_figures.py [name ...]
One function per figure; numbers come from results/, never typed here; the same name keeps the same colour in every figure; no letter is smaller than 8 points."""
import sys
from common import *        # noqa: F401,F403
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
CURVE = fs.RAMP[3]          # our codes on blocks along a Hilbert curve, the same light blue in Figs. 4, 5 and 6
def squares(ax, x, y, n, color, h=0.09, w=0.038, pitch=0.05):
    for i in range(n): ax.add_patch(Rectangle((x + i * pitch, y - h / 2), w, h, facecolor=color, edgecolor="none", zorder=3))
def case():
    """Fig. 1: the sides of one real block, the limits that cut them, and the bits of two codes. The bits follow Theorem 1 (make_case.py)."""
    c = load("case.json"); S = sorted([s for s in c["sides"] if s["hi"] > s["lo"]], key=lambda s: -s["weight"]); dy = 0.143; top = 0.17 if trial(c) else 0; H = 0.70 + dy * len(S) + top; k = dg.Canvas("column", H); ax = k.ax; xl, x0, x1, xn, xc, xe, xo = 0.90, 0.97, 1.42, 1.68, 2.19, 2.29, 2.83; y = H - top - 0.36
    for x, t, ha in ((x0, "range", "left"), (xn, "cuts", "right"), (xc, "weighted", "right"), (xe, "equal bits", "left"), (xo, "bits by cuts", "left")): k.text(x, H - top - 0.11, t, ha=ha, soft=True)
    ax.plot([0.03, 3.47], [H - top - 0.21] * 2, color=fs.AXIS, lw=0.6)
    for s in S:
        k.text(xl, y, s["side"], ha="right"); w = s["hi"] - s["lo"]; ax.add_patch(Rectangle((x0, y - 0.052), x1 - x0, 0.104, facecolor=GREY, edgecolor="none", zorder=1)); X = lambda t: x0 + (x1 - x0) * min(1, max(0, (t - s["lo"]) / w))   # noqa: B023,E731
        for t in s["limits"]: ax.plot([X(t)] * 2, [y - 0.052, y + 0.052], color=fs.INK, lw=0.5, zorder=2, solid_capstyle="butt")
        for t in s["request"]: ax.plot([X(t)] * 2, [y - 0.063, y + 0.063], color=RED, lw=1.6, zorder=4, solid_capstyle="butt")
        assert s["cuts"] == len(s["limits"]); k.text(xn, y, f"{s['cuts']}", ha="right"); k.text(xc, y, f"{s['weight']:.2f}" if s["weight"] < 10 else f"{s['weight']:,.0f}", ha="right"); squares(ax, xe, y, s["bits_equal"], OCHRE); squares(ax, xo, y, s["bits_ours"], BLUE); y -= dy
    ax.plot([0.03, 3.47], [y + 0.055] * 2, color=fs.AXIS, lw=0.6); y -= 0.05; tot = [sum(z[b] for z in S) for b in ("bits_equal", "bits_ours")]
    for t, a, b, bo in (("bits per box", *tot, False), ("boxes to read from disk", c["open_equal"], c["open_ours"], True)): k.text(xc, y, t, ha="right"); k.text(xe, y, str(a), ha="left", bold=bo); k.text(xo, y, str(b), ha="left", bold=bo); y -= 0.15
    if trial(c): k.text(3.47, H - 0.07, c["mark"], ha="right").set_color(RED)
    k.save(out("case"), status=state(c), data=[{a: (";".join(map(str, b)) if isinstance(b, list) else b) for a, b in s.items()} for s in S] + [dict(side="bits per box", bits_equal=tot[0], bits_ours=tot[1]), dict(side="boxes to read from disk", bits_equal=c["open_equal"], bits_ours=c["open_ours"])], alt="Nine sides of one block: the limits of past queries, their weight, and the bits of two codes")
def price(w, b):
    """a price at which Theorem 1 gives the bits b for the cuts w: N 2^(-b-1) <= price < N 2^-b"""
    w, b = np.array(w, float), np.array(b); u = w > 0; lo, hi = (w[u] * 2.0 ** (-b[u] - 1)).max(), min(w[u & (b > 0)] * 2.0 ** -b[u & (b > 0)]); assert lo <= hi * (1 + 1e-9), "the bits do not follow one price"; return (lo * hi) ** .5
def decide(c, V):
    """what all tests of the query decide about the boxes of the block with either code: rejected, accepted, open, pages with an open box; wrong: boxes that a code decides against their exact values"""
    T = [(s, t, ge) for s in c["sides"] for t, ge in zip(s["request"], s["request_ge"])]; N = c["boxes"]; page = np.array(c["page_of_box"]); true = np.ones(N, bool); out_ = dict(tests=len(T))
    for s, t, ge in T: true &= (V[s["side"]] >= t) if ge else (V[s["side"]] <= t)
    for q in ("bits_equal", "bits_ours"):
        may, op = np.ones(N, bool), np.zeros(N, bool)
        for s, t, ge in T: n, W = 2 ** s[q], s["hi"] - s["lo"]; ce = lambda z: np.minimum((np.floor((np.asarray(z) - s["lo"]) / W * n * (1 - 1e-7))).astype(int), n - 1); cz, ct = ce(V[s["side"]]), int(ce(t)); may &= ~((cz < ct) if ge else (cz > ct)); op |= cz == ct          # noqa: B023,E731
        out_[q] = dict(rejected=int((~may).sum()), accepted=int((may & ~op).sum()), open=int((may & op).sum()), pages=len(set(page[may & op].tolist())), wrong=int((~may & true).sum() + (may & ~op & ~true).sum()))
    b = [s["bits_ours"] for s in c["sides"] if s["hi"] > s["lo"]]; return out_, min(b), max(b)
def block():
    """Fig. 2: (a) one test with both codes, (b) what all tests together decide about the boxes, (c) the least cost of a side at one price"""
    c = load("case.json"); S = sorted([s for s in c["sides"] if s["hi"] > s["lo"]], key=lambda s: -s["weight"]); top = 0.15 if trial(c) else 0; h = 1.86; H = h + top; k = dg.Canvas("page", H); ax = k.ax; V = {n: np.array(v) for n, v in zip(c["side_names"], c["values"])}; T = c["test"]; s = next(z for z in S if z["side"] == T["side"]); x0, x1 = 0.10, 2.36; v, t, ge = V[s["side"]], T["limit"], T["ge"]; W = s["hi"] - s["lo"]; n1, n2 = 2 ** s["bits_equal"], 2 ** s["bits_ours"]
    q = lambda z, n: np.minimum(((np.asarray(z) - s["lo"]) / W * n * (1 - 1e-7)).astype(int), n - 1); g = np.random.default_rng(3); k.text(0.05, h - 0.09, f"(a) One test on the {s['side']}", ha="left")   # noqa: E731
    def strip(y, lo, hi, n, a, b, word, m):
        cw = (x1 - x0) / (b - a); cell = int(q(t, n))
        for i in range(a, b): ax.add_patch(Rectangle((x0 + (i - a) * cw, y), cw, 0.12, facecolor="#ead5a0" if i == cell else ("#ffffff" if (i > cell) == bool(ge) else "#a8a8a8"), edgecolor=fs.AXIS, lw=0.5, zorder=2))
        z = v[(v >= lo) & (v <= hi)]; cz = q(z, n); ax.scatter(x0 + (z - lo) / (hi - lo) * (x1 - x0), y + 0.17 + 0.2 * g.random(len(z)), s=2.4, c=np.where(cz == cell, OCHRE, "#9a9a9a"), linewidths=0, zorder=3)
        xt = x0 + (t - lo) / (hi - lo) * (x1 - x0); ax.plot([xt, xt], [y - 0.05, y + 0.40], color=RED, lw=1.6, zorder=5); assert int((q(v, n) == cell).sum()) == m, "open boxes differ from make_case.py"; left = xt < (x0 + x1) / 2; k.text(x1 if left else x0, y + 0.46, f"{word}: {m} of {len(v)} boxes open", ha="right" if left else "left"); return x0 + (cell - a) * cw, cw
    y1, y2 = 1.16, 0.40; a0, cw = strip(y1, s["lo"], s["hi"], n1, 0, n1, f"{s['bits_equal']} bits", T["open_equal"]); cell, f = int(q(t, n1)), n2 // n1; strip(y2, s["lo"] + cell * W / n1, s["lo"] + (cell + 1) * W / n1, n2, cell * f, (cell + 1) * f, f"{s['bits_ours']} bits", T["open_ours"])
    for xa, xb in ((a0, x0), (a0 + cw, x1)): ax.plot([xa, xb], [y1, y2 + 0.13 + 0.38], color=fs.AXIS, lw=0.6, ls=(0, (3, 2)), zorder=0)
    k.text(x0, 0.27, "fails" if ge else "passes", ha="left", soft=True); k.text((x0 + x1) / 2, 0.27, "open where the limit falls", soft=True); k.text(x1, 0.27, "passes" if ge else "fails", ha="right", soft=True); k.text((x0 + x1) / 2, 0.10, "lower row: the open cell, enlarged", soft=True)
    A, lo_, hi_ = decide(c, V) if len(V) > 1 else c["decided"]; xb, wb, yb = 2.80, 2.30, (1.17, 0.52); k.text(xb - 0.02, h - 0.09, f"(b) All {['no', 'one', 'two', 'three', 'four', 'five', 'six'][A['tests']]} tests on the {len(v)} boxes", ha="left")
    for q_, y, nm, co in (("bits_equal", yb[0], "equal bits", OCHRE), ("bits_ours", yb[1], "bits by cuts", BLUE)):
        d = A[q_]; n_ = len(v); w_ = [wb * d[z] / n_ for z in ("rejected", "accepted", "open")]; assert d["open"] == c["open_equal" if q_ == "bits_equal" else "open_ours"] and d["wrong"] == 0 and d["accepted"] == 0, "the counts differ from make_case.py"
        ax.add_patch(Rectangle((xb, y), w_[0], 0.20, facecolor="#a8a8a8", edgecolor="#ffffff", lw=0.6, zorder=2)); ax.add_patch(Rectangle((xb + w_[0], y), w_[2], 0.20, facecolor="#ead5a0", edgecolor=OCHRE, lw=0.8, zorder=3)); k.text(xb, y + 0.31, nm, ha="left"); k.text(xb + w_[0] / 2, y + 0.10, f"{d['rejected']} rejected in memory", ha="center"); k.text(xb + wb, y + 0.31, f"{d['open']} open", ha="right"); k.text(xb + wb, y - 0.11, f"{d['pages']} of {c['pages']} pages read", ha="right", soft=True)
    k.text(5.44, h - 0.09, "(c) Least cost of a side", ha="left"); a = k.fig.add_axes((5.86 / 7.16, 0.40 / H, 1.20 / 7.16, (h - 0.66) / H)); assert (lo_, hi_) == (min(s_["bits_ours"] for s_ in S), max(s_["bits_ours"] for s_ in S)); use = [z for z in S if z["hi"] > z["lo"] and not z.get("full")]; th = price([z["weight"] for z in use], [z["bits_ours"] for z in use]); L = lambda n: min(n * 2.0 ** -b + b for b in range(25)); r = np.array([z["weight"] / th for z in use]); top_ = max(8, r.max() * 1.6); x = np.geomspace(min(.5, r.min() / 1.6), top_, 400)   # noqa: E731
    a.plot(x, [L(n) for n in x], color=fs.INK, lw=1.2, zorder=2); a.plot(r, [L(n) for n in r], ls="", marker="o", ms=4.4, color=BLUE, mec="#ffffff", mew=0.6, zorder=3); a.set_xscale("log", base=2); tk = [2 ** i for i in range(-3, 24) if x[0] <= 2 ** i <= x[-1]]; tk = tk[:: max(1, -(-len(tk) // 5))]; a.set_xticks(tk, [f"{n:g}" for n in tk]); a.minorticks_off(); a.set_ylim(0, None); fs.grid(a, "both"); a.set_xlabel(r"cuts / $\theta$ (log scale)", labelpad=1); a.set_ylabel(r"cost / $\theta$", labelpad=2)
    if trial(c): k.text(7.13, H - 0.07, c["mark"], ha="right").set_color(RED)
    k.save(out("block"), status=state(c), data=dict(side=s["side"], bits=[s["bits_equal"], s["bits_ours"]], open_in_this_test=[T["open_equal"], T["open_ours"]], all_tests=A, boxes=len(v), pages_of_the_block=c["pages"], cuts_over_price={z["side"]: round(float(b), 3) for z, b in zip(use, r)}, price=th), alt="What one test and what all tests of a query decide, and the cost of a side by its cuts")
def memory():
    """Fig. 3: pages against memory, for counting and for fetching queries. The other codes have their best order, rule and page format at every size (eval_r5.py); zone maps with packed pages, the strongest published index, stand as single points at
    the two sizes at which they were run. A value of zero has no place on a logarithmic axis: the line ends at its last value above zero, and an open diamond marks the zero in a band of its own below a break of the axis."""
    R = rows("memory.csv"); have = {r["set"] for r in R if r["rule"] == "code" and float(r["share"]) < .1}; sets = [s for s in dict.fromkeys(r["set"] for r in rows("main_wide.csv")) if s in have][:2] or list(dict.fromkeys(r["set"] for r in rows("main_wide.csv")))[:2]          # sets whose rivals were counted at all seven budgets
    fig, ax = fs.new("page", 2.00, 1, 4); D = []; tk = [0, .25, .5, .75, 1]; tn = ["0", "1/4", "1/2", "3/4", "1"]; LINES = ("bare", "equal", "code", "ours"); ZM = "zone maps"
    for z, kind in enumerate(("counting", "fetching")):
        for q, t in enumerate(sets):
            a = ax[2 * z + q]; Q = [r for r in R if r["set"] == t and r["kind"] == kind and r["rule"] in (*LINES, "zonemaps")]; v = [float(r["pages"]) for r in Q if float(r["pages"]) > 0]; lo, hi = np.log10(min(v) / 1.35), np.log10(max(v) * 1.35); none = any(float(r["pages"]) == 0 for r in Q); band = 0.17 * (hi - lo) if none else 0; y0 = 10 ** (lo - 0.58 * band)
            for u in LINES:
                P = sorted((float(r["share"]), float(r["pages"])) for r in Q if r["rule"] == u); x, y = zip(*P); D += [dict(set=t, kind=kind, method=NAME[u], share=i, pages=j) for i, j in P]; fs.line(a, x, y, name=NAME[u])
                for i, j in P: j == 0 and a.plot([i], [y0], ls="", marker="D", ms=4.6, mfc="#ffffff", mec=fs.look(NAME[u])["color"], mew=1.0, zorder=6)          # no page is read
            P = sorted((float(r["share"]), float(r["pages"])) for r in Q if r["rule"] == "zonemaps")
            if P: x, y = zip(*P); D += [dict(set=t, kind=kind, method=ZM, share=i, pages=j) for i, j in P]; keep(a, ZM, a.plot(x, y, ls="", marker="s", ms=5.2, mfc="none", mec=fs.INK, mew=1.1, zorder=7, label=ZM)[0])
            a.set_yscale("log", nonpositive="mask"); a.set_ylim(10 ** (lo - band), 10 ** hi); ok = lambda i: 10 ** lo <= i <= 10 ** hi; yt = [i for i in (.01, .1, 1, 10, 100, 1000, 10000) if ok(i)]; yt = yt if len(yt) > 2 else [i for i in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000) if ok(i)]; a.set_yticks([y0] * none + yt, ["0"] * none + [f"{i:,g}" for i in yt]); a.minorticks_off(); a.set_xlim(-0.03, 1.05); a.set_xticks(tk, tn); fs.grid(a); fs.panel(a, "abcd"[2 * z + q], f"{t}, {kind}")
            if none: a.get_ygridlines()[0].set_visible(False); f = band / (hi - lo + band); [a.plot([-0.022, 0.022], [f + c - .018, f + c + .018], transform=a.transAxes, color=fs.AXIS, lw=0.8, clip_on=False, zorder=9) for c in (-.022, .022)]          # the break of the axis
    ax[0].set_ylabel("pages per query"); [a.set_xlabel("memory / packed size") for a in ax]; h = {}; [h.setdefault(l, x) for a in ax for x, l in zip(*a.get_legend_handles_labels())]; order = [n for n in (NAME["ours"], NAME["code"], NAME["equal"], NAME["bare"], ZM) if n in h]; fig.legend([h[k] for k in order], order, loc="outside lower center", ncols=5, frameon=False, columnspacing=1.6, handletextpad=0.5, handlelength=2.4); mark(fig, R); letters(ax)
    fs.save(fig, out("memory"), status=state(R), data=D, alt="Pages per query by the memory, one line for each index")
def cuts():
    """Fig. 4: how unevenly queries cut, all sides, all blocks of the main set (GBIF; until it is there, ship tracks of the pilot)"""
    R = rows("cuts.csv"); t = "gbif8" if any(r["tag"] == "gbif8" for r in R) else R[0]["tag"]; Q = [r for r in R if r["tag"] == t]; Q.sort(key=lambda r: -float(r["q90"])); n = len(Q); hi_ = max(float(r["q90"]) for r in Q); top = max(hi_ * 1.15, 2); fig, a = fs.new("column", 0.66 + 0.15 * n); y = np.arange(n); lo, md, hi = (np.array([float(r[f]) for r in Q]) for f in ("q10", "median", "q90"))
    if hi_ > 30: a.set_xscale("symlog", linthresh=1, linscale=0.45); tk = [0] + [10 ** i for i in range(int(np.log10(top)) + 1)]; a.set_xticks(tk, [f"{i:,}" for i in tk])
    else: a.xaxis.set_major_locator(fs.plt.MaxNLocator(6, integer=True))
    a.hlines(y, lo, hi, color=fs.RAMP[3], lw=5, zorder=2); keep(a, "median", a.plot(md, y, ls="", marker="o", ms=4.8, color=BLUE, mec="#ffffff", mew=0.6, zorder=3)[0]); a.set_yticks(y, [r["side"] for r in Q]); a.set_ylim(n - 0.4, -0.6); a.set_xlim(-0.015 * top, top); a.minorticks_off(); a.tick_params(axis="y", length=0); fs.grid(a, "x"); a.set_xlabel("limits of past queries per block" + (" (log scale from 1 on)" if hi_ > 30 else ""))
    a.text(1.16, 1.02, "no cut", transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=fs.SOFT); a.text(0, 1.02, f"{Q[0]['set'].replace(', trial', '')}, {int(Q[0]['blocks']):,} blocks", transform=a.transAxes, ha="left", va="bottom", fontsize=8); [a.text(1.16, i, f"{100 * float(r['share_without']):.0f}%", transform=a.get_yaxis_transform(), ha="right", va="center_baseline", fontsize=8) for i, r in zip(y, Q)]; mark(fig, Q, "stand-in: ship tracks of the pilot")
    fs.save(fig, out("cuts"), status=state(Q), data=Q, alt="Cuts per block for every side of the boxes")
def cold():
    """Fig. 4: time of a query from a cold disk: the mean as a dot with its interval, the median as a short upright bar, on a logarithmic axis"""
    R = rows("cold.csv"); U = ("ours", "curve", "code", "equal", "bare"); SAY = dict(ours="ours", curve="ours, curve", code="one weight", equal="equal bits", bare="R-tree, cache"); P = ["GBIF, 50 million", "Ship tracks"]; fig, ax = fs.new("column", 1.55, 1, 2); g = lambda s, u, f: next(float(r[f]) for r in R if (r["set"], r["share"], r["rule"]) == (s, "1/2", u))   # noqa: E731
    for i, (a, s) in enumerate(zip(ax, P)):
        for k, u in enumerate(U):
            m, lo, hi, md = (g(s, u, f) for f in ("ms", "ms_lo", "ms_hi", "ms_median")); assert lo <= m <= hi; q = fs.look(NAME[u]) if u != "curve" else dict(color=CURVE, marker="o"); c = q["color"]; a.plot([lo, hi], [k, k], color=c, lw=1.4, solid_capstyle="butt", zorder=3); a.plot([m], [k], marker=q["marker"], ms=5.4, color=c, mec="#ffffff", mew=0.6, zorder=5); a.plot([md, md], [k - 0.27, k + 0.27], color=c, lw=2.2, solid_capstyle="butt", zorder=4)
            a.annotate(f"{m:.2g}", (hi, k), xytext=(3, 0), textcoords="offset points", ha="left", va="center", fontsize=8); [keep(a, f"{NAME[u]}, {w}", Line2D([.5], [v], color=c)) for w, v in (("mean", m), ("median", md))]          # the values that are drawn, for the file beside the figure
        a.set_xscale("log"); v = [g(s, u, f) for u in U for f in ("ms_lo", "ms_hi", "ms_median")]; a.set_xlim(min(v) / 1.5, max(v) * 2.6); tk = [x for x in (.1, .3, 1, 3, 10, 30, 100) if min(v) / 1.5 <= x <= max(v) * 1.3]; a.set_xticks(tk, [f"{x:g}" for x in tk]); a.minorticks_off(); a.set_ylim(len(U) - 0.45, -0.55); a.set_yticks(range(len(U)), [SAY[u] for u in U] if not i else [""] * len(U)); a.tick_params(axis="y", length=0); fs.grid(a, "x"); a.set_xlabel("ms per query (log scale)"); fs.panel(a, "ab"[i], s)
    letters(ax); fs.save(fig, out("cold"), status=state(R), data=[r for r in R if r["set"] in P and r["rule"] in U], alt="Mean and median time of a query from a cold disk")
def growth():
    """Fig. 6: bits that a box needs until a query reads one page, against the number of boxes"""
    R = rows("growth.csv"); s = R[0]["set"]; Q = [r for r in R if r["set"] == s and r["bits"]]; fig, a = fs.new("column", 2.05); xs = sorted({int(r["boxes"]) for r in Q})
    for u in ("equal", "code", "ours"): P = sorted((int(r["boxes"]), float(r["bits"]), float(r["bits_lo"]), float(r["bits_hi"])) for r in Q if r["rule"] == u and r["bits_lo"]); fs.line(a, *zip(*P), name=NAME[u])
    P = sorted((int(r["boxes"]), float(r["bits"])) for r in Q if r["rule"] == "packed"); a.plot(*zip(*P), color=fs.INK, lw=1.3, zorder=3); a.annotate("packed box", P[-1], xytext=(4, 0), textcoords="offset points", ha="left", va="center", fontsize=8, annotation_clip=False)
    a.set_xscale("log", base=2); a.set_xticks(xs, [f"{x / 1e6:.1f} M" if x >= 1e6 else f"{x:,}" for x in xs]); a.minorticks_off(); a.set_xlim(xs[0] / 1.12, xs[-1] * 1.04); a.set_ylim(0, 1.08 * max(float(r["bits"]) for r in Q)); fs.grid(a); a.set_xlabel(f"number of boxes, {s[0].lower() + s[1:]}"); a.set_ylabel("bits per box"); fs.label_ends(a, {OURS: "bits by cuts\n(ours)", CODE: "one weight per\ndimension"}); mark(fig, Q)
    fs.save(fig, out("growth"), status=state(Q), data=Q, alt="Bits per box that one page per query needs, by the number of boxes")
def shares(a, G, V, cols, labels, hat, top, ylab=True, val=True):
    n = len(V); w = 0.86 / n
    for i, v in enumerate(V):
        b = a.bar(np.arange(len(G)) + (i - (n - 1) / 2) * w, v, w * 0.94, color=cols[i], edgecolor="#ffffff", linewidth=0.7, hatch=hat[i], label=labels[i], zorder=3)
        if val: [a.annotate(f"{z:.0f}", (r.get_x() + r.get_width() / 2, z), xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=8, zorder=6, bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.5)) for r, z in zip(b, v)]
    a.set_xticks(np.arange(len(G)), G); a.tick_params(axis="x", length=0); fs.grid(a); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=4); a.set_ylim(0, top); a.set_yticks([0, 50, 100], ["0", "50", "100"] if ylab else ["", "", ""])
    if ylab: a.set_ylabel(ylab if isinstance(ylab, str) else "pages, percent of equal bits")
def parts():
    """Fig. 5: what each part of the method adds in the order of an R-tree (grays), and what the two orders do that replace it (blues), on the first two sets that have all steps; thin lines are the intervals"""
    HC = "Hilbert curve, bits per side and block, sorted side"; U = ("sides", "corner", "sorted", "blocks", HC); R = [r for r in rows("parts.csv") if r["step"] in U]; full = [s for s in dict.fromkeys(r["set"] for r in R) if {r["step"] for r in R if r["set"] == s} >= set(U)][:2]; R = [r for r in R if r["set"] in full]; G = list(dict.fromkeys((r["set"], r["share"]) for r in R)); cell = lambda g, u: next(r for r in R if (r["set"], r["share"], r["step"]) == (*g, u)); fig, a = fs.new("column", 1.75)   # noqa: E731
    n = len(U); w = 0.88 / n; col = ["#e0e0e0", "#bdbdbd", "#8c8c8c", BLUE, CURVE]; lab = ["bits per side", "+ second corner", "+ sorted side", "+ blocks by price", "or by a curve"]
    for i, u in enumerate(U):
        x = np.arange(len(G)) + (i - (n - 1) / 2) * w; v, lo, hi = (np.array([k * float(cell(g, u)[f]) for g in G]) for k, f in ((1, "percent"), (100, "low"), (100, "high"))); keep(a, lab[i], a.bar(x, v, w * 0.92, color=col[i], edgecolor="#ffffff", linewidth=0.6, hatch={2: "////", 4: "\\\\\\\\"}.get(i, ""), label=lab[i], zorder=3), "bars"); a.vlines(x, lo, hi, color=fs.INK, lw=0.7, zorder=4)
        [a.annotate(f"{z:.0f}" if z >= 1 else f"{z:.1f}", (p, h), xytext=(0 if z >= 1 or i < n - 1 else 6, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=8, zorder=6) for p, z, h in zip(x, v, hi)]
    a.set_xticks(np.arange(len(G)), [f"{s.replace(' records', '')}\n{w_}" for s, w_ in G]); a.tick_params(axis="x", length=0); fs.grid(a); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=2); a.set_ylim(0, 116); a.set_yticks([0, 50, 100]); a.set_xlim(-0.5, len(G) - 0.4); a.set_ylabel("percent of equal bits"); fig.legend(*a.get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False, columnspacing=1.0, handletextpad=0.4, handlelength=1.4); mark(fig, R)
    fs.save(fig, out("parts"), status=state(R), data=R, alt="What every part of the index adds, in pages per query")
def ends():
    """Fig. 6: from the usual log to a log about other questions (ship tracks, one of the two runs): an arrow for our index with blocks by price and along a Hilbert curve, one mark for equal bits in their best order, which knows the usual log"""
    C = rows("change_pages.csv"); W = (("1/4", "memory: a quarter"), ("1/2", "memory: a half")); Q3 = (("ours, blocks\nby price", "ours, {} log", BLUE, "o"), ("ours, blocks\nby a curve", "ours on a Hilbert curve, {} log", CURVE, "o"), ("equal bits", "equal bits, {} log", OCHRE, "s")); fig, ax = fs.new("column", 1.52, 1, 2); D = []; say = lambda v: f"{v:.0f}" if v >= 10 else f"{v:.1f}" if v >= 1 else f"{v:.2f}"   # noqa: E731
    for i, (a, (w, t)) in enumerate(zip(ax, W)):
        for k, (_, b, c, m) in enumerate(Q3):
            v = {z: next((float(r["pages"]) for r in C if r["bar"] == b.format(z) and r["share"] == w), None) for z in ("usual", "other")}
            if v["other"]: a.annotate("", (v["other"] / 1.12, k), xytext=(v["usual"] * 1.12, k), arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", color=c, lw=1.2, shrinkA=2, shrinkB=2), zorder=3)
            for z, y in v.items():
                if y is None: continue
                a.plot([y], [k], ls="", marker=m, ms=5.8, mfc="#ffffff" if z == "usual" else c, mec=c, mew=1.2, zorder=5); a.annotate(say(y), (y, k), xytext=(0, 5.5), textcoords="offset points", ha="center", va="bottom", fontsize=8); keep(a, b.format(z), Line2D([0.25 if w == "1/4" else 0.5], [y], color=c)); D.append(dict(set="Ship tracks, first half", share=w, index=b.format(z), pages=y))
        a.set_xscale("log"); a.set_xlim(0.009, 190); a.set_xticks([.01, .1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"]); a.minorticks_off(); a.set_ylim(2.45, -0.75); a.set_yticks(range(3), [q[0] for q in Q3] if not i else [""] * 3); a.tick_params(axis="y", length=0); fs.grid(a, "x"); fs.panel(a, "ab"[i], t)
    fig.supxlabel("pages per counting query (log scale)", fontsize=8.5); mark(fig, C); letters(ax)
    fs.save(fig, out("ends"), status=state(C), data=D, alt="Pages per query with the usual log and with one about other questions")
def synthetic():
    """Supplement: synthetic boxes, one property at a time, pages of our index in percent of the other codes"""
    E = rows("ends.csv"); PN = (("dimensions", "dimensions"), ("spread of the box sizes (standard deviation of the logarithm)", "variation of the box sizes")); D = []; fig, ax = fs.new("column", 1.9, 1, 2)
    for q, (a, (p, t)) in enumerate(zip(ax, PN)):
        Q = [r for r in E if r["panel"] == p]; x = range(len(Q)); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=2)
        for c, u, n in (("over_equal", "equal", "in percent of equal bits"), ("over_best", "code", "in percent of the best other rule")): k = fs.look(NAME[u]); a.fill_between(x, [100 * float(r[c + "_low"]) for r in Q], [100 * float(r[c + "_high"]) for r in Q], color=k["color"], alpha=0.16, lw=0); keep(a, n, a.plot(x, [100 * float(r[c]) for r in Q], color=k["color"], ls=k["ls"], marker=k["marker"], ms=4.6, mec="#ffffff", mew=0.6, lw=1.4, label=n)[0]); D += [dict(panel=t, x=r["x"], line=n, percent=round(100 * float(r[c]), 1)) for r in Q]
        a.set_xticks(list(x), [f"{float(r['x']):g}" for r in Q]); a.set_ylim(0, 112); a.set_yticks([0, 50, 100], ["0", "50", "100"] if not q else ["", "", ""]); fs.grid(a); a.set_xlabel(t); fs.panel(a, "ab"[q], ("More dimensions", "More varied sizes")[q])
    ax[0].set_ylabel("pages, percent"); fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=1, frameon=False, handletextpad=0.5); mark(fig, E); letters(ax)
    fs.save(fig, out("synthetic"), status=state(E), data=D, alt="Synthetic boxes: our pages in percent of those of other codes")
def floor():
    """Supplement: open tests against the bound of Theorem 2"""
    R = [r for r in rows("floor.csv") if r["rule"] in ("ours", "equal") and float(r["floor"]) > 0]; R = [r for r in R if r["set"] == ("Ship tracks" if any(x["set"] == "Ship tracks" for x in R) else R[0]["set"])]; Q = sorted(R, key=lambda r: (("1/4", "1/2").index(r["share"]), ("ours", "equal").index(r["rule"]))); Y = [i + 0.5 * (i // 2) for i in range(len(Q))]; fig, a = fs.new("column", 1.75); lo = 10 ** np.floor(np.log10(min(float(r["floor"]) for r in Q)) - .3)
    for y, r in zip(Y, Q): f, o = float(r["floor"]), float(r["open_tests"]); s = fs.look(NAME[r["rule"]]); a.plot([f, f], [y - 0.31, y + 0.31], color=fs.INK, lw=1.8, solid_capstyle="butt", zorder=4); a.plot([f, o], [y, y], color=s["color"], lw=1.4, zorder=3); keep(a, f"{r['share']}, {r['rule']}", a.plot([o], [y], marker=s["marker"], ms=6, color=s["color"], mec="#ffffff", mew=0.6, zorder=4)[0]); a.annotate(f"{o / f:.1f} times" if o / f < 10 else f"{o / f:.0f} times", (o, y), xytext=(6, 0), textcoords="offset points", ha="left", va="center", fontsize=8)
    a.set_xscale("log"); a.set_xlim(lo, 6 * max(float(r["open_tests"]) for r in Q)); a.set_yticks(Y, [f"{r['share']}, {'ours' if r['rule'] == 'ours' else 'equal bits'}" for r in Q]); a.invert_yaxis(); a.tick_params(axis="y", length=0); a.minorticks_off(); xt = [10.0 ** i for i in range(-2, 7) if lo <= 10.0 ** i <= 6 * max(float(r["open_tests"]) for r in Q)]; a.set_xticks(xt, [f"{x:,g}" for x in xt]); fs.grid(a, "x"); a.set_xlabel("open tests per query (log scale)"); mark(fig, R)
    fs.save(fig, out("floor"), status=state(R), data=R, alt="Open tests in relation to the bound")
if __name__ == "__main__":
    F = dict(case=case, block=block, memory=memory, cuts=cuts, cold=cold, growth=growth, parts=parts, ends=ends, floor=floor, synthetic=synthetic)
    for n in sys.argv[1:] or F: F[n](); print("drawn", n)
