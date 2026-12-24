"""Draws all figures of the paper from results/. Run it again whenever a result changes: python3 -B figs/make_figures.py [name ...]
One function per figure; numbers come from results/, never typed here; the same name keeps the same colour in every figure; no letter is smaller than 8 points."""
import sys
from common import *        # noqa: F401,F403
from matplotlib.patches import Rectangle
def squares(ax, x, y, n, color, h=0.09, w=0.038, pitch=0.05):
    for i in range(n): ax.add_patch(Rectangle((x + i * pitch, y - h / 2), w, h, facecolor=color, edgecolor="none", zorder=3))
def case():
    """Fig. 1: the sides of one real block, the limits that cut them, and the bits of two codes. The bits follow Theorem 1 (make_case.py)."""
    c = load("case.json"); S = sorted([s for s in c["sides"] if s["hi"] > s["lo"]], key=lambda s: -s["weight"]); dy = 0.143; top = 0.17 if trial(c) else 0; H = 0.70 + dy * len(S) + top; k = dg.Canvas("column", H); ax = k.ax; xl, x0, x1, xc, xe, xo = 0.90, 0.97, 1.76, 2.10, 2.23, 2.83; y = H - top - 0.36
    for x, t, ha in ((x0, "range, limits", "left"), (xc, "cuts", "right"), (xe, "equal bits", "left"), (xo, "bits by cuts", "left")): k.text(x, H - top - 0.11, t, ha=ha, soft=True)
    ax.plot([0.03, 3.47], [H - top - 0.21] * 2, color=fs.AXIS, lw=0.6)
    for s in S:
        k.text(xl, y, s["side"], ha="right"); w = s["hi"] - s["lo"]
        if w <= 0: ax.plot([(x0 + x1) / 2], [y], marker="|", color=fs.AXIS, ms=5)
        else:
            ax.add_patch(Rectangle((x0, y - 0.052), x1 - x0, 0.104, facecolor=GREY, edgecolor="none", zorder=1)); X = lambda t: x0 + (x1 - x0) * min(1, max(0, (t - s["lo"]) / w))   # noqa: B023,E731
            for t in s["limits"]: ax.plot([X(t)] * 2, [y - 0.052, y + 0.052], color=fs.INK, lw=0.5, zorder=2, solid_capstyle="butt")
            for t in s["request"]: ax.plot([X(t)] * 2, [y - 0.063, y + 0.063], color=RED, lw=2.0, zorder=4, solid_capstyle="butt")
        k.text(xc, y, f"{s['weight']:.2f}" if s["weight"] < 10 else f"{s['weight']:,.0f}", ha="right"); squares(ax, xe, y, s["bits_equal"], OCHRE); squares(ax, xo, y, s["bits_ours"], BLUE); y -= dy
    ax.plot([0.03, 3.47], [y + 0.055] * 2, color=fs.AXIS, lw=0.6); y -= 0.05; tot = [sum(z[b] for z in S) for b in ("bits_equal", "bits_ours")]
    for t, a, b, bo in (("bits per box", *tot, False), ("boxes of this block left open", c["open_equal"], c["open_ours"], True)): k.text(xc, y, t, ha="right"); k.text(xe, y, str(a), ha="left", bold=bo); k.text(xo, y, str(b), ha="left", bold=bo); y -= 0.15
    if trial(c): k.text(3.47, H - 0.07, c["mark"], ha="right").set_color(RED)
    k.save(out("case"), status=state(c), data=[{a: (";".join(map(str, b)) if isinstance(b, list) else b) for a, b in s.items()} for s in S] + [dict(side="bits per box", bits_equal=tot[0], bits_ours=tot[1]), dict(side="boxes left open", bits_equal=c["open_equal"], bits_ours=c["open_ours"])], alt="One row for each side of the boxes in a block, sorted by its cuts, with the range of its values, the limits of past queries, the cuts, and the bits of the equal code and of ours.")
def price(w, b):
    """a price at which Theorem 1 gives the bits b for the cuts w: N 2^(-b-1) <= price < N 2^-b"""
    w, b = np.array(w, float), np.array(b); u = w > 0; lo, hi = (w[u] * 2.0 ** (-b[u] - 1)).max(), min(w[u & (b > 0)] * 2.0 ** -b[u & (b > 0)]); assert lo <= hi * (1 + 1e-9), "the bits do not follow one price"; return (lo * hi) ** .5
def block():
    """Fig. 2: (a) one test with both codes, (b) bit lines in memory and pages on disk, (c) the least cost of a side at one price"""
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
    xb = 2.72; k.text(xb - 0.05, h - 0.09, "(b) One block in memory and on disk", ha="left"); y = h - 0.42; dy = (h - 0.50) / len(S); k.text(xb + 0.93, h - 0.26, "bit lines", ha="left", soft=True)
    for z in S: k.text(xb + 0.86, y, z["side"], ha="right"); [ax.add_patch(Rectangle((xb + 0.93 + i * 0.066, y - 0.04), 0.05, 0.08, facecolor=BLUE, edgecolor="none", zorder=2)) for i in range(z["bits_ours"])]; y -= dy
    xp, np_ = xb + 1.72, c["pages"]; k.text(xp, h - 0.26, "pages of 4 KB", ha="left", soft=True); ph = min(0.24, (h - 0.9) / np_ - 0.05); y = h - 0.42 - ph / 2 + 0.05; op = {}
    for p_ in c["open_pages_ours"]: op[p_] = op.get(p_, 0) + 1
    for i in range(np_): ax.add_patch(Rectangle((xp, y - ph / 2), 0.36, ph, facecolor="#ead5a0" if i in op else "#ffffff", edgecolor=OCHRE if i in op else fs.AXIS, lw=0.9, zorder=2)); k.text(xp + 0.42, y, f"{op[i]} open" if i in op else "", ha="left") if i in op else None; y -= ph + 0.05
    k.text(xp, y + ph / 2 - 0.13, "only tinted pages\nhave to be read", ha="left", va="top", soft=True)
    k.text(5.44, h - 0.09, "(c) Least cost of a side", ha="left"); a = k.fig.add_axes((5.86 / 7.16, 0.40 / H, 1.20 / 7.16, (h - 0.66) / H)); use = [z for z in S if z["hi"] > z["lo"] and not z.get("full")]; th = price([z["weight"] for z in use], [z["bits_ours"] for z in use]); L = lambda n: min(n * 2.0 ** -b + b for b in range(25)); r = np.array([z["weight"] / th for z in use]); top_ = max(8, r.max() * 1.6); x = np.geomspace(min(.5, r.min() / 1.6), top_, 400)   # noqa: E731
    a.plot(x, [L(n) for n in x], color=fs.INK, lw=1.2, zorder=2); a.plot(r, [L(n) for n in r], ls="", marker="o", ms=4.4, color=BLUE, mec="#ffffff", mew=0.6, zorder=3); a.set_xscale("log", base=2); tk = [2 ** i for i in range(-3, 24) if x[0] <= 2 ** i <= x[-1]]; tk = tk[:: max(1, -(-len(tk) // 5))]; a.set_xticks(tk, [f"{n:g}" for n in tk]); a.minorticks_off(); a.set_ylim(0, None); fs.grid(a, "both"); a.set_xlabel(r"cuts, in units of $\theta$", labelpad=1); a.set_ylabel(r"cost, in units of $\theta$", labelpad=2)
    if trial(c): k.text(7.13, H - 0.07, c["mark"], ha="right").set_color(RED)
    k.save(out("block"), status=state(c), data=dict(side=s["side"], bits=[s["bits_equal"], s["bits_ours"]], open_in_this_test=[T["open_equal"], T["open_ours"]], lines={z["side"]: z["bits_ours"] for z in S}, open_boxes_per_page=op, cuts_over_price={z["side"]: round(float(b), 3) for z, b in zip(use, r)}, price=th), alt="Left, values of one side over the cells of its code, the cell of the limit enlarged below. Middle, bit lines in memory and pages on disk. Right, the least cost of a side against its cuts, first rising in proportion, then by one for each doubling.")
def memory():
    """Fig. 3: pages against memory, for counting and for fetching queries"""
    R = rows("memory.csv"); have = {r["set"] for r in R if r["rule"] == "code" and float(r["share"]) < .1}; sets = [s for s in dict.fromkeys(r["set"] for r in rows("main_wide.csv")) if s in have][:2] or list(dict.fromkeys(r["set"] for r in rows("main_wide.csv")))[:2]          # sets whose rivals were counted at all seven budgets
    fig, ax = fs.new("page", 2.05, 1, 4); D = []; tk = [0, .25, .5, .75, 1]; tn = ["0", "1/4", "1/2", "3/4", "1"]
    for z, kind in enumerate(("counting", "fetching")):
        for q, t in enumerate(sets):
            a = ax[2 * z + q]; Q = [r for r in R if r["set"] == t and r["kind"] == kind]; mx = max(float(r["share"]) for r in Q if r["rule"] == "ours")
            for u in ("crtree", "blocks", "bare", "equal", "code", "ours"):
                P = sorted((float(r["share"]), float(r["pages"])) for r in Q if r["rule"] == u and float(r["share"]) <= mx)          # a line that reaches zero leaves the axes
                if not P: continue
                x, y = zip(*P); D += [dict(set=t, kind=kind, method=NAME[u], share=i, pages=j) for i, j in P]
                if u in ("crtree", "blocks"): keep(a, NAME[u], a.plot(x, y, color="#7a7a7a", lw=1.1, ls=(0, (2.5, 2)) if u == "crtree" else (0, (1, 1.6)), marker="x" if u == "crtree" else "+", ms=5, mew=1.1, zorder=2, label=NAME[u])[0])
                else: fs.line(a, x, y, name=NAME[u])
            a.set_yscale("log"); v = [float(r["pages"]) for r in Q if float(r["share"]) <= mx and float(r["pages"]) > 0]; a.set_ylim(min(v) / 1.5, max(v) * 1.5); yt = [i for i in (.01, .1, 1, 10, 100, 1000, 10000) if min(v) / 1.5 <= i <= max(v) * 1.5]; yt = yt if len(yt) > 1 else [i for i in (1, 2, 5, 10, 20, 50, 100, 200, 500) if min(v) / 1.5 <= i <= max(v) * 1.5]; a.set_yticks(yt, [f"{i:,g}" for i in yt]); a.minorticks_off(); a.set_xlim(-0.03 * mx, 1.05 * mx); xt = [(i, n) for i, n in zip(tk, tn) if i <= mx + 0.01]; a.set_xticks(*zip(*xt)); fs.grid(a); fs.panel(a, "abcd"[2 * z + q], f"{t}, {kind}")
    ax[0].set_ylabel("pages per query"); [a.set_xlabel("memory / packed size") for a in ax]; h = {}; [h.setdefault(l, x) for a in ax for x, l in zip(*a.get_legend_handles_labels())]; order = [NAME[u] for u in ("ours", "code", "equal", "bare", "crtree", "blocks") if NAME[u] in h]; fig.legend([h[k] for k in order], order, loc="outside lower center", ncols=3, frameon=False, columnspacing=2.0, handletextpad=0.5, handlelength=2.4); mark(fig, R); letters(ax)
    fs.save(fig, out("memory"), status=state(R), data=D, alt="Four line charts of pages per query against memory on a logarithmic axis, two data sets by two kinds of queries. For counting queries the line of our index lies lowest up to half of the packed size on the GBIF records and from an eighth on for the gull tracks. For fetching queries the index without codes lies lowest.")
def cuts():
    """Fig. 4: how unevenly queries cut, all sides, all blocks of the main set (GBIF; until it is there, ship tracks of the pilot)"""
    R = rows("cuts.csv"); t = "gbif8" if any(r["tag"] == "gbif8" for r in R) else R[0]["tag"]; Q = [r for r in R if r["tag"] == t]; Q.sort(key=lambda r: -float(r["q90"])); n = len(Q); hi_ = max(float(r["q90"]) for r in Q); top = max(hi_ * 1.15, 2); fig, a = fs.new("column", 0.66 + 0.15 * n); y = np.arange(n); lo, md, hi = (np.array([float(r[f]) for r in Q]) for f in ("q10", "median", "q90"))
    if hi_ > 30: a.set_xscale("symlog", linthresh=1, linscale=0.45); tk = [0] + [10 ** i for i in range(int(np.log10(top)) + 1)]; a.set_xticks(tk, [f"{i:,}" for i in tk])
    else: a.xaxis.set_major_locator(fs.plt.MaxNLocator(6, integer=True))
    a.hlines(y, lo, hi, color=fs.RAMP[3], lw=5, zorder=2); keep(a, "median", a.plot(md, y, ls="", marker="o", ms=4.8, color=BLUE, mec="#ffffff", mew=0.6, zorder=3)[0]); a.set_yticks(y, [r["side"] for r in Q]); a.set_ylim(n - 0.4, -0.6); a.set_xlim(-0.015 * top, top); a.minorticks_off(); a.tick_params(axis="y", length=0); fs.grid(a, "x"); a.set_xlabel("past queries that cut the side, per block")
    a.text(1.16, 1.02, "no cut", transform=a.transAxes, ha="right", va="bottom", fontsize=8, color=fs.SOFT); a.text(0, 1.02, f"{Q[0]['set'].replace(', trial', '')}, {int(Q[0]['blocks']):,} blocks", transform=a.transAxes, ha="left", va="bottom", fontsize=8); [a.text(1.16, i, f"{100 * float(r['share_without']):.0f} %", transform=a.get_yaxis_transform(), ha="right", va="center_baseline", fontsize=8) for i, r in zip(y, Q)]; mark(fig, Q, "stand-in: ship tracks of the pilot")
    fs.save(fig, out("cuts"), status=state(Q), data=Q, alt="One horizontal bar for each side of the boxes on an axis of cuts per block, and the share of blocks in which no past query cuts the side.")
def cold():
    """Fig. 4: time of a query from a cold disk. Two panels: the runs of the present index, else those of the earlier version (engine 9)"""
    R = rows("cold.csv"); U = ("ours", "curve", "code", "equal", "bare"); P = list(dict.fromkeys((r["set"], r["engine"].split(".")[0]) for r in R)); P = sorted(P, key=lambda p: (p[1] != "11", p[0] != "GBIF, 50 million"))[:2]; new = any(e == "11" for _, e in P); G = [[w for w in ("1/4", "1/2") if all(any((r["set"], r["engine"].split(".")[0], r["share"], r["rule"]) == (*p, w, u) for r in R) for u in U)] for p in P]; single = max(map(len, G)) == 1; fig, ax = fs.new("column", 0.64 + 0.15 * len(U) * max(map(len, G)), 1, len(P)); g = lambda p, w, u, f: next(float(r[f]) for r in R if (r["set"], r["engine"].split(".")[0], r["share"], r["rule"]) == (*p, w, u))   # noqa: E731
    for i, (a, p, SH) in enumerate(zip(ax, P, G)):
        top = max(g(p, w, u, "ms_hi") for w in SH for u in U); f = "{:.2g}"; fs.bars(a, SH if not i or SH != G[0] else [""] * len(SH), {NAME[u]: [g(p, w, u, "ms") for w in SH] for u in U}, err={NAME[u]: ([g(p, w, u, "ms_lo") for w in SH], [g(p, w, u, "ms_hi") for w in SH]) for u in U}, horizontal=True, values=True, fmt=f, width=0.84, context=(NAME["curve"],)); [p_.set(facecolor=fs.RAMP[3], hatch="", edgecolor="#ffffff") for b_ in a.containers if b_.get_label() == NAME["curve"] and hasattr(b_, "patches") for p_ in b_.patches]; a.set_xlim(0, top * 1.26); a.set_xlabel("ms per query"); fs.panel(a, "ab"[i], p[0] + (", earlier" if new and p[1] != "11" else "")); a.xaxis.set_major_locator(fs.plt.MaxNLocator(4))
    assert single; SAY = dict(ours="ours", curve="ours, curve", code="one weight", equal="equal bits", bare="no codes"); [a.set_yticks([(k - (len(U) - 1) / 2) * 0.84 / len(U) for k in range(len(U))], [SAY[u] for u in U] if not i else [""] * len(U)) for i, a in enumerate(ax)]
    if not new: fig.suptitle("earlier version of the index, without the grouping", x=0.995, ha="right", fontsize=8, color=RED)
    letters(ax); fs.save(fig, out("cold"), status="final" if new else "trial", data=[r for r in R if (r["set"], r["engine"].split(".")[0]) in P], alt="Horizontal bars of the time per query with intervals for our index with two orders of the blocks and for three rivals. On the GBIF records the bar of the index without codes is the shortest, on the ship tracks the two bars of our index.")
def growth():
    """Fig. 6: bits that a box needs until a query reads one page, against the number of boxes"""
    R = rows("growth.csv"); s = R[0]["set"]; Q = [r for r in R if r["set"] == s and r["bits"]]; fig, a = fs.new("column", 2.05); xs = sorted({int(r["boxes"]) for r in Q})
    for u in ("equal", "code", "ours"): P = sorted((int(r["boxes"]), float(r["bits"]), float(r["bits_lo"]), float(r["bits_hi"])) for r in Q if r["rule"] == u and r["bits_lo"]); fs.line(a, *zip(*P), name=NAME[u])
    P = sorted((int(r["boxes"]), float(r["bits"])) for r in Q if r["rule"] == "packed"); a.plot(*zip(*P), color=fs.INK, lw=1.3, zorder=3); a.annotate("packed box", P[-1], xytext=(4, 0), textcoords="offset points", ha="left", va="center", fontsize=8, annotation_clip=False)
    a.set_xscale("log", base=2); a.set_xticks(xs, [f"{x / 1e6:.1f} M" if x >= 1e6 else f"{x:,}" for x in xs]); a.minorticks_off(); a.set_xlim(xs[0] / 1.12, xs[-1] * 1.04); a.set_ylim(0, 1.08 * max(float(r["bits"]) for r in Q)); fs.grid(a); a.set_xlabel(f"number of boxes, {s[0].lower() + s[1:]}"); a.set_ylabel("bits per box"); fs.label_ends(a, {OURS: "bits by cuts\n(ours)", CODE: "one weight per\ndimension"}); mark(fig, Q)
    fs.save(fig, out("growth"), status=state(Q), data=Q, alt="Line chart of bits per box against the number of boxes. The line of our index rises slowly, the lines of one weight per dimension and of equal bits lie higher and rise faster, and the line of the packed box falls slowly far above them.")
def shares(a, G, V, cols, labels, hat, top, ylab=True, val=True):
    n = len(V); w = 0.86 / n
    for i, v in enumerate(V):
        b = a.bar(np.arange(len(G)) + (i - (n - 1) / 2) * w, v, w * 0.94, color=cols[i], edgecolor="#ffffff", linewidth=0.7, hatch=hat[i], label=labels[i], zorder=3)
        if val: [a.annotate(f"{z:.0f}", (r.get_x() + r.get_width() / 2, z), xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=8, zorder=6, bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.5)) for r, z in zip(b, v)]
    a.set_xticks(np.arange(len(G)), G); a.tick_params(axis="x", length=0); fs.grid(a); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=4); a.set_ylim(0, top); a.set_yticks([0, 50, 100], ["0", "50", "100"] if ylab else ["", "", ""])
    if ylab: a.set_ylabel(ylab if isinstance(ylab, str) else "pages, percent of equal bits")
def parts():
    """Fig. 5: what each part of the method adds in the order of an R-tree, and what the two orders do that replace it, on the first two sets that have all steps"""
    HC = "Hilbert curve, bits per side and block, sorted side"; U = ("sides", "corner", "sorted", "blocks", HC); R = [r for r in rows("parts.csv") if r["step"] in U]; full = [s for s in dict.fromkeys(r["set"] for r in R) if {r["step"] for r in R if r["set"] == s} >= set(U)][:2]; R = [r for r in R if r["set"] in full]; G = list(dict.fromkeys((r["set"], r["share"]) for r in R)); V = [[next(float(r["percent"]) for r in R if (r["set"], r["share"], r["step"]) == (*g, u)) for g in G] for u in U]; fig, a = fs.new("column", 1.95)
    n = len(V); w = 0.88 / n; col = [fs.RAMP[1], fs.RAMP[3], fs.RAMP[5], fs.RAMP[8], "#bdbdbd"]; lab = ["bits per side", "+ second corner", "+ sorted side", "+ blocks by price", "or by a curve"]
    for i, v in enumerate(V):
        b = keep(a, lab[i], a.bar(np.arange(len(G)) + (i - (n - 1) / 2) * w, v, w * 0.92, color=col[i], edgecolor="#ffffff", linewidth=0.6, label=lab[i], zorder=3), "bars")
        [a.annotate(f"{z:.0f}" if z >= 1 else "<1", (r.get_x() + r.get_width() / 2, z), xytext=(0 if z >= 1 or i < n - 1 else 6, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=8, zorder=6) for r, z in zip(b, v)]
    a.set_xticks(np.arange(len(G)), [f"{s.replace(' records', '')}\n{w_}" for s, w_ in G]); a.tick_params(axis="x", length=0); fs.grid(a); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=4); a.set_ylim(0, 116); a.set_yticks([0, 50, 100]); a.set_xlim(-0.5, len(G) - 0.5); a.set_ylabel("percent of equal bits"); fig.legend(*a.get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False, columnspacing=1.0, handletextpad=0.4, handlelength=1.4); mark(fig, R)
    fs.save(fig, out("parts"), status=state(R), data=R, alt="Bars of pages in percent of equal bits for two data sets at a quarter and at half of the packed size. The parts make the bars shorter, except for the second corner on the ship tracks at a quarter; the grouping by price and the Hilbert curve have the shortest bars.")
def ends():
    """Fig. 6: pages with a log about other questions (ship tracks, one half of the exchange), in pages on a logarithmic axis; equal bits in their best order, which knows the usual log"""
    C = rows("change_pages.csv"); W = ("1/4", "1/2"); Q4 = (("ours, usual log", "ours, usual log", BLUE, "o"), ("ours, other log", "ours, other log", fs.RAMP[3], "s"), ("ours on a Hilbert curve, other log", "ours on a Hilbert curve, other log", "#6f6f6f", "D"), ("equal bits, usual log", "equal bits, usual log", OCHRE, "^")); D = []; fig, a = fs.new("column", 1.75)
    for i, (b, n, c, m) in enumerate(Q4):
        y = [next(float(r["pages"]) for r in C if r["bar"] == b and r["share"] == w) for w in W]; x = [j + (i - 1.5) * 0.2 for j in range(2)]; keep(a, n, a.plot(x, y, ls="", marker=m, ms=5.6, color=c, mec="#ffffff", mew=0.6, label=n, zorder=3)[0]); D += [dict(set="Ship tracks, first half", share=w, index=b, pages=v) for w, v in zip(W, y)]
        [a.annotate(f"{v:.0f}" if v >= 10 else f"{v:.1f}" if v >= 1 else f"{v:.2f}", (u, v), xytext=(0, 5), textcoords="offset points", ha="center", va="bottom", fontsize=8) for u, v in zip(x, y)]
    a.set_yscale("log"); a.set_ylim(0.015, 300); a.set_yticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"]); a.set_xlim(-0.5, 1.5); a.set_xticks([0, 1], W); a.tick_params(axis="x", length=0); a.minorticks_off(); fs.grid(a); a.set_xlabel("memory / packed size"); a.set_ylabel("pages per query"); fig.legend(*a.get_legend_handles_labels(), loc="outside lower center", ncols=2, frameon=False, columnspacing=1.0, handletextpad=0.3); mark(fig, C)
    fs.save(fig, out("ends"), status=state(C), data=D, alt="Pages per query on a logarithmic axis at a quarter and at half of the packed size. With a log about other questions the index with blocks grouped by price reads far more pages than with the usual log, at a quarter of the packed size even more than equal codes, and with blocks along a Hilbert curve fewer.")
def synthetic():
    """Supplement: synthetic boxes, one property at a time, pages of our index in percent of the other codes"""
    E = rows("ends.csv"); PN = (("dimensions", "dimensions"), ("spread of the box sizes (standard deviation of the logarithm)", "variation of the box sizes")); D = []; fig, ax = fs.new("column", 1.9, 1, 2)
    for q, (a, (p, t)) in enumerate(zip(ax, PN)):
        Q = [r for r in E if r["panel"] == p]; x = range(len(Q)); a.axhline(100, color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=2)
        for c, u, n in (("over_equal", "equal", "in percent of equal bits"), ("over_best", "code", "in percent of the best other code")): k = fs.look(NAME[u]); a.fill_between(x, [100 * float(r[c + "_low"]) for r in Q], [100 * float(r[c + "_high"]) for r in Q], color=k["color"], alpha=0.16, lw=0); keep(a, n, a.plot(x, [100 * float(r[c]) for r in Q], color=k["color"], ls=k["ls"], marker=k["marker"], ms=4.6, mec="#ffffff", mew=0.6, lw=1.4, label=n)[0]); D += [dict(panel=t, x=r["x"], line=n, percent=round(100 * float(r[c]), 1)) for r in Q]
        a.set_xticks(list(x), [f"{float(r['x']):g}" for r in Q]); a.set_ylim(0, 112); a.set_yticks([0, 50, 100], ["0", "50", "100"] if not q else ["", "", ""]); fs.grid(a); a.set_xlabel(t); fs.panel(a, "ab"[q], "")
    ax[0].set_ylabel("pages, percent"); fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=1, frameon=False, handletextpad=0.5); mark(fig, E); letters(ax)
    fs.save(fig, out("synthetic"), status=state(E), data=D, alt="Two line charts in percent of the pages of the other codes, over the number of dimensions and over the variation of the box sizes.")
def floor():
    """Supplement: open tests against the bound of Theorem 2"""
    R = [r for r in rows("floor.csv") if r["rule"] in ("ours", "equal") and float(r["floor"]) > 0]; R = [r for r in R if r["set"] == ("Ship tracks" if any(x["set"] == "Ship tracks" for x in R) else R[0]["set"])]; Q = sorted(R, key=lambda r: (("1/4", "1/2").index(r["share"]), ("ours", "equal").index(r["rule"]))); Y = [i + 0.5 * (i // 2) for i in range(len(Q))]; fig, a = fs.new("column", 1.75); lo = 10 ** np.floor(np.log10(min(float(r["floor"]) for r in Q)) - .3)
    for y, r in zip(Y, Q): f, o = float(r["floor"]), float(r["open_tests"]); s = fs.look(NAME[r["rule"]]); a.barh([y], [f - lo], 0.62, left=lo, color=GREY, zorder=2); a.plot([f, o], [y, y], color=s["color"], lw=1.4, zorder=3); keep(a, f"{r['share']}, {r['rule']}", a.plot([o], [y], marker=s["marker"], ms=6, color=s["color"], mec="#ffffff", mew=0.6, zorder=4)[0]); a.annotate(f"{o / f:.1f} times" if o / f < 10 else f"{o / f:.0f} times", (o, y), xytext=(6, 0), textcoords="offset points", ha="left", va="center", fontsize=8)
    a.set_xscale("log"); a.set_xlim(lo, 6 * max(float(r["open_tests"]) for r in Q)); a.set_yticks(Y, [f"{r['share']}, {'ours' if r['rule'] == 'ours' else 'equal bits'}" for r in Q]); a.invert_yaxis(); a.tick_params(axis="y", length=0); a.minorticks_off(); xt = [10.0 ** i for i in range(-2, 7) if lo <= 10.0 ** i <= 6 * max(float(r["open_tests"]) for r in Q)]; a.set_xticks(xt, [f"{x:,g}" for x in xt]); fs.grid(a, "x"); a.set_xlabel("open tests per query; grey: below the bound"); mark(fig, R)
    fs.save(fig, out("floor"), status=state(R), data=R, alt="For two budgets and two codes, a grey bar up to the bound and a dot at the open tests per query on a logarithmic axis. Our index lies close to its bound, equal bits far from theirs.")
if __name__ == "__main__":
    F = dict(case=case, block=block, memory=memory, cuts=cuts, cold=cold, growth=growth, parts=parts, ends=ends, floor=floor, synthetic=synthetic)
    for n in sys.argv[1:] or F: F[n](); print("drawn", n)
