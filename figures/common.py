"""Names, colours and order of the methods, the same in every figure of the paper."""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, "..", "results_kutu", "tables"); RES = SRC
sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import diagram as dg        # noqa: E402,F401
import figstyle as fs       # noqa: E402
import numpy as np          # noqa: E402,F401
OURS, EQ, CODE, BARE = "bits by cuts (ours)", "equal bits", "one weight per dimension", "no codes, page cache"
fs.register(EQ, CODE, BARE, ours=OURS)
NAME = {"ours": OURS, "equal": EQ, "code": CODE, "bare": BARE, "crtree": "CR-tree", "blocks": "query-driven blocks", "curve": "ours, Hilbert curve"}
BLUE, OCHRE, RED, GREY, PALE = fs.SLOTS[0]["color"], fs.SLOTS[1]["color"], "#c8102e", "#d9d9d9", "#f1f1f1"
def path(name): p = os.path.join(RES, name); return p if os.path.isfile(p) else os.path.join(SRC, name)
def rows(name):
    with open(path(name), newline="") as f: return list(csv.DictReader(f))
def load(name): return json.load(open(path(name)))
def trial(r): return any(x.get("status") != "final" for x in r) if isinstance(r, list) else r.get("status") != "final"
def state(r): return "trial" if trial(r) else "final"
def mark(fig, r, text="pilot, to be replaced by the final runs"):
    if trial(r): fig.suptitle(text, x=0.995, ha="right", fontsize=8, color=RED)
def out(name): return os.path.join(os.environ.get("FIGURE_FOLDER", HERE), name)
def keep(ax, name, art, kind="lines"): fs._reg(ax)[kind].append((name, art)); return art          # a series that is not drawn by figstyle itself: its values go into the file beside the figure, too
def letters(axes):
    """before saving: in the file beside the figure every series gets the letter of its panel, so that no two have the same name (the legend stays as it is)"""
    for z, a in zip("abcdefgh", axes): f = getattr(a, "_fs", {}); [f.__setitem__(k, [(f"{z}: {n}", x) for n, x in v]) for k, v in f.items()]
