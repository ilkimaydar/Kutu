# Kutu

**Finds all boxes that meet a query box, keeps them in few bits, and spends these bits where your logged queries need them.**

Kept by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation.

<!-- project: badges -->
[![Code: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![verification](https://github.com/ilkimaydar/Kutu/actions/workflows/ci.yml/badge.svg)](https://github.com/ilkimaydar/Kutu/actions/workflows/ci.yml)
[![Quickstart in Colab](https://img.shields.io/badge/Colab-Quickstart-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Kutu/blob/main/Kutu_Quickstart.ipynb)
[![Benchmarks in Colab](https://img.shields.io/badge/Colab-Benchmarks-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Kutu/blob/main/Kutu_Benchmarks.ipynb)
[![Demo](https://img.shields.io/badge/Hugging_Face-Demo-FFD21E)](https://huggingface.co/spaces/ilkimaydar/Kutu-demo)
<!-- end -->

**Kutu** (Turkish for "box") is an index for millions of boxes with many dimensions, for example trips with a place, a time and a speed range. The exact boxes may lie on a disk; in memory every bound has only a few bits, and past queries decide which bounds get them.

1. **Bits go where queries cut** (`Index`). For every block of 512 boxes the index counts how often the ends of logged queries fall into the range of a side, and weighs each end by the share of the boxes that pass the other limits of its query. A side gets one more bit each time this count doubles. Sides that nobody limits get none.
2. **One price for everything.** The same threshold, expected reads saved per bit, decides the order of a block and which boxes share it.

Every answer is exact: if the codes cannot decide a box, its exact bounds are looked at, and these looks are what the index saves.

## Installation and quick start

```bash
pip install git+https://github.com/ilkimaydar/Kutu      # Python 3.10 or newer, numpy, and g++ on Linux
python -m kutu.selftest  # builds the index library at the first use (up to a minute), then seconds
```

```python
import numpy as np
from kutu import Index

g = np.random.default_rng(1)
low = g.random((100_000, 4), dtype=np.float32)                           # 100,000 boxes, four dimensions
high = low + g.exponential(0.01, low.shape).astype(np.float32)
ask = lambda k: [{"x": (a, a + 0.02), "time": (b, b + 0.1)} for a, b in g.random((k, 2))]

log, later = ask(200), ask(100)                                          # what was asked before, what is asked next
for rule in ("ours", "equal bits"):
    index = Index(low, high, log, bits=32, names=["x", "y", "speed", "time"], rule=rule)
    a = index.search(later)
    print(f"{rule:11s} {a.counts.mean():.0f} boxes per query, {a.undecided.mean():.1f} exact boxes looked at, {a.pages.mean():.1f} pages read")
print(index.search({"x": (0.30, 0.32), "time": (0.5, 0.6)})[:8], "...")   # row numbers of the boxes
```

Relations: `"intersects"`, `"inside"`, `"contains"` and `"equals"`; an open end is `None`.

### In place of a guess: our comparison on your boxes

The methods that we compared with are part of the package. Each of them learns from your log and gets the memory that our index uses:

```python
import numpy as np
from kutu import compare

g = np.random.default_rng(2)
low = g.random((20_000, 4), dtype=np.float32); high = low + g.exponential(0.01, low.shape).astype(np.float32)
log, later = ([{0: (a, a + 0.05), 3: (b, b + 0.1)} for a, b in g.random((k, 2))] for k in (100, 50))
for row in compare(low, high, log, later, bits=32, methods=["ours", "equal bits", "one weight per dimension", "packed R-tree", "query-driven blocks"]):
    print(row)                                                           # the first call builds the published methods (one to two minutes)
```

## Notebooks for Google Colab

`Kutu_Quickstart.ipynb` builds indexes over 200,000 boxes with six dimensions and shows what memory buys with each rule. `Kutu_Benchmarks.ipynb` repeats our measurements: it runs the tests of the index, computes the main table again from the rows of every query, loads the gull tracks and counts their pages again, one line each, PASS or FAIL. A processor is enough, and no sign-in to any service is needed.

## Reproducing the experiments

### Hardware

| part | machine | time |
|---|---|---|
| package, verification, tables, figures | any Linux computer with two processors, AVX2 and g++ | minutes |
| all runs | Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3 | see the table below |

No graphics processor was used. Counts of pages do not depend on the machine; times from a cold disk do.

### 1. Set-up and verification

```bash
git clone https://github.com/ilkimaydar/Kutu && cd Kutu
pip install ".[dev]"
python verify_kutu_theory.py       # the statements behind the method on small cases, index against brute force
python verify_kutu_harness.py      # sources, all methods against a loop over all boxes, tables, figures
```

### 2. The runs

`python run_kutu_benchmarks.py --list` names every run with its command, `--run NAME` starts one inside `study/`, the complete archive of the experiments. The data come from their public addresses with checksums.

| run | what | minutes |
|---|---|---|
| S1a | pages per query, GBIF records and requests | 27.6 |
| S1b | the same, ship tracks and ship windows | 27.7 |
| S3 | the same, gull tracks and synthetic boxes | 26.4 |
| S2 | milliseconds per query from a cold disk | 16.4 |
| R1a | GBIF once more with fairer rivals: packed pages, filled caches, the whole stream of requests | 7.5 |
| R1b | the same for ship and gull tracks | 10.0 |
| R2x | cold disk once more, with blocks along the Hilbert curve | 15.3 |

### 3. Tables and figures from the stored results

```bash
python export_kutu_tables.py       # results_kutu/tables/tables.md
python plot_kutu_figures.py        # results_kutu/figures/*.pdf and *.png
```

## Results in this repository

* `results_kutu/tables/`: the numbers behind our tables and figures as CSV and JSON, `tables.json` (how each table is printed), `tables.md`.
* `results_kutu/figures/`: our figures.
* `study/results/`: what every run wrote, with the pages of every query and method (not only means); `study/results/bench/` holds the raw counts of our comparison of fourteen published indexes. `study/results/RUNS.md` says what each run holds.

## Structure

* `kutu/`: the package. `index.py` (index, comparison), `engine/` (the index `boxbits.hpp`, one C++17 header; `api.cpp`, its interface for Python; `bbcli.cpp`, the command line tool of the experiments; `kit/`, the published methods), `selftest.py`.
* `study/`: programs, plan and results of the experiments, and the checks of the statements behind the method; start with `study/README.md` and `study/DATA_SOURCES.md` (addresses, versions, checksums and licences of all public data).
* `project.json` with name, author, version and addresses; `sync_metadata.py` writes them into all other files.
* `verify_kutu_theory.py`, `verify_kutu_harness.py`, `run_kutu_benchmarks.py`, `export_kutu_tables.py`, `plot_kutu_figures.py`, `figures/` (the programs of the figures), `tests/` (the index against brute force on small sets that hypothesis draws, `python -m pytest tests`).

## Where it does not help

* **Queries that return the boxes themselves.** Every box of the answer has to be read then, whatever the codes say. On three of our four data sets an R-tree that caches pages read fewer pages; on the ship windows our index did (1.6 pages per query against 3.2, with a quarter of the packed size as memory). The index is for counts and identifiers: maps, statistics, the pruning of blocks.
* **Users who come back to the same places.** An index without codes can cache pages instead. On the ship tracks, with a quarter of the packed size as memory, it reads 1.5 pages per query, zone maps with packed pages 2.0, and our index 2.9. With half of the packed size ours is far ahead on the ship and gull tracks. For the requests of GBIF users it is not: ours reads 96 pages per request, zone maps with packed pages 96 and the index without codes 101, no clear difference, and both of them need fewer read operations. We found this only in later runs with fairer rivals (`study/code/later_runs/`).
* **Small requests from a cold disk.** For 50 million species records on a cold disk, an R-tree with a page cache answers in 14 ms, our index in 34 ms, and in 25 ms with blocks along a curve.
* **Another subject tomorrow.** The bits follow past queries. With a log about other questions, and a quarter of the packed size as memory, the index reads 38 pages per query on the ship tracks, more than the 15 of equal bits. It has to be built again when the questions change.
* **New places.** The blocks of `rule="ours"` follow the places that the log asks for. The rule `"ours, blocks along a curve"` gives the same bits to blocks along a Hilbert curve, and on the ship tracks, with a quarter of the packed size, it reads 2.1 pages per query in place of 2.9; on the gull tracks it is the other way round. Begin with it if you do not know where the next questions fall.
* **Queries that fall everywhere alike.** On synthetic boxes the advantage over one weight per dimension is smaller: our index reads 0.69 to 0.96 times its pages.
* **Boxes that come one by one.** Data are meant to arrive in batches, because a new box forces its block to be written again.

## Citation

<!-- project: citation -->
```bibtex
@software{aydar2026kutu,
  author = {Aydar, Ilkim},
  title = {Kutu: finds all boxes that meet a query box, with few bits per box},
  year = {2026},
  version = {0.1.0},
  url = {https://github.com/ilkimaydar/Kutu},
  note = {a manuscript that describes the method is in preparation}
}
```
<!-- end -->

## Licence

Programs: [MIT](LICENSE). Texts, plans, figures and results: [CC BY 4.0](LICENSE-TEXTS.md). No data of others are contained apart from the parts named in `THIRD_PARTY.md`.

## How it was made

Claude (Anthropic), a generative artificial intelligence system, wrote and ran the programs under the direction of the authors, who take full responsibility for the content.
