# Kutu

**An exact index for millions of boxes (intervals in many dimensions, for example place, time and speed of trips) that keeps a few bits per bound in memory and spends them where your past queries cut.**

Maintained by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation.

<!-- project: badges -->
[![Code: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![verification](https://github.com/ilkimaydar/Kutu/actions/workflows/ci.yml/badge.svg)](https://github.com/ilkimaydar/Kutu/actions/workflows/ci.yml)
[![Quickstart in Colab](https://img.shields.io/badge/Colab-Quickstart-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Kutu/blob/main/Kutu_Quickstart.ipynb)
[![Benchmarks in Colab](https://img.shields.io/badge/Colab-Benchmarks-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Kutu/blob/main/Kutu_Benchmarks.ipynb)
[![Demo](https://img.shields.io/badge/Hugging_Face-Demo-FFD21E)](https://huggingface.co/spaces/ilkimaydar/Kutu-demo)
<!-- end -->

**Kutu** (Turkish for "box") is an index for millions of boxes with many dimensions, for example trips with a place, a time and a speed range. The exact boxes may lie on a disk; in memory every bound has only a few bits, and past queries decide which bounds get them.

<p align="center"><img src="results_kutu/figures/case.png" width="560" alt="Nine sides of one block of 512 species records. For each side: where the limits of past queries fell, how many there were, how much they weigh, and the bits that the side gets if all sides share equally and if the bits follow the queries. Both spend 57 bits per box; 79 boxes have to be read from the disk with equal bits, 26 with bits by cuts."></p>

One block of 512 species records. Both ways spend 57 bits per box. With equal bits the query has to read 79 boxes from the disk, with bits where past queries cut 26.

1. **Bits go where queries cut** (`Index`). For every block of 512 boxes the index counts how often the ends of logged queries fall into the range of a side, and weighs each end by the share of the boxes that pass the other limits of its query. A side gets one more bit each time this count doubles. Sides that nobody limits get none.
2. **One price for everything.** The same threshold, expected reads saved per bit, decides the order of a block and which boxes share it.

**Older work.** Giving bits by the logarithm of a count is older: C. Faloutsos and S. Christodoulakis chose the bits of the words in signature files for text this way ([1985](https://www.vldb.org/conf/1985/P165.PDF)). Kutu counts something else, the ends of range queries, and it counts them for every side of every block.

Every answer is exact: if the codes cannot decide a box, its exact bounds are looked at, and these looks are what the index saves.

## Installation and quick start

```bash
# Python 3.10 or newer, numpy, and g++ on Linux
pip install git+https://github.com/ilkimaydar/Kutu
# one to two minutes at the first use, most of them for building the index library
python -m kutu.selftest
```

```python
import numpy as np
from kutu import Index

g = np.random.default_rng(1)
# 20,000 boxes, four dimensions
low = g.random((20_000, 4), dtype=np.float32)
high = low + g.exponential(0.01, low.shape).astype(np.float32)
ask = lambda k: [{"x": (a, a + 0.02), "time": (b, b + 0.1)} for a, b in g.random((k, 2))]

# what was asked before, what is asked next
log, later = ask(200), ask(100)
for rule in ("bits by cuts", "equal bits"):
    index = Index(low, high, log, bits=32, names=["x", "y", "speed", "time"], rule=rule)
    a = index.search(later)
    print(f"{rule:12s} {a.counts.mean():.0f} boxes per query, "
          f"{a.undecided.mean():.1f} exact boxes looked at, {a.pages.mean():.1f} pages read")
# row numbers of the boxes
print(index.search({"x": (0.30, 0.32), "time": (0.5, 0.6)})[:8], "...")
```

prints

```text
bits by cuts 62 boxes per query, 0.8 exact boxes looked at, 0.8 pages read
equal bits   62 boxes per query, 151.6 exact boxes looked at, 18.2 pages read
[ 212 1011 1740 1836 2463 2516 2907 3299] ...
```

Relations: `"intersects"`, `"inside"`, `"contains"` and `"equals"`; an open end is `None`.

### In place of a guess: our comparison on your boxes

The methods that we compared with are part of the package. Each of them learns from your log and gets the memory that our index uses:

```python
import numpy as np
from kutu import compare

g = np.random.default_rng(2)
low = g.random((20_000, 4), dtype=np.float32)
high = low + g.exponential(0.01, low.shape).astype(np.float32)
log, later = ([{0: (a, a + 0.05), 3: (b, b + 0.1)} for a, b in g.random((k, 2))]
              for k in (100, 50))
methods = ["bits by cuts", "equal bits", "one weight per dimension", "packed R-tree",
           "query-driven blocks"]
for row in compare(low, high, log, later, bits=32, methods=methods):
    # the first call builds the published methods (one to two minutes)
    print(f"{row['method']:26s} {row['pages per query']:5.2f} pages per query, "
          f"{row['bytes per box']} bytes per box")
```

prints

```text
bits by cuts                0.70 pages per query, 4.68 bytes per box
equal bits                 18.98 pages per query, 4.72 bytes per box
one weight per dimension    4.44 pages per query, 4.7 bytes per box
packed R-tree               5.14 pages per query, 4.63 bytes per box
query-driven blocks         9.78 pages per query, 4.51 bytes per box
```

## What we measured

Pages of exact boxes (4,096 bytes each) that a query reads if it counts the boxes that meet it. Memory is given as a share of the packed size: the space of the exact boxes after packing without loss, the least that they need on the disk. Every method learns from the same past queries, and every answer is exact.

| boxes | memory | one weight per dimension | zone maps | R-tree with a page cache | Kutu |
|---|---|---|---|---|---|
| species records (GBIF), requests of real users: 10,187,267 boxes, 8 dimensions | a quarter | 468 | 762 | 183 | **171** |
|  | half | 134 | 95.7 | 101 | **95.6** |
| ship tracks: 7,800,669 boxes, 9 dimensions | a quarter | 10.6 | 1.98 | **1.51** | 2.90 |
|  | half | 0.117 | 0.527 | 0.412 | **0.026** |
| ship windows: 3,656,104 boxes, 17 dimensions | a quarter | **0.105** | 3.81 | 2.74 | 0.119 |
|  | half | **0.010** | 2.29 | 1.99 | **0.010** |
| gull tracks: 89,631 boxes, 6 dimensions | a quarter | 4.10 | 12.2 | 9.22 | **1.52** |
|  | half | 0.411 | 6.02 | 5.11 | **0.189** |

"One weight per dimension" is that older law with one weight for each dimension, the same in all blocks. Among the codes our index reads clearly fewer pages on two of the three test sets and on the gull tracks, the set on which we developed it; on the ship windows one weight per dimension is as good, with its blocks in the order of an R-tree. (The rule of that name in this package has its blocks along a curve; there it read 1.3 pages per query on the windows at a quarter of the packed size, and ours 0.12.) On the species records, with the requests of real users, the R-tree with a page cache is level with ours, and with half of the packed size the zone maps are as well. In these runs a missing day or taxon had a fraction as its mark, so that days and taxa did not count as whole numbers; with whole numbers as marks our index reads 89 pages at a quarter and 4.7 at half, the R-tree with a page cache 156 and 83 ([`study/results/whole_marks`](study/results/whole_marks)). A second sample of 5,387 requests, drawn at random from all downloads and run with the first marks, leaves us ahead of the other codes at all three sizes that we ran, but at a quarter an index without codes then reads fewer pages, 163 against 189, and with requests of a year earlier it does so at every size. More rivals, intervals and other sizes of the memory: [`results_kutu/tables/tables.md`](results_kutu/tables/tables.md).

## Where it does not help

* **Queries that return the boxes themselves.** Every box of the answer has to be read then, whatever the codes say, and on three of our four data sets an R-tree that caches pages read fewer pages. The index is for counts and identifiers: maps, statistics, the pruning of blocks.
* **Users who come back to the same places.** An index without codes can keep these pages in memory. On the ship tracks, with a quarter of the packed size, it reads 1.5 pages per query and ours 2.9. On the species records the outcome depends on how a missing value is marked (see above).
* **Much memory.** With three quarters of the packed size, an R-tree with a page cache reads 24 pages per request of the GBIF users and ours 68, each in its best order of the boxes and with the first marks for missing values.
* **Small requests from a cold disk.** For 50 million species records, the R-tree with a page cache answers in 14 ms and our index in 34 ms.
* **Disks that fetch neighbouring pages in one go.** We count pages. If a gap of up to 32 pages is simply read along, the picture is less good for us: with a quarter of the packed size our index stays ahead of the other rules on the ship tracks only, and a request on the species records costs 23 reads with ours, 14 with an index without codes and 12 with the best published index.
* **Another subject tomorrow.** The bits follow past queries. With a log about other questions the index reads 38 pages per query on the ship tracks, more than the 15 of equal bits. Build it again when the questions change.
* **New places.** The blocks of the default rule follow the places that the log asks for. Begin with the rule `"bits by cuts, blocks along a curve"` if you do not know where the next questions fall: it gives the same bits to blocks along a Hilbert curve, and reads 2.1 pages in place of 2.9 on the ship tracks, though more on the gull tracks. If every question limits the same few dimensions, the two are close: on the ship windows the default rule read 0.12 pages per query and the curve 0.18, a difference that may be chance.
* **Queries that fall everywhere alike.** On synthetic boxes the advantage over one weight per dimension is smaller: our index reads 0.69 to 0.96 times its pages.
* **Boxes that come one by one.** Data are meant to arrive in batches, because a new box forces its block to be written again.

## Notebooks for Google Colab

[`Kutu_Quickstart.ipynb`](Kutu_Quickstart.ipynb) builds indexes over 200,000 boxes with six dimensions and shows what memory buys with each rule. [`Kutu_Benchmarks.ipynb`](Kutu_Benchmarks.ipynb) repeats our measurements: it runs the tests of the index, computes the main table again from the rows of every query, loads the gull tracks and counts their pages again, one line each, PASS or FAIL. A processor is enough, and no sign-in to any service is needed.

## Reproducing the experiments

### Hardware

| part | machine | time |
|---|---|---|
| package, verification, tables, figures | any Linux computer with two processors, AVX2 and g++ | minutes |
| all runs | Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3 | 305 minutes together |

No graphics processor was used. Counts of pages do not depend on the machine; times from a cold disk do.

### 1. Set-up and verification

```bash
git clone https://github.com/ilkimaydar/Kutu && cd Kutu
pip install ".[dev]"
# the statements behind the method on small cases, index against brute force
python verify_kutu_theory.py
# sources, all methods against a loop over all boxes, tables, figures
python verify_kutu_harness.py
```

### 2. The runs

[`results_kutu/runs.md`](results_kutu/runs.md) is the table of the 18 runs with their commands and minutes, 305 minutes together. `python run_kutu_benchmarks.py --run NAME` starts one inside [`study/`](study), the complete archive of the experiments. The data come from their public addresses with checksums.

### 3. Tables and figures from the stored results

```bash
python export_kutu_tables.py       # results_kutu/tables/tables.md
python plot_kutu_figures.py        # results_kutu/figures/*.pdf and *.png
```

## Results in this repository

* [`results_kutu/tables/`](results_kutu/tables): the numbers behind our tables and figures as CSV and JSON, `tables.json` (how each table is printed), `tables.md`.
* [`results_kutu/figures/`](results_kutu/figures): our figures.
* [`study/results/`](study/results): what every run wrote, with the pages of every query and method (not only means); [`study/results/bench/`](study/results/bench) holds the raw counts of our comparison of fourteen published indexes. [`study/results/RUNS.md`](study/results/RUNS.md) says what each run holds.

## Structure

* [`kutu/`](kutu): the package. `index.py` (index, comparison), `engine/` (the index `boxbits.hpp`, one C++17 header, that of the experiments but for twelve lines, so that every run builds the same index, with any number of threads; `api.cpp`, its interface for Python; `bbcli.cpp`, the command line tool of the experiments; `kit/`, the published methods), `selftest.py`.
* [`study/`](study): programs, plan and results of the experiments, and the checks of the statements behind the method; start with [`study/README.md`](study/README.md) and [`study/DATA_SOURCES.md`](study/DATA_SOURCES.md) (addresses, versions, checksums and licences of all public data).
* [`project.json`](project.json) with name, author, version and addresses; [`sync_metadata.py`](sync_metadata.py) writes them into all other files.
* [`verify_kutu_theory.py`](verify_kutu_theory.py), [`verify_kutu_harness.py`](verify_kutu_harness.py), [`run_kutu_benchmarks.py`](run_kutu_benchmarks.py), [`export_kutu_tables.py`](export_kutu_tables.py), [`plot_kutu_figures.py`](plot_kutu_figures.py), [`figures/`](figures) (the programs of the figures), [`tests/`](tests) (the index against brute force on small sets that hypothesis draws, `python -m pytest tests`).

## Questions and faults

Open an issue at https://github.com/ilkimaydar/Kutu/issues with the command, its whole output and the versions of Python, numpy and g++, or write to ilkim.aydar@udc.edu.

## Citation

<!-- project: citation -->
```bibtex
@software{aydar2026kutu,
  author = {Aydar, Ilkim},
  title = {Kutu: exact index for millions of boxes that keeps a few bits per bound and spends them where past queries cut},
  year = {2026},
  version = {0.1.0},
  url = {https://github.com/ilkimaydar/Kutu},
  note = {a manuscript that describes the method is in preparation}
}
```
<!-- end -->

## Licence

Programs: [MIT](LICENSE). Texts, plans, figures and results: [CC BY 4.0](LICENSE-TEXTS.md). No data of others are contained apart from the parts named in [`THIRD_PARTY.md`](THIRD_PARTY.md).

## How it was made

Claude (Anthropic), a generative artificial intelligence system, wrote and ran the programs under the direction of the authors, who take full responsibility for the content.
