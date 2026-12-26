# The experiments behind Kutu: programs, data sources, results

Maintained by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation. Contact: ilkim.aydar@udc.edu

This archive holds everything behind the numbers of our experiments: the C++ index, all rival methods, the programs that load the public data, the runs, the raw result of every run, and one notebook that checks the main numbers.

## Start here
The notebook `Kutu_Benchmarks.ipynb` at the top of the repository repeats the main measurements and says PASS or FAIL for each number.

## Folders
| folder | content |
|---|---|
| `code/` | `boxbits.hpp` the index (one header, C++17); `bbcli.cpp` command line tool with all rules, orders, page forms, caches, cold runs; `bbtest.cpp` tests against brute force; `kit/` the published methods (Qd-tree, CR-tree, zone maps, byte scan) written after their papers in a separate session of the same AI system, without use of the index, see the head of every file for its deviations from the article it follows; `loaders.py`, `prep*.py` data and queries; `marks.py` the marks for a missing value; `runs.py`, `run_s2.py` the runs; `eval_short.py` tables, intervals, verdicts (fixed before the results were read); `rules_short.py`, `keys_short.py`, `extra_short.py` further tables and the number keys of the manuscript; `goS.sh`, `goS2.sh` one command per run; `PLAN_SHORT.md` hypotheses and limits, fixed before the runs |
| `results/` | one folder per run with `result.json` (all rows) and `per_query.npz` (pages per query and method); `csv_later/` and `csv_last/` the numbers of the tables and figures, `csv/` the same with the rivals of the first runs, `csv/keys.json` and `csv_later/keys.json` single numbers with their source; `RUNS.md` commands, minutes, and what each run holds |
| `theory/` | programs that test every statement of our experiments on small instances, with their logs |
| `earlier_version/` | the first version of the index (blocks of an R-tree, whole boxes in a page), which gave the times for 100 million boxes; `fractions_as_marks/` our results on the species records before they were run again on 26 December 2026 |

## Marks for a missing value
Many species records lack a day, a depth or another value. The index needs a number there, and we take one below the smallest known value. In our first runs this was a fraction for days and taxa too, and one fraction makes the index treat a whole dimension as measurements. `code/marks.py` puts a whole number in its place. Every result on the species records in `results/` comes from runs with whole numbers, except W1 (one block as an example, and how often past queries cut each side) and BOX-02b (the first version of the index).

## By hand
```
cd code
F="-O3 -march=native -std=c++17 -fopenmp -pthread"
g++ $F -o bbtest bbtest.cpp && ./bbtest 6                               # tests against brute force
for f in registry trees zonemap scan grid2l hint; do g++ $F -DNO_BOOST -c -o kit_$f.o kit/$f.cpp; done
g++ $F -DWITH_KIT -o bbcli bbcli.cpp kit_*.o                             # the tool; without the published methods: g++ $F -o bbcli bbcli.cpp
python3 prep_gulls.py data                                               # gull tracks, 24 MB from GitHub
python3 runs.py ./bbcli data out "main:gull_f" --threads 8               # one row of the main table, about a minute
python3 eval_short.py csv out                                            # tables and verdicts
```
The runs of our experiments are `bash goS.sh gbif "thin:gbif8:3,main:gbif8,..." 26.5` and so on; the exact commands stand in `results/RUNS.md`. For the species records, `python3 marks.py data/gbif8` comes between the loading and the counting; `code/later_runs/last_runs/go.sh` does it. Python needs numpy, pandas and pyarrow (tested with 2.4.6, 2.2.3 and 23.0.1), g++ 13 with OpenMP and AVX2.

A single call, for example: `./bbcli data/gull_f.box data/gull_f.tr data/gull_f.te P:auto:119:b,H:col2:119:b reps=0 prof=1 brute=1`. `P:auto:S` is our index with S bits per box and blocks grouped by price, `H:auto:S` the same with blocks along a Hilbert curve, the order that we recommend, `col2` and `rot2` give each dimension one weight, `eqv` gives every side the same number of bits; the first letter is the order of the boxes. The head of `bbcli.cpp` lists all names. File formats: boxes are two int64 (n, d) and n rows of 2d float32 (low sides, high sides); queries are two int64 and per query one byte for the relation, d bytes for the limits that are given, d low and d high float32.

## Data
All data are public and are fetched from their official addresses with size and SHA-256; nothing is stored here except two lists of GBIF requests, one of 4,212 and one of 21,246. See `DATA_SOURCES.md`.

## Licence
Programs: MIT. Texts, plans and results: CC BY 4.0. See the front page of the repository; the data keep the licences of their owners.

## How this archive was made
Claude (Anthropic), a generative artificial intelligence system, wrote and ran the code under the direction of the authors, who take full responsibility for it.
