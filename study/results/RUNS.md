# The runs behind the manuscript
**The species records were run again on 26 December 2026, with whole numbers as marks for a missing value** (runs repeat_first_sample, repeat_second_sample and repeat_cold_disk, plan `../code/later_runs/last_runs/PLAN_M.md`). From them come S1a, R1a and second_sample, the rows `gbif8` of R5a and S2y, the folders `gbif50` of S2 and R2x, and every row on species records in `csv`, `csv_later` and `csv_last`. The commands and minutes below are those of the first runs; what these brought for the species records stands in `../earlier_version/fractions_as_marks/`. Two results still have fractions as marks: W1, a drawing and a description, and BOX-02b, which no table uses.

| run | what | command (in `code/`) |
|---|---|---|
| S1a | pages per query, GBIF records | `bash goS.sh gbif "thin:gbif8:3,main:gbif8,parts:gbif8,years:gbif8,older:gbif8,curve:gbif8,floors:gbif8" 26.5` |
| S1b | the same for the ship tracks (two halves) and the ship windows | `bash goS.sh ais "main:ais9,main:ais9s,main:ais_tw17,parts:ais9,parts:ais9s,dims:ais9,older:ais9,older:ais9s,older:ais_tw17,curve:ais9,growth:ais9,floors:ais9,floors:ais9s" 26.5` |
| S3 | the same for the gull tracks (three draws of queries), synthetic boxes | `bash goS.sh gulls "main:gull_f,main:gull_g,main:gull_h,parts:gull_f,parts:gull_g,parts:gull_h,older:gull_f,older:gull_g,older:gull_h,curve:gull_f,growth:gull_f,ends:-,floors:gull_f,floors:gull_g,floors:gull_h" 26.5` |
| S2 | milliseconds per query from a cold disk | `bash goS2.sh` (the machine must be alone) |
| W1 | the running case of Fig. 1 and the cuts per side | `python3 run.py out --sets gbif,ais` in `code/running_case` with the files of `earlier_version/` and the loaders beside it |
| BOX-02b | the earlier version of the index at 100 million boxes | `bash go2b.sh` in `earlier_version/` with the loaders of `code/` beside it |
| R1a, R1b, R2x | later runs with fairer rivals: packed pages for the published indexes, filled caches, on the species records the whole stream of requests; the cold disk once more, with blocks along a curve. All tables with these rivals: `csv_later/`; those with the first ones: `csv/` | see `../code/later_runs/README.md` |
| bench | fourteen published indexes on 34 made-up sets with 2 to 40 dimensions: pages, times, bytes, answers, 10,146 rows, one for each combination of set, kind of query and method (`bench/published_indexes.csv`) | the methods are those of `kit/`; two processors (Intel Xeon 2.80 GHz), one thread |
| second_sample, second_sample_b, known_values, known_rivals, whole_marks | short runs on the species records: a second sample of requests, records that lack a value, a trial with whole numbers as marks; tables in `csv_last/` | `bash go.sh RUN` in `../code/later_runs/last_runs/`, see the README there |
| repeat_first_sample, repeat_second_sample, repeat_cold_disk | all runs on the species records once more, with whole numbers as marks; these two folders hold the logs and the control, the rows stand in the folders named above | the same |

The last argument of `goS.sh` is the number of minutes after which nothing new is started; give 60 if you want every stage. Every run prints the checksums of its programs and data, keeps the pages of every query in `per_query.npz`, and compares every answer with a loop over all boxes. `python3 eval_short.py CSVDIR S1a S1b S3 S2 BOX-02b` makes the tables, intervals and verdicts (this program was fixed before the first result was read), `rules_short.py CSVDIR S1a S1b S3` the table of all rules, `keys_short.py CSVDIR` the number keys of the manuscript, and `extra_short.py CSVDIR results` the further numbers of the text (medians, the two halves of the ship tracks, other orders of the boxes, the cache during the test, the table of the comparisons that were fixed before the runs). `extra_short.py` expects the folders as `S1a/out`, `S1b/out`, `S3/out`, `S2/out`; here they lie without the last level, so make links first: `for r in S1a S1b S3 S2; do mkdir -p tmp/$r; ln -s ../../results/$r tmp/$r/out; done`, then use `tmp` in place of `results`.

## What each run holds
| run | minutes | complete | cut off by its own time limit, not used in the manuscript |
|---|---|---|---|
| S1a | 27.7 | all stages | |
| S1b | 27.8 | main table (both halves of the ship tracks, ship windows), parts, changed log, all rules | the rivals at the five further budgets, growth, bounds |
| S3 | 26.4 | main table for three draws, parts, all rules, seven budgets, growth, sweeps over the number of dimensions and the variation of the box sizes | evenness of the queries, relation, bounds |
| S2 | 16.6 | both sets | |
| W1 | 6.3 | candidates for the example of Figs. 1 and 2, cuts of every side of every block; the manuscript uses candidate 4 of `gbif8`. The values of the 512 records of a candidate are not stored here, because every GBIF record has a licence of its own; `code/running_case/run.py` writes them again (`gbif8_blocks.npz`) | |
| BOX-02b | | cold disk with 100 million boxes, earlier version of the index and of its rivals; no table of ours uses it | |

Machine of all runs: Google Colab, 8 virtual processors (AMD EPYC 7B12), 51 GB of memory. Of 344,681 answers in S1a, S1b and S3 none differs from the count over all boxes.
