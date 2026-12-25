# The later runs: fairer rivals

After the first runs a blind reader of our text asked for fairer rivals. The plan of the later runs, with the meaning of each outcome, was fixed before them (`PLAN_R1.md`). Our index and its code are the same as before. New is how the rivals are counted: the pages of the published indexes are packed like ours, the caches of the indexes without codes are filled up, and on the species records they see the whole stream of newer requests, repeated ones included. The run on the cold disk times our codes in both forms, with blocks grouped by the log and with blocks along a Hilbert curve.

Three more runs give every rival its best order of the boxes at every size of the memory (`PLAN_R5.md`, `PLAN_R5b.md`, `PLAN_R5c.md`, each fixed before its run). The first runs had counted the other codes in all three orders at two sizes only, and in one order at the five others. `runs_r5a.py`, `runs_r5b.py` and `runr_r5c.py` are the programs of the first and the later runs with these stages added; all counts that stood already came out again, query by query (`eval_r5.py` compares them first).

This folder holds only the files that are new or that differ from `study/code/`. To repeat a run, lay them over a copy of that folder:

```
cp -r study/code work && cp -r study/code/later_runs/* work/ && cd work
bash goR.sh gbif "stream:gbif8,main:gbif8,own:gbif8,curve:gbif8,split:gbif8" 23
bash goR.sh gulls,ais "main:gull_f,main:gull_g,main:gull_h,main:ais9,main:ais9s,main:ais_tw17,curve:gull_f,split:ais9,split:ais9s" 23
bash goR2.sh                                                              # milliseconds from a cold disk: the machine must be alone
```

`bash evaluate.sh OUT` in this folder puts the new rivals into copies of the first results and runs all evaluation programs again; the tables are those of `study/results/csv_later/`. The raw counts, one row per query, stand in `study/results/R1a`, `R1b`, `R5a`, `R5b` and `R5c`, the times of the cold disk in `R2x`. The commands of the three last ones stand in the table of runs on the front page of the repository.
