# Our runs
`python3 run_kutu_benchmarks.py --run NAME` starts one of them inside [`study/`](../study); `--dry` only prints its command. The minutes are those of our machine: Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3.

| name | what | minutes | command |
|---|---|---|---|
| S1a | pages per query, GBIF records and requests | 27.6 | `` cd code; bash goS.sh gbif "thin:gbif8:3,main:gbif8,parts:gbif8,years:gbif8,older:gbif8,curve:gbif8,floors:gbif8" 26.5 `` |
| S1b | the same, ship tracks and ship windows | 27.7 | `` cd code; bash goS.sh ais "main:ais9,main:ais9s,main:ais_tw17,parts:ais9,parts:ais9s,dims:ais9,older:ais9,older:ais9s,older:ais_tw17,curve:ais9,growth:ais9,floors:ais9,floors:ais9s" 26.5 `` |
| S3 | the same, gull tracks and synthetic boxes | 26.4 | `` cd code; bash goS.sh gulls "main:gull_f,main:gull_g,main:gull_h,parts:gull_f,parts:gull_g,parts:gull_h,older:gull_f,older:gull_g,older:gull_h,curve:gull_f,growth:gull_f,ends:-,floors:gull_f,floors:gull_g,floors:gull_h" 26.5 `` |
| S2 | milliseconds per query from a cold disk | 16.4 | `` cd code; bash goS2.sh `` |
| R1a | GBIF with packed pages and filled caches for the rivals, the whole stream of requests | 7.5 | `` cp -r code work; cp -r code/later_runs/* work/; cd work; bash goR.sh gbif "stream:gbif8,main:gbif8,own:gbif8,curve:gbif8,split:gbif8" 23 `` |
| R1b | the same for ship and gull tracks | 10.0 | `` cp -r code work; cp -r code/later_runs/* work/; cd work; bash goR.sh gulls,ais "main:gull_f,main:gull_g,main:gull_h,main:ais9,main:ais9s,main:ais_tw17,curve:gull_f,split:ais9,split:ais9s" 23 `` |
| R2x | cold disk once more, with blocks along the Hilbert curve | 15.3 | `` cp -r code work; cp -r code/later_runs/* work/; cd work; bash goR2.sh `` |
| R5a | the codes of the rivals in all three orders of the boxes at every size of the memory, GBIF and gull tracks | 8.6 | `` cp -r code work; cp code/later_runs/runs_r5a.py work/runs.py; cd work; bash goS.sh gulls,gbif "codes:gull_f,orders:gull_f,thin:gbif8:3,codes:gbif8,orders:gbif8" 23 `` |
| R5b | the same for parts of the gull tracks, how the bits grow (two processors of another machine) | 10.2 | `` cp -r code work; cp code/later_runs/runs_r5b.py work/runs.py; cd work; bash goS.sh gulls "codes:gull_f,growthall:gull_f" 23 `` |
| R5c | the indexes without codes with memory for three quarters and for all of the packed gull tracks (two processors of another machine) | 0.5 | `` cp -r code work; cp -r code/later_runs/* work/; cp code/later_runs/runr_r5c.py work/runr.py; cd work; bash goR.sh gulls "full:gull_f" 23 `` |
