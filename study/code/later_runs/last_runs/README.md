# The last runs: a second sample of requests, and records that lack a value

Five short runs on the species records, each with a plan that was fixed before any count. The index is the same in all of them, and nothing was tuned on their results.

| run | plan | question | what came |
|---|---|---|---|
| `second_sample`, `second_sample_b` | `PLAN_S3.md` | do the results for requests of real users hold for requests that were drawn at random from all downloads? | our index still reads fewer pages than the other codes at all three sizes of the memory; against an index without codes we read more pages at a quarter of the packed size, and with requests of a year earlier at every size |
| `known_values` | `PLAN_S4.md` | does our lead come from records without a day, a place or a taxon? | no: without them it is larger |
| `known_rivals` | `PLAN_S5.md` | what do the indexes without codes read on these records? | the index without codes hardly less than before, so that ours is far ahead at half of the packed size |
| `whole_marks` | `PLAN_S6.md` | what did our marks for a missing value cost? | much: a missing day or taxon had a fraction as its mark, and one fraction is enough for the index to treat the whole dimension as fractions |

The second sample ran in two notebooks, because the last of its ten parts did not end in the first one; `study/results/second_sample` holds the joined rows. It, the times from a cold disk and all other results on the species records were made with the first marks.

`bash go.sh RUN` lays the files of a run over the programs in `study/code` and starts it (a machine with 50 GB of memory). `bash evaluate.sh OUT` makes the tables of the second sample from the stored rows and counts the main numbers twice more with other programs. `bash evaluate.sh OUT DONE`, with the folder that `../evaluate.sh DONE` has filled, also makes those of the runs on missing values. The stored tables stand in `study/results/csv_last`; `verify_kutu_harness.py` at the top of the repository runs both and compares.
