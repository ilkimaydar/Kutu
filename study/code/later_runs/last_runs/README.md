# The last runs: a second sample of requests, records that lack a value, and the species records once more

Eight runs on the species records, each with a plan that was fixed before its counts. The index is the same in all of them, and nothing was tuned on their results.

| run | plan | question | what came |
|---|---|---|---|
| `second_sample`, `second_sample_b` | `PLAN_S3.md` | do the results for requests of real users hold for requests that were drawn at random from all downloads? | see `repeat_second_sample` |
| `known_values` | `PLAN_S4.md` | does our lead come from records without a day, a place or a taxon? | no: over the other codes it is as clear without them |
| `known_rivals` | `PLAN_S5.md` | what do the indexes without codes read on these records? | clearly more pages than ours at half of the packed size; at a quarter the difference is not clear |
| `whole_marks` | `PLAN_S6.md` | what did our marks for a missing value cost? | much: a missing day or taxon had a fraction as its mark, and one fraction is enough for the index to treat the whole dimension as measurements |
| `repeat_first_sample` | `PLAN_M.md` | what do all methods read with whole numbers as marks, first sample of requests? | ours reads 0.58 times the pages of an index without codes at a quarter of the packed size and 0.15 times at half |
| `repeat_second_sample` | `PLAN_M.md` | the same with the second sample and the year before it | 1.37 times at a quarter and 0.14 times at half: at a quarter the two samples disagree, and both results are clear |
| `repeat_cold_disk` | `PLAN_M.md` | how long do requests take from a cold disk with these marks? | no clear difference between our index and an R-tree with a page cache |
| none, stored runs alone | `PLAN_T0.md` | are blocks grouped by price faster for requests that come back to a taxon or a region of the log? | no: from a cold disk blocks along a curve were clearly faster for these, too, 6.2 against 16.0 ms for 86 of the 300 requests; the grouping reads fewer pages, as clearly for requests that do not come back |

The three repeated runs took the place of the first ones. In `study/results` their rows stand under the names of the first runs: S1a, R1a, `second_sample`, and the species records in S2, S2y, R2x and R5a. What stood there before is kept in `study/earlier_version/fractions_as_marks`. The marks are moved by `study/code/marks.py`; records, requests, programs and rivals are the same. Seven checks had to pass before we read a ratio, for example that the old marks bring the stored counts back and that no answer is wrong.

`bash go.sh RUN` lays the files of a run over the programs in `study/code` and starts it (a machine with 50 GB of memory). `bash evaluate.sh OUT` makes the tables of the second sample from the stored rows and counts the main numbers twice more with other programs. It also splits the stored times and counts of both orders of the blocks by requests that come back to the log (`eval_returning.py`; `returning.csv` in `study/results/csv_last`). `recount_returning.py` counts this once more with other code: all 28 ratios agree, and all verdicts but one (pages at half of the packed size, first sample, requests that come back: the interval ends at 1.03 in the first count and at 0.99 in the second, so we call this lead not clear). `bash evaluate.sh OUT DONE`, with the folder that `../evaluate.sh DONE` has filled, also makes those on missing values. The stored tables stand in `study/results/csv_last`; `verify_kutu_harness.py` at the top of the repository runs both and compares.
