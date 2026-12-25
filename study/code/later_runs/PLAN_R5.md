# Plan of the run BOX-R5a (second repair wave): the rivals of Fig. 3 in their best order at every size of the memory. Written and hashed before the run
the repair step, 2026-12-25T06:18:40Z. Reason: finding 05 of a last reading of our text (a file of ours). Fig. 3 draws one weight per dimension on a Hilbert curve at all sizes, because the runs BOX-S1a and S3 counted the two main budgets in all three orders and the five other budgets only in the order that was best at half of the packed size. Section 6.1 promises every rival its best order.

## Run
| job | command | machine |
|---|---|---|
| BOX-R5a | `bash goS.sh gulls,gbif "codes:gull_f,orders:gull_f,thin:gbif8:3,codes:gbif8,orders:gbif8" 23` | may share, no times |

Folder lead/a file of ours: the programs of BOX-S1a and S3 (engine boxbits.hpp 2281654a, bbcli.cpp 1115312a, unchanged); runs.py has two stages more. `codes` repeats the packed size and the 18 codes of the main table (equal bits, and the two forms of one weight per dimension, in the orders B, H, R at a quarter and at half), so that the settings are found in the same way. `orders` counts the same three rules in the same three orders at the five other budgets of Fig. 3 (gull tracks 15, 30, 89, 179, 238 bits; GBIF 8, 12, 35, 69, 92 bits). The gull tracks are also run on this machine, because their data are small.

## Check
Every value that stands already in lead/results/revision/merged (S1a gbif8, S3 gull_f) has to come out again query by query: the 18 codes at the two main budgets, B:eqv and H:col2 at the other budgets. If one differs, the reason is found before anything is drawn.

## What is read off
For every set, size and kind of query the rule, order and page format with the fewest pages on the test queries, as Table 4 does it: *equal bits* (orders B, H, R), *one weight per dimension* (both weights, orders B, H, R). Counting: mean of the pages that hold an open box, the better of whole boxes and single sides. Fetching: mean of the pages that hold an answer or an open box, whole boxes in a page (field packed_either). Our index stays the one that was fixed before the runs (blocks by price, page format chosen on the past queries).

## What each outcome means for the manuscript
1. Fig. 3 draws the new lines, and the caption says that the other codes have their best order at every size. Nothing else in the figure changes.
2. Section 6.2 names every size at which one weight per dimension or equal bits read fewer pages than our index in the counting queries of Fig. 3. The numbers at three quarters on the GBIF records follow the new line.
3. If our index is not ahead of the other codes at an eighth of the packed size on the gull tracks any more, the sentence that puts it ahead from there on is changed.
4. The sentences on fetching queries follow the new lines.
No hypothesis is tested, and no criterion of Table S2 is touched.
