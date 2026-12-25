# Plan of the run BOX-R5b (second repair wave): bits that a box needs, with the rivals in their best order at every size. Written and hashed before the run
the repair step, 2026-12-25T06:20:36Z. Reason: the same as for PLAN_R5.md. Section 6.4, Fig. S2 and the last two rows of Table S2 compare the bits per box at which a counting query reads one page. For the rivals they used one fixed order of the boxes (equal bits: B, one weight per dimension: a Hilbert curve), because BOX-S3 counted the parts of the gull tracks in these orders only. Seen before this plan was written: the counts of BOX-R5a for the whole gull tracks (run here at 06:19Z), which change nothing for one weight per dimension between 89 and 119 bits, where its curve crosses one page.

## Run (here, no job; the data are small)
`bash goS.sh gulls "codes:gull_f,growthall:gull_f" 23` in lead/a file of ours: the programs of jobR3, runs.py with one stage more. `growthall` takes the same nested random parts (a half, a quarter and an eighth of the boxes, seed 7), the same log, test queries and five budgets as the stage growth of BOX-S3, and counts equal bits and the two weights per dimension in the orders B, H, R, and our index once more.

## Check
Ours, B:eqv and H:col2 have to give the numbers of BOX-S3 again, query by query.

## What is read off
At every budget the rule, order and page format of a rival with the fewest pages on the test queries. The bits for one page follow by interpolation between the budgets as in eval_short.py, the intervals from the same samples of queries, the bits per doubling from the same regression.

## What each outcome means for the manuscript
The numbers of Section 6.4, Fig. S2 and the last two rows of Table S2 become the new ones, whatever they are. If ours does not need clearly fewer bits than one weight per dimension any more, Section 6.4 says so. If an interval of the bits per doubling does not overlap any more with that of ours, the sentence on overlapping intervals is changed.
