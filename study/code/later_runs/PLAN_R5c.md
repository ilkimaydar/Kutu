# Plan of the run BOX-R5c (second repair wave): the indexes without codes on the gull tracks with the full memory at three quarters and at the packed size. Written and hashed before the run
the repair step, 2026-12-25T06:35:03Z. Reason: in Fig. 3 (b, d) the last two points of our index and of the index without codes are one run. Our codes cannot use more than 167.4 of the 238.4 bits of a packed gull box, and the rival without codes got the memory of our index, 72 percent of the packed size with the directory. Drawn at three quarters and at one, this point says less about the cache than it could: with the memory of the whole packed file it would hold every page.

## Run (here, no job; the data are small)
Program: a file of ours, a copy of a file of ours (BOX-R1b) with one stage more in runr.py, `full:gull_f`. It counts the R-tree and the block index with the memory of the budgets 179 and 238 bits plus the directory of our index (5.17 bits per box, as at the other sizes), that is, with 23.021 and 30.396 bytes per box, caches filled up as in BOX-R1b (mean of five fillings), and once more with the memory of BOX-R1b (21.571 bytes) as a check. Same boxes, log and 600 test queries.

## Check
The two values of BOX-R1b at 21.571 bytes (R-tree 2.418 pages, 2.788 with the boxes returned; block index 2.812) have to come out again.

## What is read off
The better of the two indexes for counting queries and the R-tree for fetching queries, as at the other sizes.

## What each outcome means for the manuscript
Fig. 3 (b, d): the line of the index without codes gets these two points at three quarters and at one. The line of our index ends at the share that its codes use (0.70), and the caption says why. A value of zero pages is marked at the lower edge, as in (a) and (c). If the cache reads fewer pages than our index at one of the two sizes in (b), Section 6.2 says so.
