# Plan of BOX-02b: time on a cold disk, alone on its machine
Written and hashed before the run in Colab. BOX-02b replaces BOX-02, which was never run. The counts of pages are in BOX-03c and BOX-04c (`PLAN_COUNTS.md`).
Why a new plan: in BOX-02 the exact R-tree kept its boxes as floats, and its page cache started empty. A reader can do better without any code: pack the pages without loss and give the memory to a cache that the logged requests have filled. On the pilot sets
(AIS6, GULL6; 106,409 and 89,631 boxes) this rival needs no more requests than our codes on AIS6 below a third of the exact size, and at half of the exact size it needs 2.4 to 8.1 times as many (four query draws). So the large run must contain it, and the budgets are given as shares of the exact size.

## What changes against BOX-02 (engine 9; the codes and their rules are those of engine 8)
- Exact boxes lie in pages of 4 KB that are packed without loss, for every method: a column of a page is one value, offsets to its smallest value, or numbers of a dictionary; an upper corner may be kept as difference to the lower one.
  Pages are filled one after the other in the order of the boxes. L = bits per box of the exact R-tree packed this way, measured first in the run. Budgets: S = L/4 and L/2 bits per box.
- Rival "packed R-tree": leaf pages packed like that; groups of 64 boxes or of the size of a page, whichever reads fewer pages for the log. With a page cache (CLOCK) as large as our codes and directory together. The cache holds what the training requests left in it, one after the other in the order of the log, and goes on learning during the test.
- Reading: neighbouring pages in one request, gaps of up to 32 pages (128 KB) are read along, at most 1 MB per request, for every method (idea: Seeger, Larson, McFadyen, VLDB 1993).
- Query after query, every index once per query, the starting index moves on, so that a slower minute of the disk hits all of them. Every index has its own file. A control read must take more than 0.2 ms after the filler (1.54 times the memory) and is repeated at the end.
- Large set G100: the first 100,000,000 records of the same seeded order of snapshot files (its first 27 files are the set gbif8). The frozen requests are carried over by the names of the taxa: a request for one taxon asks for the same taxon in the tree of all files, a request for several taxa for the span from the first to the last of them.
  Same split by time: oldest 30 percent train. If the machine cannot hold 100,000,000 boxes, 50,000,000.

## Runs
1. ais9: time in memory (boxes as floats) and cold disk. 2. gbif8: time in memory. 3. G100: size, building time, counts, cold disk.
Cold disk: 300 test queries with 1 answer up to 1 percent of the boxes, drawn with seed 5, in the order of the log; eqv, rot2, col2, autou (ours, not sorted) and auto (ours) at both budgets; packed R-tree without cache and with caches of both sizes; for comparison ours at L/2 and the exact R-tree (without cache and with the larger one) with boxes as floats.

## Criteria, fixed now
- **H2** mean time per query on the cold disk at L/2: ours / best of {eqv, rot2, col2} at most 0.80 and ours / packed R-tree with a cache of the same bytes at most 0.50, on G100 and ais9. Failure: above 0.95 of the best other code on one of them. This replaces the budget "16 d bits" and the rival "exact R-tree with an equally large cache" of H2 in DESIGN.md
  version 2; the limits are unchanged.
Reported without a claim: L/4; pages and requests; building time and bytes; time in memory against exact trees with 64, 128 and 256 boxes per leaf, a full scan and a one-byte sketch per side. Intervals: 95 percent bootstrap, 10,000 samples, over log pages (GBIF) and windows of a zone (ais9).
No wrong answer is allowed: all methods must agree on every query, and the 300 cold queries are checked against brute force. Failed criteria are reported.
