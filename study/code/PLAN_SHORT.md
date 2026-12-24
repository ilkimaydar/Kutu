# Plan of the short set BOX-S1a, BOX-S1b, BOX-S2, BOX-S3 (addendum to DESIGN.md version 5). Written and hashed before any of these runs
Order 3 of the owner: short runs beside the long ones. Engine 11 is frozen and unchanged (boxbits.hpp 2281654a, bbcli.cpp 1115312a, bbtest.cpp 0e155986, kit as in BOX-03h); so are the loaders, the frozen list of requests and the queries. No count of engine 11 on a large set has been read so far. The long jobs 02d, 03h, 03i, 04j, 04k, 06c, 11b stay in the queue; a long run replaces the short one only if it is the better evidence, and both are kept.
Every job starts its own clock, begins nothing new after 26.5 minutes, ends what still runs 80 seconds later and keeps everything that is complete. The stages run in the order given here, the main table first. **What is not complete is not announced in the manuscript.**

## Runs
| job | data | stages, in this order |
|---|---|---|
| BOX-S1a, may share | GBIF: the 10,187,267 boxes of BOX-03h, the same log of 1,264 requests, every third of the 2,948 test requests (983; all 47 pages of the log) | main, parts, years, older rules, curve, floors |
| BOX-S1b, may share | vessels: 7,800,669 boxes, both halves (five zones train, five test, then exchanged), 720 test queries each; vessel windows: 3,656,104 boxes with 17 dimensions, 210 test queries | main (three sets), parts, dims, older rules, curve and growth (first half), floors |
| BOX-S3, may share | gull tracks: 89,631 boxes of the pilot, three new draws of 256 logged and 600 test queries with seeds that no run has used; synthetic boxes, 1,000,000 (fewer above 8 dimensions), 400 test queries | main, parts, older rules for the three draws, curve (first draw), ends, floors |
| BOX-S2, alone, times are measured | cold disk: the first 50,000,000 of the 100 million GBIF boxes of BOX-02b, the same 300 requests; then the vessels (300 queries), if at most 20.5 minutes have passed | one index of every kind at one budget |
BOX-W1, the running case, belongs to the set and stays as it was filed.

**main.** L = size of the exact boxes in packed pages. Memory L/2 and L/4, directory included, the same for all: ours (P:auto, rows or columns by the log); equal bits, Rotem's shares and the best weight per column, both with the second corner from the first, each in three orders and in rows or columns, *the best combination taken on the test queries*; packed R-tree and block index, both with a page cache that the log has filled; query-driven blocks, CR-tree, zone maps with the code of an independent team; a scan of one byte per side with memory for all its bytes (L/2).
Every answer is compared with a count in the boxes themselves (number and identifiers). *Less work than in the long jobs:* the settings of the block index (order, layout) and of the published methods are chosen by the log on a sample of about one million boxes, then built on all boxes; the block index chooses its group size there. **older rules:** the other eight rules at L/2 in two orders, as in the long jobs. **parts:** bits per side and block; one sorted side; blocks by the price; the best column rule and equal bits in our blocks. **curve:** L/16, L/8, 3L/8, 3L/4, L.
**years:** the test requests fall into two halves by every other page of the log; an index that learned from all requests of one half (same years) is asked the requests of the other. **dims:** the log knows one of the three families of vessel queries, the test asks the other two in zones that were never logged. **ends:** at L/4, one property changes at a time: 4 to 32 dimensions, spread of the box sizes, how unequally dimensions are asked, predicate. **growth:** nested subsets with 1/4, 1/16, 1/64 of the vessel boxes.
**Cold disk.** Budget 53 bits for GBIF and 73 for the vessels, half of L as BOX-02b measured it (105.95 at 100 million boxes, 146.2). On a sample of a million boxes the two best other codes and the best equal bits are chosen *by the reading of the 300 test queries themselves*, our form and the settings of the indexes without codes by the log. Timed: ours, the two best other codes, equal bits, the packed R-tree and the block index with their caches. The published methods are counted in S1a, S1b, S3 and not timed here: their code builds with one thread.
Neighbouring pages and gaps up to 128 KB are read with one request; a filler of 1.54 times the memory comes before the queries; a control read has to take more than 0.2 ms, or the run does not count. Building time per index and bytes are recorded.

## What the short set can decide
The hypotheses and their limits are those of 2026-12-24T06:21:27Z. Units of the bootstrap: log pages (GBIF), windows of a zone (vessels, windows), queries (gulls, synthetic). 10,000 samples.
| | decided by | success | failure |
|---|---|---|---|
| **P1** L/4 and L/2, ours / best other code | GBIF, vessels (both halves pooled), vessel windows | at most 0.80 on GBIF and on both others (weather is not in the short set) | above 0.95 on GBIF or on both others |
| **P2** ours / best index without codes | GBIF, vessels | at most 0.50 on both | above 0.90 on one |
| **P3** ours / best published method | GBIF, vessels | at most 0.50 on both | above 0.90 on one |
| **H2** time from a cold disk, L/2 | GBIF at 50 million boxes; vessels if there was time | at most 0.80 of the best other code and 0.50 of the best index without codes | above 0.95 of the best other code |
| **H4** other requests than logged, packed pages, L/2 and L/4 | years: old log / requests of the test years; dims: ours / equal bits on a Hilbert curve, which need no log | at most 1.25 | above 2.0 and 1.5 |
| **H3** in short: bits per box for one page of undecided boxes, packed pages, interpolated between seven budgets | GBIF, vessels (first half), gulls (first draw) | at most 0.85 of equal bits and fewer than the best single weight | above 0.95 of equal bits on one |
Gulls: reported in the same tables, no hypothesis rests on them (the boxes served the development, the queries are new). H1 (pages of floats) is the older form of P1 and H5 (zone maps) needs data that are not in the short set: neither is announced.
Verdicts come from `eval/eval_short.py`; its hash is written into DESIGN_HASH.txt before the first result is read.

## If one fails, this is printed
- **P1 fails or is not reached on a set:** the table shows the number, the abstract names the sets on which the codes win and the one on which they do not. On GBIF: "for the requests of real users, codes with one weight per dimension are as good", and the manuscript stands on the vessels, on Theorems 1 and 2 and on the bound.
- **P2 or P3 fails:** the abstract says that an index without codes (or query-driven blocks) serves this log as well with the same memory; the advice in the discussion names it.
- **H2 fails:** no sentence claims shorter times; Table 5 shows the milliseconds with the sentence "fewer pages did not lead to shorter answers here". If the disk was not cold: no times at all from this run, BOX-02b (engine 9, 100 million boxes) stands with its version named.
- **H4 fails:** the limitation goes into the abstract: "after a change of the questions the advantage is lost"; the Hilbert order is recommended for such uses.
- **H3 fails:** the sentence on the number of bits gives the numbers without a comparison.
- A ratio between success and failure is printed as it is, with its interval, and the text uses no stronger word than the interval allows.
