# Plan of the runs BOX-R1a, BOX-R1b, BOX-R2x (revision after the blind reader). Written and hashed before any of these runs

the writing step, 2026-12-24. Basis: a note of ours (part B, R1 to R3), a file of ours (N1, N2). The index itself (boxbits.hpp 2281654a) is unchanged; new are the counting of rivals in `bbcli.cpp` and `kit/` and two run programs. Tested here on the first gull draw (0 wrong answers) and on mock ships. **What I have seen before the runs:** trial numbers of the first gull draw (packed pages, at a quarter: zone maps 12.3, query-driven blocks 9.5, CR-tree 7.3 pages against 1.3 of ours; at half 6.1, 6.2, 4.5 against 0.13). Nothing of GBIF or the ships.

## Commands (each job ends itself after at most 25 minutes)
| job | command | machine |
|---|---|---|
| BOX-R1a | `bash goR.sh gbif "stream:gbif8,main:gbif8,own:gbif8,curve:gbif8,split:gbif8" 23` | may share, no times |
| BOX-R1b | `bash goR.sh gulls,ais "main:gull_f,main:gull_g,main:gull_h,main:ais9,main:ais9s,main:ais_tw17,curve:gull_f,split:ais9,split:ais9s" 23` | may share, no times |
| BOX-R2x | `bash goR2.sh` | alone, times are measured |

Data, logs, test queries and memory sizes are those of BOX-S1a, S1b, S3 and S2; the programs compare the checksums of boxes and queries with the stored ones (`from_S.json`). Our own counts are not run again except on the longer stream of requests, so every ratio pairs the same queries.

## What is new
**(a) Packed pages for CR-tree, query-driven blocks, zone maps, byte scan** (both sizes, all sets). Every column of every page (values, bounds of groups, codes) is stored by the rules of our own pages: one value, offsets to the smallest value, or numbers of a small dictionary, whichever is shortest; a high side also as its difference to the low side where both stand in one page; the two sides of a point dimension once; no identifiers, because the place names the box, as in our index. *Bytes per box = bytes of the file of tight pages divided by the boxes, printed for each method.* Where a page holds all sides it is filled with as many boxes as fit; columns lie one after the other and may cross a page. The cache holds such packed pages; what says where the pieces lie is paid from its memory. Two further helps, because our queries count: a group (zone maps, query-driven blocks) or a subtree (CR-tree) whose bounds lie wholly inside the query is counted without a read. Settings: the same lists as before, at most 12 (CR-tree one more for the size of a leaf), judged by the second half of the log.
**(b) Cold disk:** ours by price, **ours along the Hilbert curve**, the best code with one weight per dimension, equal bits, the packed R-tree with a page cache; one session, 300 queries, both sets, about half of the packed size.
**(c) Caches.** The places that the log leaves free get other pages at random, which are the first to go (mean of five fillings; one filling on the cold disk). On GBIF the caches see all 2,948 newer requests in the order of time and the 314 repeated ones, each right behind its first one (the list keeps their number, not their time, and this order is the best one for a cache). Counted: the 983 requests of the tables, and beside them the whole stream. The block index may now also use groups of 16 boxes. The numbers without filling are kept.
**(d) Read operations** (gaps up to 32 pages read along) are kept for every method and budget.
**Further, if time is left:** a fifth of our memory as a page cache.

## What is read off
Ratio of means ours / rival, 95 percent bootstrap (10,000 samples of log pages, windows, queries, as before), for ours by price and along the curve; the better of the two indexes without codes on the test queries; the best published index likewise. "Clear" means that the interval leaves out one.

## What each outcome means for the manuscript
1. **Published indexes, packed.** If ours reads clearly fewer pages than each of the four in all eight cases, the sentence "Four published indexes read more pages than ours on all sets" stays, with the words "with pages packed like ours". Every case in which one of them reads fewer pages or in which the difference is not clear is named in Section 6.2, and the sentence in Sections 1 and 8 is limited to the sets where it holds. If ours loses clearly in more than two of eight cases, the claim against published indexes leaves Sections 1 and 8.
2. **Index without codes, filled cache, half of the packed size.** The abstract may say "It reads more pages than ours with memory for half of the packed boxes" only if ours is clearly better on all four sets (on GBIF for the 983 requests behind the full stream). If GBIF is not clear any more, abstract, introduction and conclusion say "on three of four sets" and name the requests of GBIF users as the case for the cache.
3. **At a quarter** the abstract names every set on which the index without codes reads clearly fewer pages, or on which there is no clear difference.
4. **Cold disk.** If the curve is not clearly slower than the grouping by price on either set, the advice to start with the curve stays and gets its time. If it is clearly slower on one, the advice names that set. If the curve is faster than the R-tree on GBIF, the sentences on the R-tree name it; if the R-tree stays clearly faster, the abstract keeps its sentence. If the curve is clearly slower than the R-tree on the ship tracks too, "shorter answers on the ship tracks" is said of the grouping only.
5. **Reads.** Abstract, introduction and conclusion call the design step a lead in pages; where it is one in read operations or in time as well, this is said with the name of the set.
6. **Title** stays in every case: it names the method, not a victory. If ours loses to a published index or to the filled cache clearly on three of four sets at both sizes, I tell the steering step before anything else is written.
A stage that does not finish is not used, and the old number stays with the blind reader's words of limitation.
