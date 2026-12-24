# Our tables
Written by `export_kutu_tables.py` from the files in this folder. "open": this run was not finished when the version was made.

**datasets** (`datasets.csv`)

| Data set | One box is | Million boxes | Dims. | Limited | Queries | Per query | Whose queries |
|---|---|---|---|---|---|---|---|
| GBIF records | a species record with its uncertainty | 10.2 | 8 | 6 | 4,212 | 2.0 | users of GBIF |
| Ship tracks | a vessel between two reports | 7.8 | 9 | 7 | 1,440 | 4.7 | speed regulation, and ours |
| Ship windows | a vessel during 16 minutes | 3.7 | 17 | 5 | 300 | 5.0 | ours, from gate to gate |
| Gull tracks | a gull between two fixes | 0.1 | 6 | 6 | 2,568 | 3.7 | ours, by period and region |

**table main** (`table_main.csv`)

| Data set | Mem. | Other codes: Equal | Other codes: One weight | Published indexes: CR-tree | Published indexes: Query blocks | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other, 95% interval: best other code | Ours by price / other, 95% interval: no codes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 623 | 468 | 2010 | 1390 | 1570 | 250 | 171 | 195 | 0.36 [0.28, 0.47] | 0.68 [0.54, 0.87] |
|  | 1/2 | 519 | 134 | 1900 | 1090 | 1430 | 140 | 95.6 | 72.8 | 0.71 [0.56, 0.92] | 0.68 [0.50, 0.97] |
| Ship tracks | 1/4 | 16.5 | 10.6 | 6.43 | 11.0 | 4.19 | 1.96 | 2.90 | 2.06 | 0.27 [0.24, 0.31] | 1.48 [1.13, 1.96] |
|  | 1/2 | 10.3 | 0.117 | 6.42 | 10.8 | 3.58 | 1.19 | 0.0264 | 0.0229 | 0.22 [0.15, 0.31] | 0.02 [0.01, 0.04] |
| Ship windows | 1/4 | 3.07 | 0.105 | 3.53 | 6.69 | 7.37 | 2.97 | 0.119 | – | 1.14 [0.71, 1.88] | 0.04 [0.02, 0.06] |
|  | 1/2 | 1.70 | 0.00952 | 3.53 | 6.69 | 7.37 | 2.97 | 0.00952 | – | 1.00 [0.00, 1.00] | 0.00 [0.00, 0.01] |
| Gull tracks | 1/4 | 6.26 | 4.10 | 9.43 | 20.9 | 20.1 | 9.22 | 1.52 | 2.77 | 0.37 [0.34, 0.41] | 0.17 [0.15, 0.18] |
|  | 1/2 | 1.14 | 0.411 | 6.99 | 15.6 | 14.6 | 5.11 | 0.189 | 0.192 | 0.46 [0.35, 0.57] | 0.04 [0.03, 0.05] |

**cost** (`cost.csv`)

| Step or part | Ship tracks | GBIF, 50 million |
|---|---|---|
| Building, bits by cuts (ours) (s) | 20 | 65 |
| Building, one weight, learned (s) | 11 | 67 |
| Building, one weight, counted (s) | 1.7 | 8.1 |
| Building, equal bits (s) | 9.2 | 4.9 |
| Building, R-tree (s) | 10 | 62 |
| Codes and directory (bytes per box) | 9.7 | 7.3 |
| Packed boxes, our order (bytes per box) | 13 | 14 |
| Packed boxes, R-tree (bytes per box) | 19 | 11 |

**bench** (`bench.csv`)

| Dimensions | Limited dimensions | Settings | Best single method | Its ratio | Query-driven blocks | CR-tree | Byte scan | Best of the three |
|---|---|---|---|---|---|---|---|---|
| 2 to 4 | 1 | 54 | query-driven blocks | 1.11 | 1.11 | 1.48 | 5.42 | 1.07 |
|  | 2 | 54 | CR-tree | 1.06 | 1.60 | 1.06 | 18.49 | 1.04 |
|  | 3 or 4 | 42 | CR-tree | 1.07 | 3.53 | 1.07 | 43.90 | 1.07 |
| 6 and 8 | 1 | 30 | query-driven blocks | 1.05 | 1.05 | 3.15 | 1.86 | 1.01 |
|  | 2 | 30 | query-driven blocks | 1.07 | 1.07 | 1.51 | 2.82 | 1.02 |
|  | 3 or 4 | 30 | CR-tree | 1.16 | 1.66 | 1.16 | 7.62 | 1.04 |
|  | 6 or 8 | 30 | CR-tree | 1.21 | 4.25 | 1.21 | 19.36 | 1.10 |
| 16 and 24 | 1 | 42 | zone maps | 1.16 | 1.20 | 5.52 | 2.47 | 1.06 |
|  | 2 | 42 | query-driven blocks | 1.09 | 1.09 | 2.83 | 3.08 | 1.03 |
|  | 3 or 4 | 42 | query-driven blocks | 1.21 | 1.21 | 1.62 | 4.92 | 1.04 |
|  | 6 or 8 | 42 | CR-tree | 1.15 | 2.06 | 1.15 | 8.96 | 1.05 |
|  | 16 or more | 42 | CR-tree | 1.24 | 5.38 | 1.24 | 16.52 | 1.17 |
| 40 | 1 | 12 | byte scan | 1.52 | 1.71 | 23.94 | 1.52 | 1.03 |
|  | 2 | 12 | query-driven blocks | 1.38 | 1.38 | 12.25 | 1.67 | 1.01 |
|  | 3 or 4 | 12 | query-driven blocks | 1.19 | 1.19 | 5.73 | 2.04 | 1.01 |
|  | 6 or 8 | 12 | query-driven blocks | 1.18 | 1.18 | 2.09 | 2.58 | 1.04 |
|  | 16 or more | 24 | CR-tree | 1.89 | 3.63 | 1.89 | 5.59 | 1.24 |

**S fixed** (`S_fixed.csv`)

| Comparison | Criterion | GBIF | Ship tracks | Ship windows | Gull tracks | Outcome |
|---|---|---|---|---|---|---|
| Pages, a quarter: ours relative to best other code | at most 0.80 on GBIF and on both ship sets | 0.36 [0.28, 0.47] | 0.27 [0.24, 0.31] | 1.14 [0.71, 1.88] | 0.37 [0.34, 0.41] | not reached |
| Pages, a quarter: ours relative to better index without codes | at most 0.50 on GBIF and on the ship tracks | 0.68 [0.54, 0.87] | 1.48 [1.13, 1.96] | 0.04 [0.02, 0.06] | 0.17 [0.15, 0.18] | failed |
| Pages, a quarter: ours relative to best published index | at most 0.50 on GBIF and on the ship tracks | 0.12 [0.09, 0.19] | 0.69 [0.39, 1.28] | 0.03 [0.02, 0.05] | 0.16 [0.15, 0.18] | not reached |
| Pages, half: ours relative to best other code | at most 0.80 on GBIF and on both ship sets | 0.71 [0.56, 0.92] | 0.22 [0.15, 0.31] | 1.00 [0.00, 1.00] | 0.46 [0.35, 0.57] | not reached |
| Pages, half: ours relative to better index without codes | at most 0.50 on GBIF and on the ship tracks | 0.68 [0.50, 0.97] | 0.02 [0.01, 0.04] | 0.00 [0.00, 0.01] | 0.04 [0.03, 0.05] | not reached |
| Pages, half: ours relative to best published index | at most 0.50 on GBIF and on the ship tracks | 0.09 [0.06, 0.14] | 0.01 [0.00, 0.01] | 0.00 [0.00, 0.01] | 0.03 [0.02, 0.04] | reached |
| Time from a cold disk, half: ours relative to best other code | at most 0.80 | 0.90 [0.63, 1.68] | 0.61 [0.44, 0.85] | – [–, –] | – [–, –] | not reached |
| Time from a cold disk, half: ours relative to better index without codes | at most 0.50 | 2.28 [1.64, 3.91] | 0.09 [0.07, 0.12] | – [–, –] | – [–, –] | not reached |
| Pages, a quarter: old requests in the log relative to requests of the test years | at most 1.25 | 1.12 [1.01, 1.26] | – [–, –] | – [–, –] | – [–, –] | reached |
| Pages, a quarter: log of one kind of query, ours relative to equal bits on a Hilbert curve | at most 1.25 | – [–, –] | 0.45 [0.41, 0.50] | – [–, –] | – [–, –] | reached |
| Pages, half: old requests in the log relative to requests of the test years | at most 1.25 | 1.11 [1.02, 1.22] | – [–, –] | – [–, –] | – [–, –] | reached |
| Pages, half: log of one kind of query, ours relative to equal bits on a Hilbert curve | at most 1.25 | – [–, –] | 0.10 [0.09, 0.11] | – [–, –] | – [–, –] | reached |
| Bits for one page per query: ours relative to equal bits | at most 0.85 | – [–, –] | – [–, –] | – [–, –] | 0.54 [0.52, 0.56] | reached on this set |
| Bits for one page per query: ours relative to one weight per dimension | below 1 | – [–, –] | – [–, –] | – [–, –] | 0.67 [0.64, 0.70] | reached on this set |

**S rules** (`S_rules.csv`)

| Rule | GBIF, 1/4 | GBIF, 1/2 | Ship tracks, 1/4 | Ship tracks, 1/2 | Windows, 1/4 | Windows, 1/2 | Gulls, 1/4 | Gulls, 1/2 |
|---|---|---|---|---|---|---|---|---|
| Equal bits | 623 | 519 | 16.5 | 10.3 | 3.07 | 1.70 | 6.26 | 1.14 |
| One weight per dimension, how often asked | 519 | 148 | 12.0 | 0.522 | 1.29 | 0.00952 | 4.10 | 0.451 |
| One weight per dimension, learned | 468 | 134 | 10.6 | 0.117 | 0.105 | 0.00952 | 4.23 | 0.411 |
| One corner finer | – | 672 | – | 11.5 | – | 2.20 | – | 1.78 |
| Best subset of the sides | – | 456 | – | 4.82 | – | 0.195 | – | 1.31 |
| Exact values for a few sides | – | 303 | – | 21.9 | – | 3.62 | – | 9.01 |
| One number per block (IQ-tree) | – | 475 | – | 2.92 | – | 1.35 | – | 1.18 |
| Edge lengths (A-tree) | – | 525 | – | 15.1 | – | 1.76 | – | 3.40 |
| Spread (VA+-file) | – | 628 | – | 14.8 | – | 1.53 | – | 3.33 |
| How often asked (Rotem et al., first step) | – | 481 | – | 8.20 | – | 0.00952 | – | 1.18 |
| No log, second corner from the first | – | 318 | – | 2.54 | – | 0.867 | – | 0.853 |
| Our index | 171 | 95.6 | 2.90 | 0.0264 | 0.119 | 0.00952 | 1.52 | 0.189 |

**S same** (`S_same.csv`)

| Data set | Memory | Ours | One weight per dimension | Ratio | Equal bits | Ratio | No codes | Ratio |
|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 195 | 468 | 0.42 [0.34, 0.49] | 815 | 0.24 [0.18, 0.30] | 250 | 0.78 [0.61, 1.02] |
|  | 1/2 | 72.8 | 134 | 0.54 [0.50, 0.59] | 667 | 0.11 [0.09, 0.13] | 140 | 0.52 [0.40, 0.71] |
| Ship tracks | 1/4 | 2.06 | 14.4 | 0.14 [0.13, 0.16] | 75.3 | 0.03 [0.02, 0.03] | 1.96 | 1.05 [0.84, 1.35] |
|  | 1/2 | 0.0229 | 0.117 | 0.20 [0.13, 0.27] | 18.9 | 0.00 [0.00, 0.00] | 1.19 | 0.02 [0.01, 0.03] |
| Gull tracks | 1/4 | 2.77 | 5.56 | 0.50 [0.48, 0.52] | 22.1 | 0.13 [0.12, 0.13] | 9.22 | 0.30 [0.28, 0.32] |
|  | 1/2 | 0.192 | 0.411 | 0.47 [0.39, 0.54] | 5.28 | 0.04 [0.03, 0.05] | 5.11 | 0.04 [0.03, 0.05] |

**S requests** (`S_requests.csv`)

| Data set | Mem. | Equal bits | One weight | No codes | CR-tree | Query blocks | Zone maps | Ours | Ours, curve | Ours / best other code | Ours / no codes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 23.2 | 22.0 | 16.8 | 70.8 | 31.6 | 36.5 | 23.3 | 23.8 | 1.06 [0.81, 1.34] | 1.39 [0.91, 2.13] |
|  | 1/2 | 22.3 | 20.0 | 8.45 | 67.5 | 29.2 | 31.8 | 13.8 | 11.7 | 0.69 [0.61, 0.79] | 1.63 [1.34, 2.06] |
| Ship tracks | 1/4 | 2.37 | 2.15 | 0.553 | 1.78 | 1.35 | 0.840 | 1.15 | 1.72 | 0.53 [0.47, 0.59] | 2.07 [1.73, 2.47] |
|  | 1/2 | 2.06 | 0.109 | 0.411 | 1.78 | 1.27 | 1.82 | 0.0264 | 0.0222 | 0.24 [0.16, 0.33] | 0.06 [0.04, 0.11] |
| Ship windows | 1/4 | 1.19 | 0.0952 | 1.19 | 1.91 | 1.81 | 2.05 | 0.100 | – | 1.05 [0.65, 1.72] | 0.08 [0.05, 0.12] |
|  | 1/2 | 1.03 | 0.00952 | 1.19 | 1.91 | 1.81 | 2.05 | 0.00952 | – | 1.00 [0.00, 1.00] | 0.01 [0.00, 0.02] |
| Gull tracks | 1/4 | 1.00 | 0.796 | 1.01 | 1.76 | 7.41 | 6.97 | 0.865 | 1.50 | 1.09 [1.01, 1.17] | 0.85 [0.79, 0.92] |
|  | 1/2 | 0.466 | 0.234 | 0.857 | 1.50 | 6.11 | 5.79 | 0.0794 | 0.104 | 0.34 [0.28, 0.40] | 0.09 [0.07, 0.11] |

**S limited** (`S_limited.csv`)

| Requests | Number | Best other code, 1/4 | Best other code, 1/2 | No codes, 1/4 | No codes, 1/2 |
|---|---|---|---|---|---|
| one dimension limited | 356 | 0.35 [0.19, 0.57] | 0.89 [0.56, 1.30] | 1.59 [1.04, 2.83] | 1.10 [0.61, 2.20] |
| two dimensions limited | 237 | 0.34 [0.24, 0.46] | 0.80 [0.57, 1.05] | 0.56 [0.41, 0.78] | 0.67 [0.42, 1.15] |
| three dimensions limited | 292 | 0.38 [0.28, 0.47] | 0.40 [0.23, 0.66] | 0.53 [0.28, 0.76] | 0.46 [0.29, 0.81] |
| four dimensions limited | 91 | 0.53 [0.26, 0.68] | 0.45 [0.29, 0.56] | 0.32 [0.17, 0.45] | 0.27 [0.22, 0.42] |
| at most one percent of the boxes as answer | 923 | 0.29 [0.21, 0.40] | 0.70 [0.50, 0.97] | 0.71 [0.50, 1.02] | 1.11 [0.75, 1.67] |

**S sweeps** (`S_sweeps.csv`)

| Property | Value | Ours | Best other code | Ratio | Equal bits | Ratio |
|---|---|---|---|---|---|---|
| number of dimensions | 4 | 46.8 | 53.3 | 0.88 [0.85, 0.91] | 55.3 | 0.85 [0.82, 0.88] |
|  | 8 | 98.4 | 103 | 0.96 [0.91, 1.01] | 127 | 0.77 [0.74, 0.81] |
|  | 16 | 61.6 | 75.2 | 0.82 [0.79, 0.84] | 136 | 0.45 [0.43, 0.48] |
|  | 32 | 1.08 | 1.33 | 0.81 [0.74, 0.88] | 58.5 | 0.02 [0.02, 0.02] |
| variation of the box sizes | 0 | 62.0 | 83.9 | 0.74 [0.71, 0.77] | 184 | 0.34 [0.31, 0.36] |
|  | 1 | 98.4 | 103 | 0.96 [0.91, 1.01] | 127 | 0.77 [0.74, 0.81] |
|  | 2 | 177 | 238 | 0.74 [0.73, 0.76] | 260 | 0.68 [0.66, 0.70] |
|  | 3 | 293 | 427 | 0.69 [0.67, 0.70] | 476 | 0.62 [0.60, 0.63] |

**milliseconds per counting query from a cold disk, memory about half of the packed size** (`cold_now.csv`)

| Boxes | Index | ms | Median | Reads |
|---|---|---|---|---|
| Ship tracks | ours | 0.257 [0.205, 0.337] | 0.172 | 0.0500 |
|  | one weight per dimension, counted | 0.422 [0.325, 0.543] | 0.202 | 0.203 |
|  | equal bits | 2.80 [1.94, 3.75] | 0.495 | 2.34 |
|  | zone maps | 4.30 [2.99, 5.75] | 0.345 | 3.71 |
|  | no codes: packed R-tree with a page cache | 2.82 [1.92, 3.86] | 0.255 | 1.35 |
| GBIF, 50 million | ours | 25.6 [20.0, 32.6] | 15.9 | 36.0 |
|  | one weight per dimension, counted | 28.3 [12.9, 49.0] | 0.759 | 37.0 |
|  | equal bits | 30.3 [12.6, 56.9] | 0.977 | 46.5 |
|  | zone maps | 26.4 [17.8, 40.5] | 13.2 | 27.8 |
|  | no codes: packed R-tree with a page cache | 11.2 [5.57, 18.4] | 0.553 | 23.2 |

**the order of the boxes, with the bits of our index** (`orders.csv`)

| Boxes | Memory / packed size | Order | Pages | Pages, grouped by price | Ratio |
|---|---|---|---|---|---|
| GBIF records | 1/4 | rtree | 987 | 171 | 5.79 [3.93, 7.74] |
|  |  | hilbert | 195 | 171 | 1.14 [0.89, 1.45] |
|  | 1/2 | rtree | 293 | 95.6 | 3.06 [2.02, 3.96] |
|  |  | hilbert | 72.8 | 95.6 | 0.76 [0.62, 0.95] |
| Ship tracks | 1/4 | rtree | 6.00 | 2.90 | 2.07 [1.87, 2.33] |
|  |  | hilbert | 2.06 | 2.90 | 0.71 [0.65, 0.79] |
|  | 1/2 | rtree | 0.301 | 0.0264 | 11.42 [8.44, 16.70] |
|  |  | hilbert | 0.0229 | 0.0264 | 0.87 [0.61, 1.23] |
| Gull tracks | 1/4 | rtree | 3.26 | 1.52 | 2.14 [1.97, 2.33] |
|  |  | hilbert | 2.77 | 1.52 | 1.81 [1.68, 1.97] |
|  | 1/2 | rtree | 0.464 | 0.189 | 2.46 [1.99, 3.22] |
|  |  | hilbert | 0.192 | 0.189 | 1.02 [0.87, 1.22] |

**a log about other questions, ship tracks** (`change_pages.csv`)

| Memory / packed size | Index and log | Pages per query |
|---|---|---|
| 1/4 | ours, usual log | 0.0597 |
|  | ours, other log | 38.0 |
|  | ours on a Hilbert curve, other log | 14.5 |
|  | equal bits, usual log | 15.3 |
|  | equal bits on a Hilbert curve | 83.9 |
| 1/2 | ours, usual log | 0.0361 |
|  | ours, other log | 2.20 |
|  | ours on a Hilbert curve, other log | 1.26 |
|  | equal bits, usual log | 9.22 |
|  | equal bits on a Hilbert curve | 21.8 |
