# Our tables
Written by `export_kutu_tables.py` from the files in this folder.

**the data sets and their queries** (`datasets.csv`)

| Data set | One box is | Million boxes | Dimensions | Ever limited | Queries | Limited per query | Whose queries |
|---|---|---|---|---|---|---|---|
| GBIF records | a species record with its uncertainty | 10.2 | 8 | 6 | 4,212 | 2.0 | users of GBIF |
| Ship tracks | a vessel between two reports | 7.8 | 9 | 7 | 1,440 | 4.7 | speed regulation, and ours |
| Ship windows | a vessel during 16 minutes | 3.7 | 17 | 5 | 300 | 5.0 | ours, from gate to gate |
| Gull tracks | a gull between two fixes | 0.1 | 6 | 6 | 2,568 | 3.7 | ours, by period and region |

**pages per counting query: our index beside other codes, published indexes and an index without codes** (`table_main.csv`)

| Data set | Mem. | Other rules: Equal | Other rules: One weight | Published indexes: CR-tree | Published indexes: Qd-tree | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other: Best other rule | Ours by price / other: No codes | Ours along the curve / other: Best other rule | Ours along the curve / other: No codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 548 | 444 | 1,220 | 470 | 690 | 163 | 94.0 | 205 | 0.21 [0.17, 0.26] | 0.58 [0.39, 0.82] | 0.46 [0.38, 0.60] | 1.25 [0.95, 1.70] |
|  | 1/2 | 464 | 120 | 194 | 227 | 87.8 | 93.7 | 14.5 | 36.6 | 0.12 [0.08, 0.17] | 0.15 [0.08, 0.27] | 0.31 [0.24, 0.36] | 0.39 [0.25, 0.62] |
| Ship tracks | 1/4 | 16.5 | 10.6 | 3.88 | 2.97 | 1.98 | 1.51 | 2.90 | 2.06 | 0.27 [0.24, 0.31] | 1.92 [1.45, 2.59] | 0.19 [0.18, 0.21] | 1.36 [1.08, 1.78] |
|  | 1/2 | 10.3 | 0.117 | 2.96 | 1.97 | 0.527 | 0.412 | 0.0264 | 0.0229 | 0.22 [0.15, 0.31] | 0.06 [0.03, 0.12] | 0.20 [0.13, 0.27] | 0.06 [0.03, 0.11] |
| Ship windows | 1/4 | 3.07 | 0.105 | 2.77 | 3.74 | 3.81 | 2.74 | 0.119 | 0.176 | 1.14 [0.71, 1.88] | 0.04 [0.03, 0.06] | 1.68 [0.95, 3.12] | 0.06 [0.03, 0.10] |
|  | 1/2 | 1.70 | 0.00952 | 2.28 | 2.20 | 2.29 | 1.99 | 0.00952 | 0.0143 | – | <0.01 [0.00, 0.01] | – | 0.01 [0.00, 0.02] |
| Gull tracks | 1/4 | 6.26 | 4.10 | 7.43 | 10.1 | 12.2 | 9.22 | 1.52 | 2.77 | 0.37 [0.34, 0.41] | 0.17 [0.15, 0.18] | 0.67 [0.64, 0.72] | 0.30 [0.28, 0.32] |
|  | 1/2 | 1.14 | 0.411 | 4.46 | 6.44 | 6.02 | 5.11 | 0.189 | 0.192 | 0.46 [0.35, 0.57] | 0.04 [0.03, 0.05] | 0.47 [0.39, 0.54] | 0.04 [0.03, 0.05] |

**building the index: seconds and sizes** (`cost.csv`)

| Step or part | Ship tracks | GBIF, 50 million |
|---|---|---|
| Building, ours, blocks by price (s) | 19 | 65 |
| Building, ours, Hilbert curve (s) | 12 | 21 |
| Building, one weight, learned (s) | 9.7 | 64 |
| Building, equal bits (s) | 8.8 | 4.5 |
| Building, R-tree (s) | 8.9 | 59 |
| Codes and directory (bytes per box) | 9.7 | 7.4 |
| Packed boxes, our order (bytes per box) | 13 | 13 |
| Packed boxes, R-tree (bytes per box) | 19 | 11 |

**synthetic settings by the number of limited dimensions: which index reads the fewest pages** (`bench.csv`)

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

**comparisons with a criterion fixed in advance, and what came** (`S_fixed.csv`)

| Comparison | Mem. | Criterion | GBIF | Ship tracks | Ship windows | Gull tracks | Outcome |
|---|---|---|---|---|---|---|---|
| Pages: ours relative to best other rule | 1/4 | at most 0.80, GBIF and ship sets | 0.21 [0.17, 0.26] | 0.27 [0.24, 0.31] | 1.14 [0.71, 1.88] | 0.37 [0.34, 0.41] | not reached |
|  | 1/2 | at most 0.80, GBIF and ship sets | 0.12 [0.08, 0.17] | 0.22 [0.15, 0.31] | – | 0.46 [0.35, 0.57] | not reached |
| Pages: ours relative to better index without codes | 1/4 | at most 0.50, GBIF and ship tracks | 0.58 [0.39, 0.82] | 1.92 [1.45, 2.59] | 0.04 [0.03, 0.06] | 0.17 [0.15, 0.18] | failed |
|  | 1/2 | at most 0.50, GBIF and ship tracks | 0.15 [0.08, 0.27] | 0.06 [0.03, 0.12] | <0.01 [0.00, 0.01] | 0.04 [0.03, 0.05] | reached |
| Pages: ours relative to best published index | 1/4 | at most 0.50, GBIF and ship tracks | 0.20 [0.12, 0.36] | 1.46 [1.13, 1.98] | 0.04 [0.03, 0.06] | 0.21 [0.19, 0.23] | failed |
|  | 1/2 | at most 0.50, GBIF and ship tracks | 0.16 [0.09, 0.28] | 0.05 [0.03, 0.08] | <0.01 [0.00, 0.01] | 0.04 [0.03, 0.06] | reached |
| Time from a cold disk: ours relative to best other rule | 1/2 | at most 0.80 | 0.79 [0.48, 1.61] | 0.50 [0.27, 0.86] | – | – | reached |
| Time from a cold disk: ours relative to better index without codes | 1/2 | at most 0.50 | 1.60 [0.97, 3.06] | 0.10 [0.07, 0.16] | – | – | not reached |
| Pages: old requests in the log relative to requests of the test years | 1/4 | at most 1.25 | 1.28 [0.94, 1.92] | – | – | – | not reached |
|  | 1/2 | at most 1.25 | 2.84 [1.98, 4.85] | – | – | – | failed |
| Pages: log of one kind of query, ours relative to equal bits on a Hilbert curve | 1/4 | at most 1.25 | – | 0.45 [0.41, 0.50] | – | – | reached |
|  | 1/2 | at most 1.25 | – | 0.10 [0.09, 0.11] | – | – | reached |
| Bits for one page per query: ours relative to equal bits | – | at most 0.85 | – | – | – | 0.54 [0.52, 0.56] | reached on this set |
| Bits for one page per query: ours relative to one weight per dimension | – | below 1 | – | – | – | 0.67 [0.64, 0.70] | reached on this set |

**pages per counting query of every rule that divides the bits** (`S_rules.csv`)

| Rule | GBIF, 1/4 | GBIF, 1/2 | Ship tracks, 1/4 | Ship tracks, 1/2 | Windows, 1/4 | Windows, 1/2 | Gulls, 1/4 | Gulls, 1/2 |
|---|---|---|---|---|---|---|---|---|
| Equal bits | 548 | 464 | 16.5 | 10.3 | 3.07 | 1.70 | 6.26 | 1.14 |
| One weight per dimension, how often asked | 453 | 153 | 12.0 | 0.522 | 1.29 | **0.00952** | 4.10 | 0.451 |
| One weight per dimension, learned | 444 | 120 | 10.6 | 0.117 | **0.105** | **0.00952** | 4.23 | 0.411 |
| One corner finer | – | 598 | – | 11.5 | – | 2.20 | – | 1.78 |
| Best subset of the sides | – | 380 | – | 4.82 | – | 0.195 | – | 1.31 |
| Exact values for a few sides | – | 251 | – | 21.9 | – | 3.62 | – | 9.01 |
| One number per block (IQ-tree) | – | 469 | – | 2.92 | – | 1.35 | – | 1.18 |
| Edge lengths (A-tree) | – | 439 | – | 15.1 | – | 1.76 | – | 3.40 |
| Spread (VA+-file) | – | 557 | – | 14.8 | – | 1.53 | – | 3.33 |
| How often asked (Rotem et al., first step) | – | 473 | – | 8.20 | – | **0.00952** | – | 1.18 |
| No log, second corner from the first | – | 316 | – | 2.54 | – | 0.867 | – | 0.853 |
| Our index | **94.0** | **14.5** | **2.90** | **0.0264** | 0.119 | **0.00952** | **1.52** | **0.189** |

**all codes on the same blocks: pages per counting query** (`S_same.csv`)

| Data set | Memory | Ours | One weight per dimension | Ratio | Equal bits | Ratio | No codes | Ratio |
|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 205 | 447 | 0.46 [0.39, 0.53] | 707 | 0.29 [0.23, 0.36] | 163 | 1.25 [0.95, 1.70] |
|  | 1/2 | 36.6 | 120 | 0.31 [0.24, 0.36] | 593 | 0.06 [0.04, 0.08] | 93.7 | 0.39 [0.25, 0.62] |
| Ship tracks | 1/4 | 2.06 | 14.4 | 0.14 [0.13, 0.16] | 75.3 | 0.03 [0.02, 0.03] | 1.51 | 1.36 [1.08, 1.78] |
|  | 1/2 | 0.0229 | 0.117 | 0.20 [0.13, 0.27] | 18.9 | <0.01 [0.00, 0.00] | 0.412 | 0.06 [0.03, 0.11] |
| Gull tracks | 1/4 | 2.77 | 5.56 | 0.50 [0.48, 0.52] | 22.1 | 0.13 [0.12, 0.13] | 9.22 | 0.30 [0.28, 0.32] |
|  | 1/2 | 0.192 | 0.411 | 0.47 [0.39, 0.54] | 5.28 | 0.04 [0.03, 0.05] | 5.11 | 0.04 [0.03, 0.05] |

**read requests per counting query when small gaps are read along** (`S_requests.csv`)

| Data set | Mem. | Equal bits | One weight | No codes | CR-tree | Qd-tree | Zone maps | Ours | Ours, curve | Ours / best other rule | Ours / no codes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 22.4 | 21.0 | 13.9 | 18.6 | 11.2 | 15.2 | 14.6 | 23.9 | 0.69 [0.48, 0.92] | 1.05 [0.58, 1.97] |
|  | 1/2 | 21.6 | 19.0 | 8.59 | 15.4 | 9.07 | 6.75 | 5.12 | 8.01 | 0.37 [0.26, 0.49] | 0.60 [0.36, 0.96] |
| Ship tracks | 1/4 | 2.37 | 2.15 | 0.522 | 1.04 | 0.524 | 0.787 | 1.15 | 1.72 | 0.53 [0.47, 0.59] | 2.20 [1.84, 2.62] |
|  | 1/2 | 2.06 | 0.109 | 0.183 | 0.849 | 0.465 | 0.323 | 0.0264 | 0.0222 | 0.24 [0.16, 0.33] | 0.14 [0.08, 0.26] |
| Ship windows | 1/4 | 1.19 | 0.0952 | 1.15 | 1.58 | 1.32 | 1.29 | 0.100 | 0.129 | 1.05 [0.65, 1.72] | 0.09 [0.05, 0.13] |
|  | 1/2 | 1.03 | 0.00952 | 1.03 | 1.40 | 1.04 | 0.952 | 0.00952 | 0.0143 | – | 0.01 [0.00, 0.02] |
| Gull tracks | 1/4 | 1.00 | 0.796 | 1.01 | 1.56 | 1.16 | 1.04 | 0.865 | 1.50 | 1.09 [1.01, 1.17] | 0.85 [0.79, 0.92] |
|  | 1/2 | 0.466 | 0.234 | 0.857 | 1.32 | 0.922 | 0.759 | 0.0794 | 0.104 | 0.34 [0.28, 0.40] | 0.09 [0.07, 0.11] |

**GBIF requests by the number of limited dimensions: our pages divided by those of others** (`S_limited.csv`)

| Requests | Number | Best other rule, 1/4 | Best other rule, 1/2 | No codes, 1/4 | No codes, 1/2 |
|---|---|---|---|---|---|
| one dimension limited | 356 | 0.26 [0.16, 0.44] | 0.05 [0.01, 0.10] | 1.79 [0.61, 5.06] | 0.19 [0.05, 0.39] |
| two dimensions limited | 237 | 0.18 [0.12, 0.24] | 0.06 [0.03, 0.09] | 0.30 [0.19, 0.46] | 0.06 [0.03, 0.11] |
| three dimensions limited | 292 | 0.19 [0.15, 0.26] | 0.22 [0.11, 0.42] | 0.65 [0.24, 1.21] | 0.32 [0.06, 0.98] |
| four dimensions limited | 91 | 0.19 [0.14, 0.27] | 0.25 [0.09, 0.39] | 0.28 [0.14, 0.45] | 0.12 [0.03, 0.23] |
| at most one percent of the boxes as answer | 923 | 0.18 [0.14, 0.23] | 0.10 [0.04, 0.16] | 0.56 [0.28, 1.00] | 0.15 [0.05, 0.35] |

**synthetic boxes, one property changed at a time: pages per counting query** (`S_sweeps.csv`)

| Setting | Ours | Best other rule | Ratio | Equal bits | Ratio |
|---|---|---|---|---|---|
| 4 dimensions | 46.8 | 53.3 | 0.88 [0.85, 0.91] | 55.3 | 0.85 [0.82, 0.88] |
| 8 dimensions | 98.4 | 103 | 0.96 [0.91, 1.01] | 127 | 0.77 [0.74, 0.81] |
| 16 dimensions | 61.6 | 75.2 | 0.82 [0.79, 0.84] | 136 | 0.45 [0.43, 0.48] |
| 32 dimensions | 1.08 | 1.33 | 0.81 [0.74, 0.88] | 58.5 | 0.02 [0.02, 0.02] |
| variation of the sizes 0 | 62.0 | 83.9 | 0.74 [0.71, 0.77] | 184 | 0.34 [0.31, 0.36] |
| variation of the sizes 1 | 98.4 | 103 | 0.96 [0.91, 1.01] | 127 | 0.77 [0.74, 0.81] |
| variation of the sizes 2 | 177 | 238 | 0.74 [0.73, 0.76] | 260 | 0.68 [0.66, 0.70] |
| variation of the sizes 3 | 293 | 427 | 0.69 [0.67, 0.70] | 476 | 0.62 [0.60, 0.63] |

**what a count for every block adds to one weight per dimension: pages per counting query on the same blocks** (`S_count.csv`)

| Data set | Memory | Order of an R-tree: Per block | Order of an R-tree: One weight | Order of an R-tree: Ratio | Blocks by price: Per block | Blocks by price: One weight | Blocks by price: Ratio | Hilbert curve: Per block | Hilbert curve: One weight | Hilbert curve: Ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 1040 | 1440 | 0.72 [0.66, 0.78] | 176 | 328 | 0.54 [0.46, 0.60] | 259 | 447 | 0.58 [0.51, 0.64] |
|  | 1/2 | 300 | 461 | 0.65 [0.57, 0.75] | 18.2 | 65.5 | 0.28 [0.18, 0.39] | 65.2 | 120 | 0.54 [0.40, 0.68] |
| Ship tracks | 1/4 | 8.03 | 10.6 | 0.76 [0.73, 0.79] | 3.38 | 12.6 | 0.27 [0.22, 0.31] | 4.42 | 14.4 | 0.31 [0.29, 0.32] |
|  | 1/2 | 0.493 | 0.680 | 0.73 [0.63, 0.83] | 0.0521 | 0.421 | 0.12 [0.09, 0.16] | 0.0271 | 0.117 | 0.23 [0.16, 0.31] |
| Gull tracks | 1/4 | 3.97 | 4.30 | 0.92 [0.89, 0.95] | 2.11 | 5.30 | 0.40 [0.38, 0.42] | 3.80 | 5.56 | 0.68 [0.66, 0.70] |
|  | 1/2 | 0.583 | 0.705 | 0.83 [0.79, 0.87] | 0.222 | 0.314 | 0.70 [0.64, 0.76] | 0.234 | 0.411 | 0.57 [0.49, 0.64] |

**a second sample of GBIF requests, drawn at random: pages per counting request, and ratios with intervals** (`S_second.csv`)

| Requests | Mem. | One weight | Published indexes: CR-tree | Published indexes: Qd-tree | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other: Best other rule | Ours by price / other: No codes | Ours along the curve / other: Best other rule | Ours along the curve / other: No codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Main test | 1/8 | 369 | 1,850 | 628 | 1,470 | 213 | 240 | 401 | 0.65 [0.58, 0.73] | 1.13 [0.95, 1.36] | 1.09 [0.90, 1.31] | 1.89 [1.61, 2.20] |
|  | 1/4 | 299 | 1,760 | 467 | 1,190 | 138 | 188 | 227 | 0.63 [0.53, 0.75] | 1.37 [1.14, 1.70] | 0.76 [0.65, 0.88] | 1.64 [1.42, 1.95] |
|  | 1/2 | 95.0 | 1,300 | 169 | 726 | 82.0 | 11.1 | 44.4 | 0.12 [0.09, 0.14] | 0.14 [0.09, 0.20] | 0.47 [0.41, 0.53] | 0.54 [0.40, 0.78] |
| A year earlier | 1/8 | 258 | 295 | 241 | 381 | 117 | 133 | 279 | 0.52 [0.46, 0.59] | 1.14 [1.01, 1.31] | 1.08 [0.95, 1.26] | 2.39 [2.12, 2.73] |
|  | 1/4 | 209 | 244 | 187 | 322 | 83.0 | 97.6 | 157 | 0.47 [0.41, 0.54] | 1.18 [1.03, 1.37] | 0.75 [0.65, 0.89] | 1.89 [1.66, 2.20] |
|  | 1/2 | 104 | 161 | 100 | 214 | 45.6 | 5.09 | 16.8 | 0.05 [0.04, 0.06] | 0.11 [0.10, 0.13] | 0.16 [0.14, 0.19] | 0.37 [0.33, 0.42] |

**what the marks for a missing value cost on the GBIF records: pages per counting request, and ratios with intervals** (`S_known.csv`)

| Records | Mem. | One weight | Published indexes: CR-tree | Published indexes: Qd-tree | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other: Best other rule | Ours by price / other: No codes | Ours along the curve / other: Best other rule | Ours along the curve / other: No codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All, fractions as marks (first runs) | 1/4 | 468 | 1,250 | 528 | 762 | 183 | 171 | 195 | 0.36 [0.28, 0.47] | 0.93 [0.71, 1.28] | 0.42 [0.34, 0.49] | 1.06 [0.78, 1.52] |
|  | 1/2 | 134 | 177 | 245 | 95.7 | 101 | 95.6 | 72.8 | 0.71 [0.56, 0.92] | 0.95 [0.66, 1.43] | 0.54 [0.50, 0.59] | 0.72 [0.53, 1.06] |
| All, whole numbers as marks (main table) | 1/4 | 444 | 1,220 | 470 | 690 | 163 | 94.0 | 205 | 0.21 [0.17, 0.26] | 0.58 [0.39, 0.82] | 0.46 [0.38, 0.60] | 1.25 [0.95, 1.70] |
|  | 1/2 | 120 | 194 | 227 | 87.8 | 93.7 | 14.5 | 36.6 | 0.12 [0.08, 0.17] | 0.15 [0.08, 0.27] | 0.31 [0.24, 0.36] | 0.39 [0.25, 0.62] |
| Without records that lack a day, a place or a taxon | 1/4 | 451 | 1,060 | 452 | 705 | 174 | 109 | 204 | 0.24 [0.17, 0.34] | 0.63 [0.42, 1.00] | 0.45 [0.36, 0.60] | 1.17 [0.94, 1.49] |
|  | 1/2 | 105 | 716 | 191 | 74.0 | 97.4 | 4.22 | 31.2 | 0.04 [0.02, 0.07] | 0.04 [0.02, 0.09] | 0.30 [0.22, 0.37] | 0.32 [0.21, 0.51] |

**milliseconds per counting query from a cold disk, memory about half of the packed size** (`cold_now.csv`)

| Boxes | Index | ms | Median | Reads |
|---|---|---|---|---|
| Ship tracks | ours | 0.208 [0.165, 0.274] | 0.137 | 0.0500 |
|  | one weight per dimension, counted | 0.418 [0.254, 0.711] | 0.171 | 0.203 |
|  | equal bits | 2.07 [1.34, 2.92] | 0.249 | 2.34 |
|  | no codes: packed R-tree with a page cache | 2.12 [1.35, 3.00] | 0.157 | 1.14 |
|  | ours, blocks along a curve | 0.238 [0.216, 0.262] | 0.190 | 0.0270 |
| GBIF, 50 million | ours | 17.7 [15.6, 20.3] | 21.6 | 2.02 |
|  | one weight per dimension, counted | 22.4 [11.2, 35.7] | 0.0489 | 32.6 |
|  | equal bits | 25.3 [12.6, 41.8] | 1.00 | 45.2 |
|  | no codes: packed R-tree with a page cache | 11.0 [5.92, 17.3] | 0.527 | 23.0 |
|  | ours, blocks along a curve | 7.65 [5.52, 10.3] | 4.19 | 3.93 |

**the order of the boxes, with the bits of our index** (`orders.csv`)

| Boxes | Memory / packed size | Order | Pages | Pages, grouped by price | Ratio |
|---|---|---|---|---|---|
| GBIF records | 1/4 | rtree | 934 | 94.0 | 9.93 [7.08, 13.18] |
|  |  | hilbert | 205 | 94.0 | 2.18 [1.62, 2.98] |
|  | 1/2 | rtree | 276 | 14.5 | 19.05 [11.83, 32.89] |
|  |  | hilbert | 36.6 | 14.5 | 2.53 [1.75, 3.50] |
| Ship tracks | 1/4 | rtree | 6.00 | 2.90 | 2.07 [1.87, 2.33] |
|  |  | hilbert | 2.06 | 2.90 | 0.71 [0.65, 0.79] |
|  | 1/2 | rtree | 0.301 | 0.0264 | 11.42 [8.44, 16.70] |
|  |  | hilbert | 0.0229 | 0.0264 | 0.87 [0.61, 1.23] |
| Ship windows | 1/4 | hilbert | 0.176 | 0.119 | 1.48 [0.95, 2.22] |
|  | 1/2 | hilbert | 0.0143 | 0.00952 | 1.50 [0.00, 2000000000.00] |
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
| 1/4 | ours on a Hilbert curve, usual log | 1.43 |
| 1/2 | ours on a Hilbert curve, usual log | 0.0222 |
