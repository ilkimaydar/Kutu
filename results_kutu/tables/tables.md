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
| GBIF records | 1/4 | 623 | 468 | 1,250 | 528 | 762 | 183 | 171 | 195 | 0.36 [0.28, 0.47] | 0.93 [0.71, 1.28] | 0.42 [0.34, 0.49] | 1.06 [0.78, 1.52] |
|  | 1/2 | 519 | 134 | 177 | 245 | 95.7 | 101 | 95.6 | 72.8 | 0.71 [0.56, 0.92] | 0.95 [0.66, 1.43] | 0.54 [0.50, 0.59] | 0.72 [0.53, 1.06] |
| Ship tracks | 1/4 | 16.5 | 10.6 | 3.88 | 2.97 | 1.98 | 1.51 | 2.90 | 2.06 | 0.27 [0.24, 0.31] | 1.92 [1.45, 2.59] | 0.19 [0.18, 0.21] | 1.36 [1.08, 1.78] |
|  | 1/2 | 10.3 | 0.117 | 2.96 | 1.97 | 0.527 | 0.412 | 0.0264 | 0.0229 | 0.22 [0.15, 0.31] | 0.06 [0.03, 0.12] | 0.20 [0.13, 0.27] | 0.06 [0.03, 0.11] |
| Ship windows | 1/4 | 3.07 | 0.105 | 2.77 | 3.74 | 3.81 | 2.74 | 0.119 | 0.176 | 1.14 [0.71, 1.88] | 0.04 [0.03, 0.06] | 1.68 [0.95, 3.12] | 0.06 [0.03, 0.10] |
|  | 1/2 | 1.70 | 0.00952 | 2.28 | 2.20 | 2.29 | 1.99 | 0.00952 | 0.0143 | – | <0.01 [0.00, 0.01] | – | 0.01 [0.00, 0.02] |
| Gull tracks | 1/4 | 6.26 | 4.10 | 7.43 | 10.1 | 12.2 | 9.22 | 1.52 | 2.77 | 0.37 [0.34, 0.41] | 0.17 [0.15, 0.18] | 0.67 [0.64, 0.72] | 0.30 [0.28, 0.32] |
|  | 1/2 | 1.14 | 0.411 | 4.46 | 6.44 | 6.02 | 5.11 | 0.189 | 0.192 | 0.46 [0.35, 0.57] | 0.04 [0.03, 0.05] | 0.47 [0.39, 0.54] | 0.04 [0.03, 0.05] |

**building the index: seconds and sizes** (`cost.csv`)

| Step or part | Ship tracks | GBIF, 50 million |
|---|---|---|
| Building, ours, blocks by price (s) | 19 | 57 |
| Building, ours, Hilbert curve (s) | 12 | 20 |
| Building, one weight, learned (s) | 9.7 | 62 |
| Building, equal bits (s) | 8.8 | 4.0 |
| Building, R-tree (s) | 8.9 | 57 |
| Codes and directory (bytes per box) | 9.7 | 7.3 |
| Packed boxes, our order (bytes per box) | 13 | 14 |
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
| Pages: ours relative to best other rule | 1/4 | at most 0.80, GBIF and ship sets | 0.36 [0.28, 0.47] | 0.27 [0.24, 0.31] | 1.14 [0.71, 1.88] | 0.37 [0.34, 0.41] | not reached |
|  | 1/2 | at most 0.80, GBIF and ship sets | 0.71 [0.56, 0.92] | 0.22 [0.15, 0.31] | – | 0.46 [0.35, 0.57] | not reached |
| Pages: ours relative to better index without codes | 1/4 | at most 0.50, GBIF and ship tracks | 0.93 [0.71, 1.28] | 1.92 [1.45, 2.59] | 0.04 [0.03, 0.06] | 0.17 [0.15, 0.18] | failed |
|  | 1/2 | at most 0.50, GBIF and ship tracks | 0.95 [0.66, 1.43] | 0.06 [0.03, 0.12] | <0.01 [0.00, 0.01] | 0.04 [0.03, 0.05] | failed |
| Pages: ours relative to best published index | 1/4 | at most 0.50, GBIF and ship tracks | 0.32 [0.20, 0.61] | 1.46 [1.13, 1.98] | 0.04 [0.03, 0.06] | 0.21 [0.19, 0.23] | failed |
|  | 1/2 | at most 0.50, GBIF and ship tracks | 1.00 [0.73, 1.42] | 0.05 [0.03, 0.08] | <0.01 [0.00, 0.01] | 0.04 [0.03, 0.06] | failed |
| Time from a cold disk: ours relative to best other rule | 1/2 | at most 0.80 | 0.92 [0.64, 1.57] | 0.50 [0.27, 0.86] | – | – | not reached |
| Time from a cold disk: ours relative to better index without codes | 1/2 | at most 0.50 | 2.45 [1.82, 3.79] | 0.10 [0.07, 0.16] | – | – | not reached |
| Pages: old requests in the log relative to requests of the test years | 1/4 | at most 1.25 | 1.12 [1.01, 1.26] | – | – | – | reached |
|  | 1/2 | at most 1.25 | 1.11 [1.02, 1.22] | – | – | – | reached |
| Pages: log of one kind of query, ours relative to equal bits on a Hilbert curve | 1/4 | at most 1.25 | – | 0.45 [0.41, 0.50] | – | – | reached |
|  | 1/2 | at most 1.25 | – | 0.10 [0.09, 0.11] | – | – | reached |
| Bits for one page per query: ours relative to equal bits | – | at most 0.85 | – | – | – | 0.54 [0.52, 0.56] | reached on this set |
| Bits for one page per query: ours relative to one weight per dimension | – | below 1 | – | – | – | 0.67 [0.64, 0.70] | reached on this set |

**pages per counting query of every rule that divides the bits** (`S_rules.csv`)

| Rule | GBIF, 1/4 | GBIF, 1/2 | Ship tracks, 1/4 | Ship tracks, 1/2 | Windows, 1/4 | Windows, 1/2 | Gulls, 1/4 | Gulls, 1/2 |
|---|---|---|---|---|---|---|---|---|
| Equal bits | 623 | 519 | 16.5 | 10.3 | 3.07 | 1.70 | 6.26 | 1.14 |
| One weight per dimension, how often asked | 519 | 148 | 12.0 | 0.522 | 1.29 | **0.00952** | 4.10 | 0.451 |
| One weight per dimension, learned | 468 | 134 | 10.6 | 0.117 | **0.105** | **0.00952** | 4.23 | 0.411 |
| One corner finer | – | 672 | – | 11.5 | – | 2.20 | – | 1.78 |
| Best subset of the sides | – | 456 | – | 4.82 | – | 0.195 | – | 1.31 |
| Exact values for a few sides | – | 303 | – | 21.9 | – | 3.62 | – | 9.01 |
| One number per block (IQ-tree) | – | 475 | – | 2.92 | – | 1.35 | – | 1.18 |
| Edge lengths (A-tree) | – | 525 | – | 15.1 | – | 1.76 | – | 3.40 |
| Spread (VA+-file) | – | 628 | – | 14.8 | – | 1.53 | – | 3.33 |
| How often asked (Rotem et al., first step) | – | 481 | – | 8.20 | – | **0.00952** | – | 1.18 |
| No log, second corner from the first | – | 318 | – | 2.54 | – | 0.867 | – | 0.853 |
| Our index | **171** | **95.6** | **2.90** | **0.0264** | 0.119 | **0.00952** | **1.52** | **0.189** |

**all codes on the same blocks: pages per counting query** (`S_same.csv`)

| Data set | Memory | Ours | One weight per dimension | Ratio | Equal bits | Ratio | No codes | Ratio |
|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 195 | 468 | 0.42 [0.34, 0.49] | 815 | 0.24 [0.18, 0.30] | 183 | 1.06 [0.78, 1.52] |
|  | 1/2 | 72.8 | 134 | 0.54 [0.50, 0.59] | 667 | 0.11 [0.09, 0.13] | 101 | 0.72 [0.53, 1.06] |
| Ship tracks | 1/4 | 2.06 | 14.4 | 0.14 [0.13, 0.16] | 75.3 | 0.03 [0.02, 0.03] | 1.51 | 1.36 [1.08, 1.78] |
|  | 1/2 | 0.0229 | 0.117 | 0.20 [0.13, 0.27] | 18.9 | <0.01 [0.00, 0.00] | 0.412 | 0.06 [0.03, 0.11] |
| Gull tracks | 1/4 | 2.77 | 5.56 | 0.50 [0.48, 0.52] | 22.1 | 0.13 [0.12, 0.13] | 9.22 | 0.30 [0.28, 0.32] |
|  | 1/2 | 0.192 | 0.411 | 0.47 [0.39, 0.54] | 5.28 | 0.04 [0.03, 0.05] | 5.11 | 0.04 [0.03, 0.05] |

**read requests per counting query when small gaps are read along** (`S_requests.csv`)

| Data set | Mem. | Equal bits | One weight | No codes | CR-tree | Qd-tree | Zone maps | Ours | Ours, curve | Ours / best other rule | Ours / no codes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GBIF records | 1/4 | 23.2 | 22.0 | 14.4 | 19.2 | 12.0 | 16.3 | 23.3 | 23.8 | 1.06 [0.81, 1.34] | 1.62 [1.01, 2.71] |
|  | 1/2 | 22.3 | 20.0 | 6.26 | 15.4 | 9.42 | 7.11 | 13.8 | 11.7 | 0.69 [0.61, 0.79] | 2.20 [1.76, 2.89] |
| Ship tracks | 1/4 | 2.37 | 2.15 | 0.522 | 1.04 | 0.524 | 0.787 | 1.15 | 1.72 | 0.53 [0.47, 0.59] | 2.20 [1.84, 2.62] |
|  | 1/2 | 2.06 | 0.109 | 0.183 | 0.849 | 0.465 | 0.323 | 0.0264 | 0.0222 | 0.24 [0.16, 0.33] | 0.14 [0.08, 0.26] |
| Ship windows | 1/4 | 1.19 | 0.0952 | 1.15 | 1.58 | 1.32 | 1.29 | 0.100 | 0.129 | 1.05 [0.65, 1.72] | 0.09 [0.05, 0.13] |
|  | 1/2 | 1.03 | 0.00952 | 1.03 | 1.40 | 1.04 | 0.952 | 0.00952 | 0.0143 | – | 0.01 [0.00, 0.02] |
| Gull tracks | 1/4 | 1.00 | 0.796 | 1.01 | 1.56 | 1.16 | 1.04 | 0.865 | 1.50 | 1.09 [1.01, 1.17] | 0.85 [0.79, 0.92] |
|  | 1/2 | 0.466 | 0.234 | 0.857 | 1.32 | 0.922 | 0.759 | 0.0794 | 0.104 | 0.34 [0.28, 0.40] | 0.09 [0.07, 0.11] |

**GBIF requests by the number of limited dimensions: our pages divided by those of others** (`S_limited.csv`)

| Requests | Number | Best other rule, 1/4 | Best other rule, 1/2 | No codes, 1/4 | No codes, 1/2 |
|---|---|---|---|---|---|
| one dimension limited | 356 | 0.35 [0.19, 0.57] | 0.89 [0.56, 1.30] | 2.37 [1.26, 6.21] | 1.41 [0.69, 3.50] |
| two dimensions limited | 237 | 0.34 [0.24, 0.46] | 0.80 [0.57, 1.05] | 0.70 [0.49, 1.03] | 0.90 [0.54, 1.60] |
| three dimensions limited | 292 | 0.38 [0.28, 0.47] | 0.40 [0.23, 0.66] | 0.84 [0.36, 1.59] | 0.71 [0.41, 1.62] |
| four dimensions limited | 91 | 0.53 [0.26, 0.68] | 0.45 [0.29, 0.56] | 0.38 [0.21, 0.58] | 0.50 [0.31, 0.73] |
| at most one percent of the boxes as answer | 923 | 0.29 [0.21, 0.40] | 0.70 [0.50, 0.97] | 1.04 [0.67, 1.73] | 1.67 [1.06, 2.83] |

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
| GBIF records | 1/4 | 1290 | 1330 | 0.97 [0.92, 1.02] | 207 | 423 | 0.49 [0.43, 0.54] | 264 | 468 | 0.57 [0.49, 0.63] |
|  | 1/2 | 424 | 498 | 0.85 [0.77, 0.95] | 127 | 162 | 0.78 [0.75, 0.81] | 94.2 | 134 | 0.70 [0.60, 0.84] |
| Ship tracks | 1/4 | 8.03 | 10.6 | 0.76 [0.73, 0.79] | 3.38 | 12.6 | 0.27 [0.22, 0.31] | 4.42 | 14.4 | 0.31 [0.29, 0.32] |
|  | 1/2 | 0.493 | 0.680 | 0.73 [0.63, 0.83] | 0.0521 | 0.421 | 0.12 [0.09, 0.16] | 0.0271 | 0.117 | 0.23 [0.16, 0.31] |
| Gull tracks | 1/4 | 3.97 | 4.30 | 0.92 [0.89, 0.95] | 2.11 | 5.30 | 0.40 [0.38, 0.42] | 3.80 | 5.56 | 0.68 [0.66, 0.70] |
|  | 1/2 | 0.583 | 0.705 | 0.83 [0.79, 0.87] | 0.222 | 0.314 | 0.70 [0.64, 0.76] | 0.234 | 0.411 | 0.57 [0.49, 0.64] |

**a second sample of GBIF requests, drawn at random: pages per counting request, and ratios with intervals** (`S_second.csv`)

| Requests | Mem. | One weight | Published indexes: CR-tree | Published indexes: Qd-tree | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other: Best other rule | Ours by price / other: No codes | Ours along the curve / other: Best other rule | Ours along the curve / other: No codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Main test | 1/8 | 426 | 1,610 | 675 | 1,590 | 274 | 262 | 422 | 0.62 [0.53, 0.71] | 0.96 [0.81, 1.15] | 0.99 [0.80, 1.24] | 1.54 [1.25, 1.87] |
|  | 1/4 | 328 | 1,500 | 488 | 1,320 | 163 | 189 | 207 | 0.58 [0.48, 0.69] | 1.16 [1.01, 1.36] | 0.63 [0.53, 0.75] | 1.27 [1.11, 1.47] |
|  | 1/2 | 143 | 952 | 183 | 803 | 93.7 | 84.4 | 71.3 | 0.59 [0.50, 0.69] | 0.90 [0.75, 1.08] | 0.50 [0.46, 0.54] | 0.76 [0.62, 0.96] |
| A year earlier | 1/8 | 301 | 295 | 254 | 444 | 131 | 151 | 323 | 0.50 [0.45, 0.58] | 1.15 [1.02, 1.32] | 1.07 [0.92, 1.27] | 2.46 [2.16, 2.85] |
|  | 1/4 | 252 | 246 | 200 | 390 | 97.2 | 121 | 160 | 0.48 [0.42, 0.56] | 1.24 [1.08, 1.46] | 0.64 [0.54, 0.75] | 1.65 [1.43, 1.92] |
|  | 1/2 | 108 | 158 | 107 | 237 | 52.4 | 79.5 | 55.3 | 0.74 [0.65, 0.83] | 1.52 [1.18, 2.00] | 0.51 [0.49, 0.54] | 1.06 [0.88, 1.30] |

**what the marks for a missing value cost on the GBIF records: pages per counting request, and ratios with intervals** (`S_known.csv`)

| Records | Mem. | One weight | Published indexes: CR-tree | Published indexes: Qd-tree | Published indexes: Zone maps | No codes | Ours, by: Price | Ours, by: Curve | Ours by price / other: Best other rule | Ours by price / other: No codes | Ours along the curve / other: Best other rule | Ours along the curve / other: No codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All, fractions as marks (main table) | 1/4 | 468 | 1,250 | 528 | 762 | 183 | 171 | 195 | 0.36 [0.28, 0.47] | 0.93 [0.71, 1.28] | 0.42 [0.34, 0.49] | 1.06 [0.78, 1.52] |
|  | 1/2 | 134 | 177 | 245 | 95.7 | 101 | 95.6 | 72.8 | 0.71 [0.56, 0.92] | 0.95 [0.66, 1.43] | 0.54 [0.50, 0.59] | 0.72 [0.53, 1.06] |
| All, whole numbers as marks | 1/4 | 433 | 1,220 | 458 | 675 | 156 | 89.1 | 181 | 0.21 [0.17, 0.25] | 0.57 [0.39, 0.81] | 0.42 [0.34, 0.54] | 1.16 [0.85, 1.64] |
|  | 1/2 | 88.2 | 830 | 181 | 74.1 | 82.8 | 4.74 | 23.0 | 0.05 [0.03, 0.09] | 0.06 [0.03, 0.12] | 0.26 [0.20, 0.31] | 0.28 [0.18, 0.43] |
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
| GBIF, 50 million | ours | 34.5 [28.1, 41.6] | 18.1 | 36.0 |
|  | one weight per dimension, counted | 38.2 [20.9, 58.5] | 1.44 | 38.0 |
|  | equal bits | 37.3 [19.3, 60.4] | 1.08 | 46.5 |
|  | no codes: packed R-tree with a page cache | 14.1 [8.07, 21.4] | 0.596 | 23.2 |
|  | ours, blocks along a curve | 24.9 [18.6, 32.6] | 7.78 | 22.4 |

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
