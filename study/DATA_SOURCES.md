# Data sources, checksums and licences

`data_files.csv` lists every file that the programs fetch, with its size in bytes and its SHA-256 as our runs read it. The programs print both again at every run.

| set in our experiments | source | what is fetched | licence | cite |
|---|---|---|---|---|
| GBIF records (10,187,267 boxes, 8 dimensions) and the larger sets of 50 and 100 million | GBIF occurrence snapshot of 1 December 2026 in the open data bucket of GBIF on AWS, `gbif-open-data-us-east-1`, prefix `occurrence/2026-12-01/occurrence.parquet/` | 27 files (702,216,172 bytes), drawn with seed 20261223 from 10,139; the larger sets take further files of the same order | each record CC0 1.0, CC BY 4.0 or CC BY-NC 4.0, as its field `license` says | DOI of the snapshot, 10.15468/dl.kbnnz3 |
| GBIF requests (4,212, February 2015 to December 2026) | public list of downloads per data set of the GBIF API (`https://api.gbif.org/v1/occurrence/download/dataset/{key}`), read for iNaturalist | the list as we froze it, `code/gbif_queries.json.gz` (104,649 bytes, sha256 3a1d284f...), no user names | facts from a public list | as above |
| GBIF requests, second sample (21,246, December 2023 to November 2026) | downloads drawn at random by their numbers from all of GBIF, read from the same public interface; none of them is in the first list | `code/later_runs/last_runs/second_sample/requests.json.xz`, no user names | facts from a public list | as above |
| Ship tracks (7,800,669 boxes, 9 dimensions), ship windows (3,656,104 boxes, 17 dimensions) | NOAA Marine Cadastre, AIS vessel positions of 10 April 2024, `noaaocm.blob.core.windows.net/ais/csv2/csv2024/ais-2024-04-10.csv.zst`; NOAA has filtered all records of Alaska out of these files | one file, 223,046,308 bytes | CC0 1.0 | https://www.fisheries.noaa.gov/inport/item/73064 |
| Zones and limits of the ship queries | 50 CFR 224.105 (speed restrictions to protect North Atlantic right whales) | typed into `code/loaders.py` from the regulation | law, public domain | 50 CFR 224.105 |
| Gull tracks (89,631 boxes, 6 dimensions) | M. Wikelski et al., Data from: True navigation in migrating gulls requires intact olfactory nerves, Movebank Data Repository, 2015, doi 10.5441/001/1.q986rc29; read as the sample `gulls.gpkg` of the MovingPandas examples | one file, 24,133,632 bytes | CC0 1.0 (record of the data package at DataCite); the repository of the sample has the BSD-3-Clause licence | the data package and M. Wikelski et al., Scientific Reports 5, 17061, 2015, doi 10.1038/srep17061 |
| Synthetic boxes | `make()` in `code/runs.py`, seed 11 | nothing | | |

The box files that the programs build from these sources have fixed checksums as well; `result.json` of every run holds them (`facts`, field `sha256`), for example 089a3bb3... for the GBIF boxes, 2e84dc2a... for the ship tracks, 0792bc18... for the ship windows, f58b65ba... for the gull tracks and 32ba9cad... for the 100 million GBIF boxes.
