# Results

Written by the programs in `code/`. Magnitudes are DASCH's local photographic magnitudes in the ATLAS calibration unless a column says APASS.

| File | What it holds |
|---|---|
| `named_plates.csv` | The seven named stars, plate by plate: magnitudes, the entry each measurement is listed with (`listed_with`), and distances from the star (`off`), from its closest rival (`off_other`) and from its year-2000 position (`off_2000`). |
| `plate_positions.csv` | The same measurement for all 188 plates. `contrast` is the image strength in units of the plate's noise. Below about 3 there is no image, and the distances mean nothing. `references_right` counts the reference stars that prefer their true position to a false one. |
| `plate_reference_stars.csv.gz` | Every reference star fitted. |
| `plate_measurements.csv` | Every DASCH measurement within 30″ of each star on those plates. An empty `ref_number` means it is not listed with any star. |
| `search_counts.csv`, `search_groups.csv` | Alerts for every position. `own` reads the star's own entry, `all` adds the neighbours, `unguarded` drops the guard against steady neighbours and the rule that one plate be free of the "suspected defect" warning. |
| `known_outbursts.csv` | Whether the search found outbursts already on record. |
| `blank_*.csv` | The test against empty sky. `chance` is the shuffled-label probability explained in the paper. |
| `recovery*.csv` | The test on ordinary dwarf novae. |
| `coverage_by_star.csv`, `rates.csv` | Useful coverage, and what it would take to turn five detections into a rate. |

Four more files appear when you run the programs: `search_coverage.csv.gz`, `search_members.csv.gz`, `search_triggers.csv.gz` and `blank_triggers.csv.gz`. They are large extracts of DASCH measurements, so they are rebuilt rather than published here.
