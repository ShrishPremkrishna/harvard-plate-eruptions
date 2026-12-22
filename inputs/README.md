# Inputs

Angles are in degrees at epoch 2000, motions in milliarcseconds per year (east already includes the cosine of the declination), separations in arcseconds. A `key` is `v` plus the star's VSX number. `label` 0 is the star itself; higher labels are its comparison positions.

| File | What it lists |
|---|---|
| `targets.csv` | The 136 stars, by VSX number and name: 101 listed as WZ Sge type (`wz`) and 35 `ordinary` dwarf novae, with the AAVSO identifiers (`AUID`) of the latter. The program fetches their types, positions and brightness ranges from VizieR. |
| `trial_stars.csv` | The 43 stars of the exploratory trial, kept out of the 136, as V455 And was. |
| `requests.csv` | The archive entries read for each star and its two comparison stars. `direct` is the position's own entry, `near` a neighbour's, `proxy` an entry used only to know which plates exist. `entryMag` is the catalogue brightness of the entry. An empty position means VSX's, which the program fills in. |
| `blank_design.csv`, `blank_requests.csv` | The 750 empty positions, ten for each of 75 stars, how well they match, and the entries read for them. |
| `plates.csv` | The 188 plates measured. `use` is `event` for plates that triggered an alert or belong to an eruption of the first three stars, `candidate` for unclaimed plates found in review, `before` and `after` for the nearest suitable plates around an event, `extra` for others looked at later. A star can still be bright on `after` and `extra` plates. |
| `tiles.csv` | Centres of the extra fields used for reference stars. |
| `v455_entries.csv` | The archive entries of V455 And and its bright neighbour. |
| `known_outbursts.csv` | Outbursts of the 101 stars already found on photographic plates by others. |

## If a rebuild differs

The search takes each star's type, position and brightness range from VSX, which is updated over time. On 22 December 2026 VizieR served the VSX version of 18 October 2026, and the file the program made from it, `data/vsx.csv`, had this SHA-256 checksum:

`f3cdb99c69e10ee4c7f1f125f70f3afe908f43879fadf1d76d41fd07e64d1ed8`

If yours is different, VSX has changed for at least one of the 136 stars.

## The order of events

AI agents did this work, so it went fast. These times are UTC on 22 December 2026, the night of 21 to 22 December in the United States.

| Time | What happened |
|---|---|
| 02:44 | V455 And's two eruptions already found and measured |
| 02:49 to 03:07 | Trial on 43 other stars, including FL Psc and V627 Peg. The guard against steady neighbours was added at 03:01. |
| 08:49 | List of variable stars downloaded from VizieR |
| 08:50 | The 136 stars and the search rules recorded |
| 08:52 | Comparison stars chosen by rule from the star catalogue |
| 08:52 to 08:55 | Light curves of the 136 stars and their comparison stars downloaded |
| 09:33 | Rules of the empty-sky test recorded, with the results for the stars already known |
| 09:35 | The 750 empty positions recorded |
| 09:35 to 09:39 | Their light curves downloaded |

The rules were recorded in version control, and the download times are those of the files. That history is not public, so you have to take this order on trust.
