# V455 Andromedae erupted in 1923, and probably in 1904

**Old eruptions on Harvard's photographic plates**

**Shrish Premkrishna** · 22 December 2026

[Read the paper (PDF)](paper/paper.pdf) · [LaTeX source](paper/paper.tex) · [Every named plate, as a table](results/named_plates.csv)

V455 Andromedae is a nearby dwarf nova that has been seen to erupt once, in 2007. Harvard's old photographic plates show it erupting in **July 1923**, and probably in **June and July 1904**. They also show TCP J00590972+3438357 erupting in **December 1937**, and probably five more stars of this rare kind between 1905 and 1968.

![V455 And on four plates, and its light curves in 1904 and 1923](paper/figures/v455.png)

The plates were scanned and measured by [DASCH](https://dasch.cfa.harvard.edu/), which gives the results to everyone. Its guide [advises](https://dasch.cfa.harvard.edu/dr7/ki/source-splitting/) combining nearby catalogue entries and [looking at the plates](https://dasch.cfa.harvard.edu/dr7/ki/missing-lc-points/), because a bright image can be listed with a neighbouring star. We did that step by step. With rules fixed beforehand, we searched 101 more stars of the same type. Each star's own entry gave alerts for 3. Adding the neighbouring entries gave 10, against 1 of 202 comparison stars.

## How sure is each result?

| | |
|---|---|
| **Secure** | V455 And in July 1923 · TCP J00590972+3438357 in December 1937 |
| **Likely** | V455 And in 1904 · FL Psc in 1949 and 1968 · V627 Peg in 1905 · EQ Lyn in 1908 and 1932 · V624 Peg in 1938 · GY Cet in 1943 |
| **Not shown** | How often these stars erupt. That any of these is reported here first: we found no earlier report, but [could not search everything](paper/paper.pdf). |

Every new date rests on Harvard plates alone. A plate from another observatory would be the best test.

## Repeat it

You need Linux or macOS, Python 3.12 or newer, about 1 GB of disk and an internet connection.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
./reproduce.sh
```

This downloads the data from the public archives (about 0.5 GB; 20 minutes when we last ran it, plus about six minutes of pauses at AAVSO), rebuilds every result, table and figure in about 3 minutes more on four cores, and ends by checking the results against the numbers in the paper. If the download stops, run it again and it picks up where it left off. Archives change, so a later run may differ slightly. The AAVSO step asks slowly on purpose, one star every ten seconds, and keeps what it has. Please leave the pauses in.

To check only V455 And, see its plates in [`results/named_plates.csv`](results/named_plates.csv). The two DASCH entries to read are in [`inputs/v455_entries.csv`](inputs/v455_entries.csv).

The paper builds with `tectonic paper/paper.tex`, or with any recent LaTeX.

## What is here

| Folder | Contents |
|---|---|
| [`paper/`](paper) | The paper, its figures and its tables |
| [`inputs/`](inputs) | What was searched, fixed before the light curves were downloaded ([when, exactly](inputs/README.md#the-order-of-events)): the stars, comparison stars and empty positions. Also the plates measured and the trial stars. |
| [`code/`](code) | The programs, in the order [`reproduce.sh`](reproduce.sh) runs them |
| [`results/`](results) | Everything the programs compute |

[`inputs/README.md`](inputs/README.md) and [`results/README.md`](results/README.md) explain the columns. `sha256sum -c SHA256SUMS` checks the files as published.

## Thanks

Every new date here rests on the people who took, kept, measured and scanned Harvard's plates, and on the DASCH team, who opened them to all.

## Who did this

AI agents did the search, the measurements, the literature check and the writing. A different AI agent reviewed it: it rebuilt every result, repeated the main ones with its own code, and its corrections and additions are included. No human expert has reviewed it. Corrections are welcome as issues here, especially an earlier report of any of these eruptions.

## Reuse

- **Our text, the drawing of the figures and the numbers we derived:** [CC BY 4.0](paper/LICENSE). Credit Shrish Premkrishna and link to this page.
- **Code:** [MIT](LICENSE).
- **Everything that comes from an archive** stays under its owner's terms, wherever it appears: plate images in the figures, and measurements and catalogue values in `results/` and `inputs/`. We cannot license those to you. [`DATA.md`](DATA.md) says what comes from where.
