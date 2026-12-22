#!/usr/bin/env bash
# Rebuild every result, table and figure from the public archives.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python code/fetch.py      # downloads about 0.5 GB into data/
python code/search.py     # the frozen search
python code/known.py      # outbursts others had already found
python code/blanks.py     # stars against empty sky
python code/recovery.py   # ordinary dwarf novae
python code/rates.py      # coverage, and why it gives no rate
python code/plates.py     # positions on 188 plates
python code/tables.py
python code/figures.py
python code/check.py      # compare with the numbers in the paper
