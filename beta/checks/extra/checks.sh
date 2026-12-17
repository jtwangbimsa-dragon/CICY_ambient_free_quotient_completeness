#!/bin/sh
set -eu
python3 -B -c 'import sys; sys.exit(0 if __debug__ else 1)'
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
(cd direct && python3 -B crosscheck.py)
cd picard
mkdir -p results/groups
python3 -B check_E3.py --input working_172.jsonl --certificates results/e3.jsonl --summary results/e3_summary.json --expected-count 172 > results/e3.log
python3 -B prime.py
cd ../first
python3 -B fixed.py
python3 -B verify.py
cd ../second
python3 -B certify.py
python3 -B verify.py
