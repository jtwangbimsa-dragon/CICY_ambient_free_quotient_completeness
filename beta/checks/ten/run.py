"""Execute from this directory with Python 3.10+ and SymPy. No external services."""

import sys, os, subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Use ordinary Python with assertions enabled.")
os.chdir(Path(__file__).resolve().parent)
for key in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ[key] = "1"
for name in ("universe", "rows", "match", "independent", "links", "more"):
    print("Checking", name, flush=True)
    subprocess.run([sys.executable, "-B", name + ".py"], check=True)
print("All finite checks passed.")
