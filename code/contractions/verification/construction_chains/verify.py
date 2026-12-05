"""Replay the construction-chain checks using the inputs in this distribution."""
from pathlib import Path
import check_extended_inputs as check

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    check.DATA = here / "data"
    check.CATALOGUES = here / "catalogues"
    check.PATHS = here / "paths"
    check.main()
