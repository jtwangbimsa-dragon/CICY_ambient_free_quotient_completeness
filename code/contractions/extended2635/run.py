"""Rebuild the two searches in an empty directory, then check the published results."""
from pathlib import Path
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "data"
REFERENCE = DATA / "contractions" / "extended2635"
TABLE = DATA / "chosen_configurations" / "02_extended_class_2635.csv"
ARCHIVE = DATA / "contractions" / "inputs_and_certificates.zip"


def digest(path):
    h = hashlib.sha256()
    with (gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")) as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.digest()


def run(w):
    compiler = os.environ.get("CXX") or shutil.which("clang++") or shutil.which("g++")
    if not compiler:
        raise RuntimeError("A C++17 compiler is required.")
    for s in ("prepare.py", "scan.cpp", "cubic_search.py", "classify.py", "differential.py",
              "verify_minors.py", "paths.py", "summarize.py", "compare_prior.py"):
        shutil.copyfile(HERE / s, w / s)
    inputs = w / "input"
    inputs.mkdir()
    shutil.copyfile(TABLE, inputs / TABLE.name)
    with zipfile.ZipFile(ARCHIVE) as z:
        for name in ("oxford_cicylist.txt", "vt_favourcicylist.m"):
            (inputs / name).write_bytes(z.read("verification/construction_chains/catalogues/" + name))

    def execute(*args):
        subprocess.run(args, cwd=w, check=True)

    def py(script, *args):
        print("Running", script, flush=True)
        execute(sys.executable, "-B", script, *args)

    py("prepare.py")
    execute(compiler, "-std=c++17", "-O3", "-Wall", "-Wextra", "-fsanitize=signed-integer-overflow",
            "-fno-sanitize-recover=signed-integer-overflow", "scan.cpp", "-o", "scan")
    execute("./scan")
    py("cubic_search.py")
    py("classify.py")
    py("differential.py")
    py("verify_minors.py")
    # The recorded construction chains and previous enumeration enter only after both searches.
    py("paths.py", ARCHIVE)
    py("summarize.py")
    py("compare_prior.py", REFERENCE / "previous")
    out = w / "results"
    groups = json.loads((out / "closure.json").read_text())
    paths = json.loads((out / "paths.json").read_text())
    old = json.loads((out / "archive_replay.json").read_text())
    assert paths["chosen"]["entries"] == 2635 and paths["chosen"]["nonempty"] == 781624
    assert paths["chosen"]["maximal"] == 373167 and paths["chosen"]["depth"] == 7
    assert groups["counts"]["C"]["candidates"] == 188834 and groups["counts"]["C"]["accepted"] == 53597
    assert groups["counts"]["F"]["accepted"] == 737
    assert paths["favourable"]["at_least_one_Oxford"] == 2635
    assert old["steps"] == 5584 and old["pregraph_steps"] == 144
    assert set(old["by_type"]) == set("ii v vi viii x xi".split())
    for k in ("C", "F"):
        assert set(groups["types"][k]) == set("i ii iv v vi vii viii x xi".split())
        assert groups["counts"][k]["outside_min"] > 0
    refs = {p.name.removesuffix(".gz"): p for p in REFERENCE.iterdir()
            if p.suffix in {".txt", ".csv", ".tsv", ".json", ".jsonl", ".gz"}}
    assert len(refs) == 20 and set(refs) == {p.name for p in out.iterdir()}
    for name, target in refs.items():
        if digest(out / name) != digest(target):
            raise RuntimeError("Reference mismatch in " + name)
    print("PASS. All 20 outputs agree with the published data after decompression.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    with tempfile.TemporaryDirectory(prefix="ext2635_") as directory:
        run(Path(directory))
