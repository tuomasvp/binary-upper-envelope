"""Check the bundle and reproduce the tables without modifying the archive."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SCRIPTS = ("certificate.py", "exact.py", "extremals.py", "numerical.py")
EXACT_TABLES = frozenset({
    "certificate.csv", "collisions.csv", "families.csv", "finite_clocks.csv",
    "binary_occupancy.csv", "cuts.csv", "ternary_exact.csv"
})

def check_integrity():
    count = 0
    for line in (ROOT / 'SHA256SUMS').read_text(encoding="utf-8").splitlines():
        digest, name = line.split('  ', 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(f"Checksum mismatch for {name}")
        count += 1
    print(f"Verified {count} file checksums.", flush=True)

def read_csv(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.reader(file))

def compare_tables(folder, exact_only):
    reference = ROOT / "code" / "tables"
    output = folder / "tables"
    names = EXACT_TABLES if exact_only else {f.name for f in reference.glob("*.csv")}
    if names != {f.name for f in output.glob("*.csv")}:
        raise RuntimeError("The names of the regenerated tables differ from expectation.")
    for name in sorted(names):
        orig, new = read_csv(reference/name), read_csv(output/name)
        if len(orig) != len(new) or orig[0] != new[0]:
            raise RuntimeError(f"Dimensions or header changed for {name}")
        if name in EXACT_TABLES:
            if orig != new:
                raise RuntimeError(f"Exact results changed for {name}")
            continue
        for line, (x, y) in enumerate(zip(orig[1:], new[1:]), start=2):
            if len(x) != len(y):
                raise RuntimeError(f"Row length changed for {name} row {line}")
            for j, (a, b) in enumerate(zip(x, y), start=1):
                if a == b:
                    continue
                try:
                    valid = math.isclose(float(a), float(b), abs_tol=1.e-8, rel_tol=1.e-8)
                except ValueError:
                    valid = False
                if not valid:
                    raise RuntimeError(f"Change in {name}, row {line}, column {j}. "
                                       f"Expected {a}, found {b}.")
    print(f"Verified {len(names)} regenerated CSV tables including {len(EXACT_TABLES)} exact tables.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact-only", action="store_true", help="Use only the Python standard library.")
    parser.add_argument("--hash-only", action="store_true", help="Only check the SHA-256 manifest.")
    options = parser.parse_args()
    check_integrity()
    if options.hash_only:
        return
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work)
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        for key in ["PYTHONOPTIMIZE", "PYTHONPATH"]:
            env.pop(key, None)
        scripts = SCRIPTS[:-1] if options.exact_only else SCRIPTS
        for name in scripts:
            shutil.copyfile(ROOT/"code"/name, folder/name)
        for name in scripts:
            subprocess.run([sys.executable, "-B", name], check=True, cwd=folder, env=env)
        compare_tables(folder, options.exact_only)
    print("All requested checks passed.")

if __name__ == "__main__":
    main()
