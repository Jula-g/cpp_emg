"""Compare two CSV outputs by ID; uses only the Python standard library."""
import argparse
import csv
import math
from pathlib import Path


def load(path):
    path = Path(path)
    with path.open(encoding="utf-8-sig", newline="") as f:
        first = f.readline()
        f.seek(0)
        delimiter = ";" if first.count(";") > first.count(",") else ","
        rows = list(csv.DictReader(f, delimiter=delimiter))
    return {row["ID"]: row for row in rows}


def difference(a, b, atol, rtol):
    try:
        x, y = float(a), float(b)
    except (ValueError, TypeError):
        return (a or "").strip() != (b or "").strip()
    if math.isnan(x) and math.isnan(y):
        return False
    return not math.isclose(x, y, abs_tol=atol, rel_tol=rtol)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("python_csv")
parser.add_argument("cpp_csv")
parser.add_argument("--rtol", type=float, default=1e-4)
parser.add_argument("--atol", type=float, default=1e-6)
args = parser.parse_args()

python = load(args.python_csv)
cpp = load(args.cpp_csv)
missing_python = sorted(cpp.keys() - python.keys())
missing_cpp = sorted(python.keys() - cpp.keys())
print(f"Python: {len(python)} participants; C++: {len(cpp)} participants")
if missing_python:
    print("Only in C++:", ", ".join(missing_python))
if missing_cpp:
    print("Only in Python:", ", ".join(missing_cpp))
count = 0
for subject in sorted(python.keys() & cpp.keys()):
    for field in python[subject].keys() & cpp[subject].keys():
        if field == "ID":
            continue
        if difference(python[subject][field], cpp[subject][field], args.atol, args.rtol):
            count += 1
            print(f"{subject:<8} {field:<26} Python={python[subject][field]:<18} C++={cpp[subject][field]}")
print(f"Different fields: {count}")
raise SystemExit(bool(count or missing_python or missing_cpp))
