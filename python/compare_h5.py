"""Regression check: compare two HDF5 simulation outputs dataset by dataset.

Usage:
    uv run python dynamics/compare_h5.py REFERENCE.h5 NEW.h5 [--atol 0.0]

Exit code 0 if every dataset matches within atol, 1 otherwise.
"""

import argparse
import sys

import h5py
import numpy as np


def collect_datasets(file: h5py.File) -> dict[str, np.ndarray]:
    datasets: dict[str, np.ndarray] = {}

    def visit(name: str, obj) -> None:
        if isinstance(obj, h5py.Dataset):
            datasets[name] = np.asarray(obj)

    file.visititems(visit)
    return datasets


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference")
    parser.add_argument("new")
    parser.add_argument("--atol", type=float, default=0.0)
    args = parser.parse_args()

    with h5py.File(args.reference, "r") as f_ref, h5py.File(args.new, "r") as f_new:
        ref = collect_datasets(f_ref)
        new = collect_datasets(f_new)

    ok = True

    for name in sorted(ref.keys() - new.keys()):
        print(f"MISSING in new:       {name}")
        ok = False
    for name in sorted(new.keys() - ref.keys()):
        print(f"EXTRA in new:         {name}")
        ok = False

    for name in sorted(ref.keys() & new.keys()):
        a, b = ref[name], new[name]
        if a.shape != b.shape:
            print(f"SHAPE  {name:<12} {a.shape} vs {b.shape}")
            ok = False
            continue
        diff = np.abs(a.astype(np.float64) - b.astype(np.float64))
        max_diff = float(np.nanmax(diff)) if diff.size else 0.0
        nan_mismatch = bool(np.any(np.isnan(a) != np.isnan(b)))
        status = "OK" if max_diff <= args.atol and not nan_mismatch else "DIFF"
        if status == "DIFF":
            ok = False
        extra = "  (NaN pattern differs)" if nan_mismatch else ""
        print(
            f"{status:<6} {name:<12} shape={a.shape}  max|diff|={max_diff:.3e}{extra}"
        )

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
