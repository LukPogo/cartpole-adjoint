"""Regression check: compare two HDF5 simulation outputs (file attributes, then datasets).

Usage (from python/):
    uv run python compare_h5.py REFERENCE.h5 NEW.h5 [--atol 0.0]

File-level attributes (scenario metadata) must match exactly; datasets must match
within atol. Exit code 0 if everything matches, 1 otherwise.

Datasets listed in INFORMATIVE_DATASETS (machine-dependent, e.g. wall-clock step
times) are not compared value by value: the script prints their median and mean
(ref vs new). Only a shape mismatch makes them fail; being absent from one of the
files is reported but does not fail.
"""

import argparse
import sys

import h5py
import numpy as np

# Dataset names (full HDF5 paths) whose values differ between runs by design.
INFORMATIVE_DATASETS = {"solve_time", "time_step_search", "time_adjoint"}


def collect_datasets(file: h5py.File) -> dict[str, np.ndarray]:
    datasets: dict[str, np.ndarray] = {}

    def visit(name: str, obj) -> None:
        if isinstance(obj, h5py.Dataset):
            datasets[name] = np.asarray(obj)

    file.visititems(visit)
    return datasets


def normalize_attr(value):
    """Bring an attribute value to a comparable, printable Python/NumPy form."""
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray):
        if value.dtype.kind in ("S", "O"):
            return [v.decode() if isinstance(v, bytes) else v for v in value.ravel()]
        if value.size == 1:
            return value.item()
        return value
    if isinstance(value, np.generic):
        return value.item()
    return value


def attrs_equal(a, b) -> bool:
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(np.asarray(a), np.asarray(b))
    return a == b


def compare_attributes(f_ref: h5py.File, f_new: h5py.File) -> bool:
    ref = {k: normalize_attr(v) for k, v in f_ref.attrs.items()}
    new = {k: normalize_attr(v) for k, v in f_new.attrs.items()}

    ok = True
    for name in sorted(ref.keys() - new.keys()):
        print(f"ATTR MISSING in new:  {name} = {ref[name]}")
        ok = False
    for name in sorted(new.keys() - ref.keys()):
        print(f"ATTR EXTRA in new:    {name} = {new[name]}")
        ok = False
    for name in sorted(ref.keys() & new.keys()):
        if attrs_equal(ref[name], new[name]):
            print(f"ATTR OK   {name:<20} {new[name]}")
        else:
            print(f"ATTR DIFF {name:<20} {ref[name]} vs {new[name]}")
            ok = False
    return ok


def report_informative(
    name: str, ref: np.ndarray | None, new: np.ndarray | None
) -> bool:
    """Print summary statistics of a machine-dependent dataset; fail only on shape."""
    if ref is None or new is None:
        where = "ref" if ref is None else "new"
        print(f"INFO   {name:<12} absent in {where} (not compared)")
        return True

    if ref.shape != new.shape:
        print(f"SHAPE  {name:<12} {ref.shape} vs {new.shape}")
        return False

    med_ref, med_new = float(np.median(ref)), float(np.median(new))
    mean_ref, mean_new = float(np.mean(ref)), float(np.mean(new))
    ratio = med_new / med_ref if med_ref != 0.0 else float("nan")
    print(
        f"INFO   {name:<12} shape={new.shape}  "
        f"median {med_ref:.3e} -> {med_new:.3e} (new/ref {ratio:.3g})  "
        f"mean {mean_ref:.3e} -> {mean_new:.3e}"
    )
    return True


def compare_datasets(
    ref: dict[str, np.ndarray], new: dict[str, np.ndarray], atol: float
) -> bool:
    ok = True

    for name in sorted((ref.keys() | new.keys()) & INFORMATIVE_DATASETS):
        ok &= report_informative(name, ref.get(name), new.get(name))

    ref = {k: v for k, v in ref.items() if k not in INFORMATIVE_DATASETS}
    new = {k: v for k, v in new.items() if k not in INFORMATIVE_DATASETS}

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
        status = "OK" if max_diff <= atol and not nan_mismatch else "DIFF"
        if status == "DIFF":
            ok = False
        extra = "  (NaN pattern differs)" if nan_mismatch else ""
        print(
            f"{status:<6} {name:<12} shape={a.shape}  max|diff|={max_diff:.3e}{extra}"
        )

    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference")
    parser.add_argument("new")
    parser.add_argument("--atol", type=float, default=0.0)
    args = parser.parse_args()

    with h5py.File(args.reference, "r") as f_ref, h5py.File(args.new, "r") as f_new:
        attrs_ok = compare_attributes(f_ref, f_new)
        ref = collect_datasets(f_ref)
        new = collect_datasets(f_new)

    if not attrs_ok:
        print("Scenario metadata differs: dataset differences below may be expected.")

    datasets_ok = compare_datasets(ref, new, args.atol)

    ok = attrs_ok and datasets_ok
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
