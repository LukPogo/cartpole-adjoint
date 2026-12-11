import h5py
import numpy as np

for path in ("data/adjoint_implicit_euler.h5", "data/basic_implicit_euler.h5"):
    with h5py.File(path, "r") as f:
        iters = np.asarray(f["iter"]).ravel()
        F = np.asarray(f["F_norms"])  # columns: q, v, a, lam
        J = np.asarray(f["J"]).ravel() if "J" in f else None

    print(path)
    vals, counts = np.unique(iters, return_counts=True)
    print("  Newton iterations per step:", dict(zip(vals.tolist(), counts.tolist())))
    print("  max F norms (q, v, a, lam):", F.max(axis=0))

    if J is not None:
        dJ = np.diff(J)
        up = dJ[dJ > 0]
        print(
            f"  J increases: {up.size}, median {np.median(up):.3e}, max {up.max():.3e}"
        )
        print(f"  J decreases: median {np.median(-dJ[dJ < 0]):.3e}")
