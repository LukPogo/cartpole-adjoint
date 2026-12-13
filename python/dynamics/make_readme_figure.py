"""Save the optimization summary figure used in README.md.

Run from the repository root after ./build-release/cartpole:
    uv run --project python python/dynamics/make_readme_figure.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from load_data import load_adjoint_data, load_attributes, load_data
from plot_optimization import PHI2, PHI3, PHI_TARGET, same_initial_problem

ADJ_PATH = "data/adjoint_implicit_euler.h5"
# dynamics run with the initial guess u; only its first nodes are used
BEFORE_PATH = "data/basic_implicit_euler.h5"
OUT_PATH = Path("figures/optimization_result.png")


def main():
    attrs = load_attributes(ADJ_PATH)
    data = load_data(ADJ_PATH)
    adj = load_adjoint_data(ADJ_PATH)

    before = None
    if Path(BEFORE_PATH).exists() and same_initial_problem(
        attrs, load_attributes(BEFORE_PATH)
    ):
        before = load_data(BEFORE_PATH)

    t = data.time.ravel()
    u = data.controls.ravel()

    fig, axes = plt.subplots(2, 2, figsize=(12, 7))
    ax_J, ax_u, ax_phi2, ax_phi3 = axes.ravel()

    ax_J.set_title("Cost function")
    ax_J.set_xlabel("Iteration")
    ax_J.set_ylabel("J")
    ax_J.set_yscale("log")
    ax_J.plot(np.arange(adj.J.size), adj.J, color="b")

    ax_u.set_title("Control")
    ax_u.set_xlabel("Time [s]")
    ax_u.set_ylabel("u [N]")
    # u_k belongs to interval [t_k, t_{k+1})
    ax_u.step(t[:-1], u, where="post", color="g", label="optimized")
    ax_u.axhline(
        attrs["force_value"], color="r", linestyle="dashed", label="initial guess"
    )
    ax_u.legend()

    for ax, col, name in ((ax_phi2, PHI2, r"\varphi_2"), (ax_phi3, PHI3, r"\varphi_3")):
        ax.set_title(rf"${name}$")
        ax.set_xlabel("Time [s]")
        ax.set_ylabel(rf"${name}$ [rad]")
        if before is not None:
            n = t.size
            ax.plot(
                before.time.ravel()[:n],
                before.states[:n, col],
                color="r",
                linestyle="dashed",
                label="initial guess",
            )
        ax.plot(t, data.states[:, col], color="g", label="optimized")
        ax.axhline(PHI_TARGET, color="k", lw=1, label=r"target $\pi/2$")
        ax.legend()

    fig.tight_layout()
    OUT_PATH.parent.mkdir(exist_ok=True)
    fig.savefig(OUT_PATH, dpi=120)
    print(f"saved {OUT_PATH}")


if __name__ == "__main__":
    main()
