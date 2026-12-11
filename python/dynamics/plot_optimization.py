import matplotlib.pyplot as plt
import numpy as np
from load_data import AdjointData, SimData

# columns of SimData.states (q block of z, layout::q)
PHI2 = 5
PHI3 = 8
PHI_TARGET = np.pi / 2

# attributes that must match for a dynamics file to be the trajectory before optimization
SAME_PROBLEM_ATTRS = ("solver_type", "theta_init", "t0", "h", "force_value")


def has_converged(adj: AdjointData, attrs: dict) -> bool:
    ratio = adj.norm_dJ_du[-1] / adj.norm_dJ_du[0]
    return bool(ratio <= attrs["relative_gradient_tolerance"])


def has_stagnated(adj: AdjointData, attrs: dict) -> bool:
    window = int(attrs["stagnation_window"])
    if adj.J.size <= window:
        return False
    J_old = adj.J[-1 - window]
    return bool(J_old - adj.J[-1] <= attrs["relative_cost_tolerance"] * abs(J_old))


def stop_reason(adj: AdjointData, attrs: dict) -> str:
    # saved by the optimizer since the stop_reason attribute exists
    if "stop_reason" in attrs:
        return attrs["stop_reason"]

    # older files: inferred from the histories
    if has_converged(adj, attrs):
        return "gradient_convergence (inferred)"
    if has_stagnated(adj, attrs):
        return "stagnation (inferred)"
    if adj.J.size >= attrs["max_iter"]:
        return "max_iterations (inferred)"
    return "max_line_search (inferred)"


def print_optimization_summary(adj: AdjointData, attrs: dict):
    n_iter = adj.J.size
    ratio = adj.norm_dJ_du[-1] / adj.norm_dJ_du[0]
    alpha = attrs["alpha_scaling_coefficient"] / attrs["h"]

    print(f"Scenario:\t{attrs['name']}")
    print(
        f"Problem:\tt = [{attrs['t0']:g}, {attrs['tk']:g}] s\th = {attrs['h']:g} s\t"
        f"u_init = {attrs['force_value']:g} N"
    )
    print(f"Iterations:\t{n_iter} / {attrs['max_iter']}\t({stop_reason(adj, attrs)})")
    print(
        f"J:\t\t{adj.J[0]:.6e} -> {adj.J[-1]:.6e}\t"
        f"(J_end/J_0={adj.J[-1] / adj.J[0]:.3e})"
    )
    print(
        f"|g|/|g_0|:\t{ratio:.3e}\t"
        f"(tolerance {attrs['relative_gradient_tolerance']:.1e})"
    )
    print(
        f"Stagnation:\twindow = {attrs['stagnation_window']}\t"
        f"tolerance = {attrs['relative_cost_tolerance']:.1e}"
    )
    print(
        f"Running:\tb_phi2={attrs['b_phi2']:g}\tb_phi3={attrs['b_phi3']:g}\t"
        f"b_u={attrs['b_u']:g}"
    )
    print(
        f"Terminal:\tbt_phi2={attrs['bt_phi2']:g}\tbt_phi3={attrs['bt_phi3']:g}\t"
        f"bt_v2={attrs['bt_v2']:g}\tbt_v3={attrs['bt_v3']:g}\t"
        f"bt_x1={attrs['bt_x1']:g}\tbt_v1={attrs['bt_v1']:g}"
    )
    print(
        f"Step:\t\tc={attrs['alpha_scaling_coefficient']:g}\talpha_0={alpha:.3e}\t"
        f"max backtracking = {attrs['max_backtracking_i']}"
    )

    n_increase = int(np.sum(np.diff(adj.J) > 0))
    if n_increase:
        print(f"WARNING: J increased in {n_increase} iteration(s)")


def print_iteration_time_stats(adj: AdjointData):
    search_ms = adj.time_step_search * 1e3
    adj_ms = adj.time_adjoint * 1e3
    n_sim = adj.simulation_counter
    # every simulation in an iteration's step search costs about the same
    sim_ms = search_ms / n_sim

    print(
        f"Step search:\t\tmedian={np.median(search_ms):.2f} ms\t"
        f"total={search_ms.sum():.1f} ms"
    )
    print(
        f"Forward simulations:\ttotal={n_sim.sum()}\t"
        f"per iteration: mean={n_sim.mean():.2f}, max={n_sim.max()}\t"
        f"rejected steps={int((n_sim - 1).clip(min=0).sum())}"
    )
    print(f"One simulation:\t\tmedian={np.median(sim_ms):.2f} ms")
    print(f"Adjoint:\t\tmedian={np.median(adj_ms):.2f} ms\ttotal={adj_ms.sum():.1f} ms")
    print(
        f"Median ratio adjoint / one simulation:\t"
        f"{np.median(adj_ms) / np.median(sim_ms):.2f}"
    )
    print(
        f"Share of adjoint in total time:\t"
        f"{adj_ms.sum() / (adj_ms.sum() + search_ms.sum()):.2f}"
    )


def plot_convergence(adj: AdjointData, attrs: dict):
    it = np.arange(adj.J.size)
    ratio = adj.norm_dJ_du / adj.norm_dJ_du[0]

    fig, (ax_J, ax_g) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)

    ax_J.set_title("Cost function")
    ax_J.set_ylabel("J")
    ax_J.set_yscale("log")
    ax_J.plot(it, adj.J, color="b", marker=".")

    ax_g.set_title("Relative gradient norm")
    ax_g.set_xlabel("Iteration")
    ax_g.set_ylabel(r"$\|\nabla_u \hat J\| / \|\nabla_u \hat J_0\|$")
    ax_g.set_yscale("log")
    ax_g.plot(it, ratio, color="r", marker=".")
    ax_g.axhline(
        attrs["relative_gradient_tolerance"],
        color="k",
        linestyle="dashed",
        lw=1,
        label="tolerance",
    )
    ax_g.legend()

    fig.tight_layout()
    plt.show()


def plot_control(data: SimData, attrs: dict):
    u = data.controls.ravel()
    t = data.time.ravel()[:-1]  # u_k belongs to interval [t_k, t_{k+1})

    fig, ax = plt.subplots()

    ax.set_title("Control: initial guess and optimized")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("u [N]")

    ax.step(t, u, where="post", color="g", label="optimized")
    ax.axhline(
        attrs["force_value"], color="r", linestyle="dashed", label="initial guess"
    )
    ax.legend()

    plt.show()


def same_initial_problem(attrs_a: dict, attrs_b: dict) -> bool:
    return all(
        np.array_equal(np.asarray(attrs_a[key]), np.asarray(attrs_b[key]))
        for key in SAME_PROBLEM_ATTRS
    )


def plot_angles(data: SimData, before: SimData | None = None):
    t = data.time.ravel()

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    for ax, col, name in zip(axes, (PHI2, PHI3), (r"\varphi_2", r"\varphi_3")):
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
    plt.show()
