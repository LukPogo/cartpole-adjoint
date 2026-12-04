import matplotlib.pyplot as plt
import numpy as np
from load_data import SimData, load_data

N_FIRST = 50
OUTLIER_FACTOR = 5.0


def print_time_stats(c_data: SimData, d_data: SimData):
    for label, data in (("RK4", c_data), ("Implicit Euler", d_data)):
        t_us = data.solve_time * 1e6
        median = np.median(t_us)
        n_outliers = int(np.sum(t_us > OUTLIER_FACTOR * median))
        print(
            f"{label}:\tmedian={median:.2f} us\tmean={t_us.mean():.2f} us\t"
            f"p99={np.percentile(t_us, 99):.2f} us\tmax={t_us.max():.2f} us\t"
            f"total={t_us.sum() * 1e-3:.2f} ms"
        )
        print(
            f"\tfirst 5 steps [us]: {np.array2string(t_us[:5], precision=2)}\t"
            f"outliers (>{OUTLIER_FACTOR:g}x median): {n_outliers}"
        )

    ratio = np.median(d_data.solve_time) / np.median(c_data.solve_time)
    print(f"Median ratio Implicit Euler / RK4:\t{ratio:.2f}")


def plot_solve_time_comparison(c_data: SimData, d_data: SimData):
    cont_time = c_data.solve_time * 1e6
    disc_time = d_data.solve_time * 1e6
    k = np.arange(cont_time.size)

    fig, (ax_all, ax_first) = plt.subplots(2, 1, figsize=(10, 7))

    ax_all.set_title("Solve time per step")
    ax_all.set_xlabel("Step k")
    ax_all.set_ylabel("Time [us]")
    ax_all.set_yscale("log")
    ax_all.plot(k, cont_time, label="RK4", color="r", lw=0.5)
    ax_all.plot(k, disc_time, label="Implicit Euler", color="g", lw=0.5)
    ax_all.legend()

    ax_first.set_title(f"First {N_FIRST} steps")
    ax_first.set_xlabel("Step k")
    ax_first.set_ylabel("Time [us]")
    ax_first.set_yscale("log")
    ax_first.plot(k[:N_FIRST], cont_time[:N_FIRST], label="RK4", color="r", marker=".")
    ax_first.plot(
        k[:N_FIRST], disc_time[:N_FIRST], label="Implicit Euler", color="g", marker="."
    )
    ax_first.legend()

    fig.tight_layout()
    plt.show()


def main():
    cont = "data/basic_rk4.h5"
    c_data = load_data(cont)
    disc = "data/basic_implicit_euler.h5"
    d_data = load_data(disc)

    print_time_stats(c_data, d_data)
    plot_solve_time_comparison(c_data, d_data)


if __name__ == "__main__":
    main()
