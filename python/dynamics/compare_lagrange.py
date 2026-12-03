import matplotlib.pyplot as plt
import numpy as np
from load_data import SimData, load_data


def plot_lagrange_comparison(c_data: SimData, d_data: SimData):
    time = c_data.time
    cont_lagrange = c_data.dynamics_lagrange
    disc_lagrange = d_data.dynamics_lagrange

    fig, ax = plt.subplots()

    ax.set_title("Lagrange Multiplier comparison")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Lambda Lagrange Multiplier [N/Nm]")

    ax.plot(time, cont_lagrange, label="RK4", color="r", lw=6, linestyle="dashed")
    ax.plot(time, disc_lagrange, label="Implicit Euler", color="g", lw=2)

    plt.show()


def print_lagrange_stats(c_data: SimData, d_data: SimData):
    cont_lagrange = c_data.dynamics_lagrange
    disc_lagrange = d_data.dynamics_lagrange

    diff = cont_lagrange - disc_lagrange
    max_abs_diff = np.abs(diff).max(axis=0)
    max_abs_cont = np.abs(cont_lagrange).max(axis=0)

    for i in range(diff.shape[1]):
        print(
            f"lambda_{i}:\tmax|diff|={max_abs_diff[i]:.3e}\t"
            f"max|lambda_RK4|={max_abs_cont[i]:.3e}\t"
            f"rel={max_abs_diff[i] / max_abs_cont[i]:.3e}"
        )
    print(f"Initial diff norm:\t{np.linalg.norm(diff[0]):.3e}")


def plot_lagrange_diff_norm(c_data: SimData, d_data: SimData):
    time = c_data.time
    diff = c_data.dynamics_lagrange - d_data.dynamics_lagrange
    diff_norm = np.linalg.norm(diff, axis=1)
    cont_norm = np.linalg.norm(c_data.dynamics_lagrange, axis=1)

    fig, ax = plt.subplots()

    ax.set_title("Lagrange multipliers: RK4 - Implicit Euler")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Norm [N/Nm]")

    ax.plot(time, diff_norm, label=r"$\|\lambda_{RK4} - \lambda_{IE}\|$", color="r")
    ax.plot(time, cont_norm, label=r"$\|\lambda_{RK4}\|$", color="b", alpha=0.4)
    ax.legend()

    plt.show()


def main():
    cont = "data/continuous/dynamics.h5"
    c_data = load_data(cont)
    disc = "data/discrete/dynamics.h5"
    d_data = load_data(disc)

    print_lagrange_stats(c_data, d_data)
    plot_lagrange_diff_norm(c_data, d_data)


if __name__ == "__main__":
    main()
