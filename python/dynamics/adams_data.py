import matplotlib.pyplot as plt
import numpy as np


def load_adams_data(path: str):

    # cart_q = np.loadtxt(path + "cart_q", dtype=np.float64, skiprows=8)
    # cart_qd = np.loadtxt(path + "cart_qd", dtype=np.float64, skiprows=8)
    # pole1_q = np.loadtxt(path + "pole1_q", dtype=np.float64, skiprows=8)
    # pole1_qd = np.loadtxt(path + "pole1_qd", dtype=np.float64, skiprows=8)
    # pole2_q = np.loadtxt(path + "pole2_q", dtype=np.float64, skiprows=8)
    # pole2_qd = np.loadtxt(path + "pole2_qd", dtype=np.float64, skiprows=8)

    data = np.loadtxt(path, dtype=np.float64, skiprows=3)

    state = data[:, 1 : data[:].size]
    time = data[:, 0]

    state[:, 2] += 0
    state[:, 5] *= -1
    state[:, 5] -= np.pi / 2
    state[:, 8] *= -1
    state[:, 8] += state[:, 5]

    return time, state

    # In ideal world no conversion needed, i will do it that way in the next iteration

    # cart_q[:, 2] -= np.pi / 2
    # pole1_q[:, 2] -= np.pi / 2
    # pole2_q[:, 2] -= np.pi / 2

    # state = np.concatenate(
    #     [cart_q, pole1_q, pole2_q, cart_qd, pole1_qd, pole2_qd], axis=1
    # )

    # return state


def print_adams_angles(time: np.ndarray, state: np.ndarray):

    fi1, fi2, fi3 = state[:, (2, 5, 8)].T

    fig, ax = plt.subplots()
    ax.plot(time, fi1, time, fi2, time, fi3)
    plt.show()


def main():
    time, data = load_adams_data("data/adams_data/h_1e-3/adams_0_30_30.tab")
    print_adams_angles(time, data)


if __name__ == "__main__":
    main()
