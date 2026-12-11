from animate_cartpole import animate_cartpole
from load_data import load_adjoint_data, load_attributes, load_data
from plot_energy import plot_energy
from plot_optimization import (
    plot_angles,
    plot_control,
    plot_convergence,
    print_iteration_time_stats,
    print_optimization_summary,
    same_initial_problem,
)


def main():
    adj_path = "data/adjoint_implicit_euler.h5"
    # dynamics run with the initial guess u; only its first nodes are used
    before_path = "data/basic_implicit_euler.h5"

    attrs = load_attributes(adj_path)
    data = load_data(adj_path)
    adj = load_adjoint_data(adj_path)

    before = None
    if same_initial_problem(attrs, load_attributes(before_path)):
        before = load_data(before_path)
    else:
        print(f"{before_path}: different initial problem, skipping comparison")

    print_optimization_summary(adj, attrs)
    print_iteration_time_stats(adj)

    plot_convergence(adj, attrs)
    plot_control(data, attrs)
    plot_angles(data, before)

    plot_energy(data, label="optimized")
    animate_cartpole(data, 30, save_path="figures/swingup.mp4")


if __name__ == "__main__":
    main()
