# Discrete Adjoint Gradients for Optimal Control of a Double Pendulum on a Cart

<p align="center">
  <img src="figures/swingup.gif" alt="Swing-up of the double pendulum on a cart" width="600">
</p>

## Overview

This repository contains a C++ implementation of a planar multibody model (cart + double pendulum, absolute coordinates, Lagrange multipliers) together with the **discrete adjoint method** for computing gradients of a cost functional with respect to the control sequence. It is preliminary research for a master's thesis on gradient-based Model Predictive Control (MPC).

Main objectives:

1. Discretization of the constrained equations of motion (DAE).
2. Discrete adjoint method derived directly from the discrete model.
3. Model Predictive Control (in progress).

## Current state

- **Dynamics.** Two formulations of the same model:
  - continuous, acceleration-level DAE integrated with explicit RK4, optional Baumgarte stabilization;
  - implicit Euler (BDF1) applied to the position-level DAE, solved with Newton–Raphson in every step.
- **Discrete adjoint.** Backward recursion obtained by differentiating exactly the BDF1 step residual used in the simulation (*discretize-then-differentiate*). Verified against central finite differences: relative error $`\sim 10^{-9}`$.
- **Optimization.** Steepest descent with an adaptive step (bold driver) and stopping criteria (gradient norm, cost stagnation, iteration limit). Swing-up from the hanging position in a 2 s horizon.
- **Cost of the gradient.** One adjoint sweep costs about **0.32** of a forward simulation; a full gradient by finite differences would need $2N = 4000$ simulations for $N = 2000$ steps.

Derivation of the method: [docs/discrete_adjoint.md](docs/discrete_adjoint.md).

## Example result

Preset `adjoint_implicit_euler`: $h = 10^{-3}$ s, horizon 2 s, initial guess $`u \equiv 2`$ N, 3000 iterations.

![Optimization result](figures/optimization_result.png)

The cost decreases from $`1.35\cdot 10^{3}`$ to $78$; the gradient norm drops by two orders of magnitude. Convergence is linear and slow (chaotic dynamics, single shooting), so the run stops on the iteration limit.

## Repository layout

```
include/, src/     C++ library (model, dynamics, discrete dynamics, adjoint, optimization, HDF5 output)
src/presets.cpp    simulation scenarios (presets)
tests/             finite-difference tests (constraint Jacobian, adjoint gradient)
python/            analysis and plotting scripts (uv project)
data/              HDF5 results (created on run); Adams reference data in data/adams_data/
docs/              derivations
figures/           figures used in this README
```

## Requirements

- CMake ≥ 3.28, a C++23 compiler (tested with GCC 13)
- Eigen ≥ 3.4, Boost (headers, `odeint`), HDF5 (C library)
- [HighFive](https://github.com/highfive-devs/highfive) v3.3.0 — downloaded automatically by CMake (`FetchContent`, needs internet on first configure)
- Python ≥ 3.12 and [uv](https://docs.astral.sh/uv/) for the analysis scripts

On Ubuntu 24.04:

```bash
sudo apt install cmake g++ libeigen3-dev libboost-dev libhdf5-dev
```

## Build

From the repository root. Release for running experiments, Debug (default) for development:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release

cmake -S . -B build-debug
cmake --build build-debug
```

Tests:

```bash
ctest --test-dir build-debug --output-on-failure
```

## Run

```bash
./build-release/cartpole
```

`main` runs three presets: `basic_rk4` and `basic_implicit_euler` (10 s simulation with constant force) and `adjoint_implicit_euler` (optimization). The full run takes a few minutes in Release, almost all of it in the optimization.

Results are written to `data/<preset name>.h5`. Datasets hold the trajectory $`z = [q;\ v;\ a;\ \lambda]`$, control, energy, constraint violation on three levels, Newton statistics and, for the optimization, the history of $J$, $`\Vert \nabla_u \hat J\Vert`$ and timings. All preset parameters are stored as HDF5 attributes. Presets are defined in [`src/presets.cpp`](src/presets.cpp).

## Analysis

From the repository root:

```bash
uv run --project python python/dynamics/analyze_optimization.py   # summary, plots, animation
uv run --project python python/dynamics/make_readme_figure.py     # figures/optimization_result.png
uv run --project python python/dynamics/plot_energy.py            # energy: RK4 vs BDF1
```

The environment is pinned in `python/uv.lock`.

## Roadmap

- Quantitative comparison of the integration schemes (step size, energy, constraints on three levels, Newton statistics), including comparison at the same DAE index.
- MPC: closed loop with warm start, short horizon, force limits.
- Container image with the toolchain and dependencies.