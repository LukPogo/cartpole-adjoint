from dataclasses import dataclass

import h5py
import numpy as np


@dataclass
class SimData:
    time: np.ndarray
    states: np.ndarray
    controls: np.ndarray
    energy: np.ndarray
    dynamics_lagrange: np.ndarray
    solve_time: np.ndarray


def load_data(path) -> SimData:

    with h5py.File(path, "r") as file:
        time = np.asarray(file["time"], dtype=np.float64)
        z = np.asarray(file["z"], dtype=np.float64)
        u = np.asarray(file["u"], dtype=np.float64)
        energy = np.asarray(file["energy"], dtype=np.float64)
        solve_time = np.asarray(file["solve_time"], dtype=np.float64).ravel()

    states = z[:, 0:18]
    dynamics_lagrange = z[:, 27:34]

    return SimData(time, states, u, energy, dynamics_lagrange, solve_time)


@dataclass
class PhiData:
    phi_pos: np.ndarray
    phi_vel: np.ndarray
    phi_acc: np.ndarray


def load_phi_data(path):
    with h5py.File(path, "r") as file:
        phi_pos = np.asarray(file["phi_pos"], dtype=np.float64)
        phi_vel = np.asarray(file["phi_vel"], dtype=np.float64)
        phi_acc = np.asarray(file["phi_acc"], dtype=np.float64)

    return PhiData(phi_pos, phi_vel, phi_acc)


@dataclass
class AdjointData:
    J: np.ndarray
    norm_dJ_du: np.ndarray
    time_step_search: np.ndarray
    time_adjoint: np.ndarray
    simulation_counter: np.ndarray


def load_adjoint_data(path) -> AdjointData:

    with h5py.File(path, "r") as file:
        J = np.asarray(file["J"], dtype=np.float64).ravel()
        norm_dJ_du = np.asarray(file["norm_dJ_du"], dtype=np.float64).ravel()
        time_step_search = np.asarray(
            file["time_step_search"], dtype=np.float64
        ).ravel()
        time_adjoint = np.asarray(file["time_adjoint"], dtype=np.float64).ravel()
        simulation_counter = np.asarray(
            file["simulation_counter"], dtype=np.int64
        ).ravel()

    return AdjointData(
        J, norm_dJ_du, time_step_search, time_adjoint, simulation_counter
    )


def load_attributes(path) -> dict:

    with h5py.File(path, "r") as file:
        attrs = {}
        for key, value in file.attrs.items():
            if isinstance(value, bytes):
                value = value.decode()
            attrs[key] = value

    return attrs
