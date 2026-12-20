import cmath
import math
import os
import numpy as np


def make_barrier(x, x_start, width, V0):
    V = np.zeros_like(x)
    for i in range(len(x)):
        if x_start <= x[i] <= x_start + width:
            V[i] = V0
    return V


def exact_transmission(E, V0, width):
    if E <= 0.0:
        return 0.0
    if abs(E - V0) < 1e-12:
        return 1.0 / (1.0 + 0.5 * V0 * width * width)
    if E < V0:
        kappa = math.sqrt(2.0 * (V0 - E))
        s = math.sinh(kappa * width)
        denom = 1.0 + (V0 * V0 * s * s) / (4.0 * E * (V0 - E))
        return 1.0 / denom
    q = math.sqrt(2.0 * (E - V0))
    s = math.sin(q * width)
    denom = 1.0 + (V0 * V0 * s * s) / (4.0 * E * (E - V0))
    return 1.0 / denom


def transfer_matrix_transmission(E, V0, width, n_slices=100):
    dx = width / float(n_slices)
    k0 = math.sqrt(2.0 * E)
    M = np.eye(2, dtype=complex)

    for i in range(n_slices):
        if E < V0:
            q = 1j * math.sqrt(2.0 * (V0 - E))
        else:
            q = complex(math.sqrt(2.0 * (E - V0)), 0.0)
        c = cmath.cos(q * dx)
        s = cmath.sin(q * dx)
        step = np.array([[c, s / q], [-q * s, c]], dtype=complex)
        M = step @ M

    m11 = M[0, 0]
    m12 = M[0, 1]
    m21 = M[1, 0]
    m22 = M[1, 1]
    inv_t = 0.5 * (m11 + m22 - 1j * k0 * m12 + 1j * m21 / k0)
    return float(1.0 / (abs(inv_t) ** 2))


def make_hamiltonian(x, V):
    n = len(x)
    dx = x[1] - x[0]
    kin = 1.0 / (2.0 * dx * dx)
    H = np.zeros((n, n), dtype=complex)
    for i in range(n):
        H[i, i] = 2.0 * kin + V[i]
        if i > 0:
            H[i, i - 1] = -kin
        if i < n - 1:
            H[i, i + 1] = -kin
    return H


def initial_packet(x, x0, sigma, k0):
    psi = np.exp(-((x - x0) ** 2) / (4.0 * sigma * sigma)) * np.exp(1j * k0 * x)
    psi[0] = 0.0
    psi[-1] = 0.0
    dx = x[1] - x[0]
    norm = math.sqrt(float(np.sum(np.abs(psi) ** 2) * dx))
    return psi / norm


def run_wavepacket():
    x = np.linspace(-35.0, 55.0, 361)
    dx = x[1] - x[0]
    x_start = 4.0
    width = 1.0
    V0 = 2.5
    x0 = -12.0
    sigma = 2.5
    k0 = 2.0
    dt = 0.08
    n_steps = 250

    V = make_barrier(x, x_start, width, V0)
    H = make_hamiltonian(x, V)
    I_mat = np.eye(len(x), dtype=complex)
    A = I_mat + 0.5j * dt * H
    B = I_mat - 0.5j * dt * H

    psi = initial_packet(x, x0, sigma, k0)
    snap_steps = [0, 95, 130, 250]
    snapshots = {}
    if 0 in snap_steps:
        snapshots[0.0] = np.abs(psi) ** 2

    for step in range(1, n_steps + 1):
        rhs = B @ psi
        psi = np.linalg.solve(A, rhs)
        if step in snap_steps:
            snapshots[round(step * dt, 2)] = np.abs(psi) ** 2

    prob = np.abs(psi) ** 2
    norm_final = float(np.sum(prob) * dx)
    right_mask = x > (x_start + width)
    left_mask = x < x_start
    transmitted = float(np.sum(prob[right_mask]) * dx)
    reflected = float(np.sum(prob[left_mask]) * dx)

    return x, V, snapshots, norm_final, reflected, transmitted, k0, V0, width


def scan_transmission(V0, width):
    energies = np.linspace(0.2, 5.0, 121)
    exact_vals = np.zeros_like(energies)
    tm_vals = np.zeros_like(energies)
    for i in range(len(energies)):
        exact_vals[i] = exact_transmission(energies[i], V0, width)
        tm_vals[i] = transfer_matrix_transmission(energies[i], V0, width, 40)
    return energies, exact_vals, tm_vals


def save_summary(norm_final, reflected, transmitted, t_exact_e0, max_tm_err):
    os.makedirs("results", exist_ok=True)
    with open("results/tunneling_summary.csv", "w") as f:
        f.write("quantity,value\n")
        f.write(f"final_norm,{norm_final:.10f}\n")
        f.write(f"reflected_prob,{reflected:.6f}\n")
        f.write(f"transmitted_prob_wavepacket,{transmitted:.6f}\n")
        f.write(f"exact_plane_wave_T_at_E0,{t_exact_e0:.6f}\n")
        f.write(f"max_transfer_matrix_error,{max_tm_err:.2e}\n")


def check_physics():
    t_low = exact_transmission(2.0, 2.5, 1.0)
    tm_low = transfer_matrix_transmission(2.0, 2.5, 1.0, 40)
    tm_high = transfer_matrix_transmission(3.5, 2.5, 1.0, 40)
    t_high = exact_transmission(3.5, 2.5, 1.0)
    t_eq = exact_transmission(2.5, 2.5, 1.0)
    t_wide = exact_transmission(2.0, 2.5, 2.0)

    assert abs(t_low - tm_low) < 1e-6
    assert abs(t_high - tm_high) < 1e-6
    assert 0.0 < t_wide < t_low < t_eq < t_high < 1.0

    print(
        f"check passed: T(E=2.0,a=1)={t_low:.4f}, T(E=2.0,a=2)={t_wide:.4f}, "
        f"T(E=V0)={t_eq:.4f}, T(E=3.5)={t_high:.4f}, tm_err={abs(t_low - tm_low):.2e}"
    )


def main():
    from plots import make_all_plots

    check_physics()

    x, V, snapshots, norm_final, reflected, transmitted, k0, V0, width = run_wavepacket()
    energies, exact_vals, tm_vals = scan_transmission(V0, width)
    E0 = 0.5 * k0 * k0
    t_exact_e0 = exact_transmission(E0, V0, width)
    max_tm_err = float(np.max(np.abs(exact_vals - tm_vals)))

    assert abs(norm_final - 1.0) < 1e-8
    assert max_tm_err < 1e-5

    save_summary(norm_final, reflected, transmitted, t_exact_e0, max_tm_err)
    make_all_plots(x, V, snapshots, energies, exact_vals, tm_vals, V0, E0)

    print(
        f"wavepacket (E0={E0:.1f} < V0={V0:.1f}): norm={norm_final:.8f}, "
        f"R={reflected:.4f}, T={transmitted:.4f}, plane-wave T(E0)={t_exact_e0:.4f}"
    )


if __name__ == "__main__":
    main()
