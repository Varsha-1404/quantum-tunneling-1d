import os
import numpy as np
import matplotlib.pyplot as plt


def plot_wavepacket_snapshots(x, V, snapshots, V0):
    os.makedirs("figures", exist_ok=True)
    times = list(snapshots.keys())
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.5), sharex=True, sharey=True)

    for idx in range(len(times)):
        ax = axes[idx // 2][idx % 2]
        t = times[idx]
        prob = snapshots[t]
        ax.plot(x, prob, color="#1f77b4", linewidth=1.8, label="|psi(x, t)|^2")
        ax.fill_between(x, 0.0, (V / V0) * 0.30, color="#d62728", alpha=0.25, label="Barrier (V0 = 2.5)")
        ax.set_title(f"t = {t:.1f}")
        ax.set_xlim(-28, 45)
        ax.set_ylim(0, 0.38)
        ax.grid(True, alpha=0.3)
        if idx % 2 == 0:
            ax.set_ylabel("Probability density")
        if idx >= 2:
            ax.set_xlabel("Position x")
        if idx == 0:
            ax.legend(loc="upper right", fontsize=8)

    fig.suptitle("1D Quantum Tunneling: Wavepacket Hitting Barrier (E0 = 2.0 < V0 = 2.5)", fontsize=12)
    fig.tight_layout()
    fig.savefig("figures/wavepacket_snapshots.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_transmission_curve(energies, exact_vals, tm_vals, V0, E0):
    os.makedirs("figures", exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.5, 5.0))

    ax.plot(energies, exact_vals, color="#1f77b4", linewidth=2.2, label="Exact formula T(E)")
    ax.plot(energies[::4], tm_vals[::4], "o", color="#ff7f0e", markersize=5, label="Transfer matrix check")
    ax.axvline(V0, color="#d62728", linestyle="--", linewidth=1.3, label=f"Barrier height V0 = {V0:.1f}")
    ax.axvline(E0, color="#2ca02c", linestyle=":", linewidth=1.5, label=f"Packet mean E0 = {E0:.1f}")

    ax.set_xlabel("Particle Energy E")
    ax.set_ylabel("Transmission Probability T(E)")
    ax.set_ylim(-0.03, 1.05)
    ax.set_title("Tunneling Transmission Probability Through a Rectangular Barrier (width = 1.0)")
    ax.legend(loc="lower right")
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("figures/transmission_curve.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def make_all_plots(x, V, snapshots, energies, exact_vals, tm_vals, V0, E0):
    plot_wavepacket_snapshots(x, V, snapshots, V0)
    plot_transmission_curve(energies, exact_vals, tm_vals, V0, E0)
