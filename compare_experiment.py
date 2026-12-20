import csv
import math
import os
import numpy as np
import matplotlib.pyplot as plt


def load_ra_tox(path):
    ra = []
    tox = []
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            if len(row) >= 2 and row[0].strip() != "":
                ra.append(float(row[0]))
                tox.append(float(row[1]))
    return np.array(tox), np.array(ra)


def load_ps_exp(path):
    tox = []
    ps = []
    err_pos = []
    err_neg = []
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            if len(row) >= 5 and row[0].strip() != "":
                tox.append(float(row[0]))
                ps.append(float(row[2]))
                err_pos.append(abs(float(row[3])))
                err_neg.append(abs(float(row[4])))
    return np.array(tox), np.array(ps), np.array(err_neg), np.array(err_pos)


def load_model(path):
    tox = []
    ra = []
    ps = []
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        started = False
        for row in reader:
            if not started:
                if len(row) >= 3 and row[0].strip().lower().startswith("tox"):
                    started = True
                continue
            if len(row) >= 3 and row[0].strip() != "":
                tox.append(float(row[0]))
                ra.append(float(row[1]))
                ps.append(float(row[2]))
    return np.array(tox), np.array(ra), np.array(ps)


def main():
    tox_ra, ra_exp = load_ra_tox("data/si_mtj_RA_vs_tox_10K.csv")
    tox_ps, ps_exp, err_neg, err_pos = load_ps_exp("data/si_mtj_Ps_exp_10K.csv")
    tox_mod, ra_mod, ps_mod = load_model("data/si_mtj_model.csv")

    log_ra = np.log(ra_exp)
    slope, intercept = np.polyfit(tox_ra, log_ra, 1)
    ra_fit = np.exp(intercept + slope * tox_ra)
    r2_log = float(np.corrcoef(log_ra, intercept + slope * tox_ra)[0, 1] ** 2)
    kappa_per_A = 0.5 * slope

    mask_mod = (tox_mod >= 0.0) & (tox_mod <= 18.0)

    os.makedirs("results", exist_ok=True)
    with open("results/experiment_comparison.csv", "w") as f:
        f.write("metric,value\n")
        f.write(f"n_ra_devices,{len(tox_ra)}\n")
        f.write(f"n_ps_devices,{len(tox_ps)}\n")
        f.write(f"wkb_slope_per_A,{slope:.4f}\n")
        f.write(f"effective_kappa_per_A,{kappa_per_A:.4f}\n")
        f.write(f"log_RA_fit_R2,{r2_log:.4f}\n")
        f.write(f"max_Ps_exp,{float(np.max(ps_exp)):.4f}\n")

    os.makedirs("figures", exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))

    t_line = np.linspace(float(np.min(tox_ra)) - 0.5, float(np.max(tox_ra)) + 0.5, 100)
    axes[0].semilogy(tox_ra, ra_exp, "o", color="#1f77b4", markersize=6, label="Lab data (10 K Si MTJs)")
    axes[0].semilogy(t_line, np.exp(intercept + slope * t_line), "--", color="#d62728", linewidth=2.0, label=f"1D WKB fit (R^2 = {r2_log:.3f})")
    axes[0].set_title("Tunneling Resistance-Area vs Barrier Thickness")
    axes[0].set_xlabel("Total barrier thickness t_ox (A)")
    axes[0].set_ylabel("RA product (log scale)")
    axes[0].legend(loc="lower right", fontsize=8)
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].errorbar(tox_ps, ps_exp, yerr=[err_neg, err_pos], fmt="o", color="#1f77b4", capsize=3, markersize=5, label="Lab data (10 K, error bars)")
    axes[1].plot(tox_mod[mask_mod], ps_mod[mask_mod], "-", color="#d62728", linewidth=2.0, label="Paper theoretical model")
    axes[1].set_title("Spin Tunneling Efficiency vs Barrier Thickness")
    axes[1].set_xlabel("Total barrier thickness t_ox (A)")
    axes[1].set_ylabel("Spin polarization P_s")
    axes[1].set_xlim(3.5, 15.5)
    axes[1].set_ylim(-0.02, 0.42)
    axes[1].legend(loc="upper left", fontsize=8)
    axes[1].grid(True, alpha=0.3)

    fig.suptitle("Theory vs Real 10 K Si Tunnel Junctions (Yu et al., Zenodo 10.5281/zenodo.21736909)", fontsize=11)
    fig.tight_layout()
    fig.savefig("figures/theory_vs_experiment.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    assert r2_log > 0.80
    print(f"comparison passed: {len(tox_ra)} devices, effective kappa={kappa_per_A:.3f} 1/A, log-RA R^2={r2_log:.4f}, max Ps={np.max(ps_exp):.3f}")


if __name__ == "__main__":
    main()
