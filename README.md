# 1D Quantum Tunneling and Silicon Tunnel Junction Analysis

This project simulates a 1D quantum wavepacket tunneling through a rectangular potential barrier using the Crank-Nicolson method (`hbar = 1`, `m = 1`), verifies the analytical transmission formula `T(E)` with a transfer matrix, and then tests exponential barrier tunneling against real 10 K experimental data from Silicon ferromagnetic tunnel junctions.

## What it does and how it works

- `tunneling_1d.py` evolves a Gaussian wavepacket (`x0 = -12`, `sigma = 2.5`, `k0 = 2.0`, `E0 = 2.0 < V0 = 2.5`, barrier width `a = 1.0`) for 250 Crank-Nicolson steps (`dt = 0.08`) and verifies `T(E)` from `E = 0.2` to `5.0` against a 40-slice 2x2 transfer-matrix solver.
- `plots.py` saves four probability density snapshots and the `T(E)` curve in `figures/`.
- `compare_experiment.py` loads real 10 K lab data from `Fe/MgO/MgAl2O4/Si` ferromagnetic tunnel junctions in `data/` and compares (1) measured `RA` vs barrier thickness `t_ox` against a straight-line 1D WKB exponential fit on a log scale, and (2) measured spin tunneling efficiency `Ps` (with asymmetric error bars) against the paper's theoretical model curve.

## Data source

Real experimental tunnel junction data and reference model curve in `data/` are from Yu, Sato, Tanaka, and Nakane, *Spin injection in Si-based ferromagnetic tunnel junctions with MgO/MgAl2O4 barriers: Experimental and theoretical investigation of barrier thickness-dependent spin tunneling efficiency*, Zenodo, DOI: `10.5281/zenodo.21736909` (CC BY 4.0).

## How to run

Install numpy and matplotlib:
```bash
pip install -r requirements.txt
```

Run the 1D wavepacket simulation:
```bash
python tunneling_1d.py
```

Run the theory vs real 10 K tunnel junction comparison:
```bash
python compare_experiment.py
```

## Results

![Wavepacket Snapshots](figures/wavepacket_snapshots.png)

![Transmission Curve](figures/transmission_curve.png)

With `E0 = 2.0 < V0 = 2.5`, part of the wavepacket tunnels through by `t = 20.0`. Total probability norm stays `1.00000000`, with reflected `R = 0.8001` and transmitted `T = 0.1999`. The single-energy plane-wave formula gives `T(E0) = 0.3167` (lower for the wavepacket because its energy spread drops sharply on the low-energy side). The transfer matrix matches the analytical formula to `2.28e-15`.

### Theory vs Practical Lab Data

![Theory vs Experiment](figures/theory_vs_experiment.png)

Across **`16` real 10 K Silicon tunnel junctions** (`t_ox = 4.65 A` to `17.4 A`), the resistance-area product `RA` jumps over 4 orders of magnitude (`600` to `1.6e7`), following an exponential WKB tunneling law (`effective kappa = 0.448 1/A`, log-scale **`R^2 = 0.9312`**) with realistic device-to-device scatter from barrier roughness and interface variations. Spin polarization `Ps` rises up to **`0.335`** and tracks the general trend of the paper's theoretical model curve within experimental error bars.
