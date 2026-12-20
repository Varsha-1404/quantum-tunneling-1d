# 1D Quantum Tunneling Simulation

This project simulates a 1D quantum wavepacket hitting a rectangular potential barrier using the Crank-Nicolson method in Python (natural units `hbar = 1`, `m = 1`). It also checks the exact plane-wave tunneling formula `T(E)` against an independent transfer-matrix solver.

## What it does and how it works

- `tunneling_1d.py` sets up a 361-point spatial grid from `x = -35` to `x = 55`, places a rectangular barrier of height `V0 = 2.5` and width `a = 1.0` from `x = 4` to `x = 5`, and sends a Gaussian wavepacket (`x0 = -12`, `sigma = 2.5`, `k0 = 2.0`, mean energy `E0 = 2.0 < V0`) toward it. It advances the wavefunction for 250 steps (`dt = 0.08`) using Crank-Nicolson (`np.linalg.solve`) so total probability stays conserved. It also computes `T(E)` from `E = 0.2` to `5.0` using both the textbook analytical formula and a 40-slice 2x2 transfer matrix, and saves the numbers in `results/tunneling_summary.csv`.
- `plots.py` saves four time snapshots of `|psi(x, t)|^2` and the `T(E)` comparison curve in `figures/`.

## How to run

Install numpy and matplotlib:
```bash
pip install -r requirements.txt
```

Run the simulation and make the plots:
```bash
python tunneling_1d.py
```

## Results

![Wavepacket Snapshots](figures/wavepacket_snapshots.png)

![Transmission Curve](figures/transmission_curve.png)

Even though the wavepacket mean energy `E0 = 2.0` is below the barrier height `V0 = 2.5`, part of the wave leaks through the barrier by `t = 20.0`. At the end of the run, total probability norm is `1.00000000`, with reflected probability `R = 0.8001` and transmitted probability `T = 0.1999`. The single-energy plane-wave formula at `E0 = 2.0` gives `T = 0.3167` (the wavepacket gives a lower value because it spreads across energies below and above `E0`, where `T(E)` drops rapidly on the low-energy side). Across `E = 0.2` to `5.0`, the transfer matrix matches the analytical formula to `2.28e-15`.
