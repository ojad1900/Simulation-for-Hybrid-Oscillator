# Simulation-for-Hybrid-Oscillator

This repository contains the minimal code, `sim.py`, to run the stochastic simulation and regenerate **Figure 2** of the manuscript (`displacement.pdf` in the repository):

> Classical-quantum oscillators as diffusive processes in phase space (PRA submission)

Because the simulation is stochastic, *individual realizations will vary*. To aid reproducibility, the script accepts a fixed RNG seed -- the simulation parameters (and hyperparameters) are the same as the ones used to generate the published figure.

Tested with Python 3.11 on macOS.
