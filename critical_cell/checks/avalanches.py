# /// script
# requires-python = ">=3.12"
# dependencies = ["matplotlib", "numpy"]
# ///
"""Measure when a sandpile run reaches the critical state, and its avalanche sizes.

    make -C 2d run ARGS="40 50000 1"
    uv run checks/avalanches.py 2d/output.csv --plot avalanches.png
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("csv")
parser.add_argument("--plot")
args = parser.parse_args()

grid = {}
unstable = set()
threshold = None
total = 0
totals, sizes = [], []  # one entry per grain

with open(args.csv) as f:
    for line in f:
        if line.startswith("#INIT"):
            continue
        if line.startswith("#D"):
            grain = int(line[2:])
            if grain > len(sizes):
                if sizes:
                    totals.append(total)
                sizes.append(0)
            else:
                # Every unstable cell topples once in each sweep
                sizes[-1] += len(unstable)
            continue
        *cell, value = map(int, line.split(","))
        cell = tuple(cell)
        threshold = threshold or 2 * len(cell)
        total += value - grid.get(cell, 0)
        grid[cell] = value
        (unstable.add if value >= threshold else unstable.discard)(cell)
totals.append(total)

cells = np.prod(np.max(list(grid), axis=0))
density = np.array(totals) / cells
steady = density[-len(density) // 4 :].mean()
settled = int(np.argmax(density >= 0.99 * steady)) + 1
print(f"{len(sizes)} grains on {cells} cells")
print(f"Steady density: {steady:.2f} grains per cell, first within 1% after {settled} grains")

sizes = np.array(sizes[2 * settled :])
sizes = sizes[sizes > 0]
edges = np.unique(np.logspace(0, np.log10(sizes.max() + 1), 25).astype(int))
counts, _ = np.histogram(sizes, edges)
centres = np.sqrt(edges[1:] * edges[:-1])
probability = counts / np.diff(edges) / counts.sum()
fit = (counts > 0) & (centres > 3) & (centres < 300)
slope = np.polyfit(np.log(centres[fit]), np.log(probability[fit]), 1)[0]
print(f"{len(sizes)} avalanches, largest {sizes.max()} topplings, slope {slope:.2f} for sizes 3 to 300")

if args.plot:
    keep = counts > 0
    plt.figure(figsize=(6, 4))
    plt.loglog(centres[keep], probability[keep], "o")
    plt.xlabel("Avalanche size (topplings)")
    plt.ylabel("Probability density")
    plt.tight_layout()
    plt.savefig(args.plot, dpi=150)
