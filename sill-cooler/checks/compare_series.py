"""Compare cooler.py with a series solution of the same problem.

Run from sill-cooler/ with: uv run checks/compare_series.py
"""

from pathlib import Path

import numpy as np

# Run the model part of cooler.py, without the plotting, on N points
SOURCE = (Path(__file__).parent.parent / "cooler.py").read_text()
SOURCE = SOURCE.split('print("Plotting")')[0].replace("tqdm.trange", "range")


def run_model(N):
    assert "N = 100 " in SOURCE
    model = {}
    exec(SOURCE.replace("N = 100 ", f"N = {N} "), model)
    return model


def series_solution(m, t, terms=4000):
    """The sill temperature is the real part of delta_T exp(a t). The solution is the
    matching profile, minus sine modes that cancel it at t = 0 and then decay."""
    z, d, kappa = m["z"], m["d"], m["kappa"]
    a = (-1 + 0.25j) / m["tau"]
    q = np.sqrt(a / kappa)
    forced = np.exp(a * t) * np.sinh(q * (d - z)) / np.sinh(q * d)
    k = np.arange(1, terms + 1)[:, None] * np.pi / d
    modes = 2 / d * k / (k**2 + q**2) * np.sin(k * z) * np.exp(-kappa * k**2 * t)
    return m["Ts"] + m["delta_T"] * (forced - modes.sum(axis=0)).real


print("Largest error (°C)")
for N in (50, 100, 200):
    m = run_model(N)
    errors = []
    for year in (1000, 5000, 10000):
        n = int(year * m["years"] / m["dt"])
        error = np.abs(m["T"][n] - series_solution(m, n * m["dt"])).max()
        errors.append(f"{year} years: {error:.3f}")
    print(f"  {N} points  ", "  ".join(errors))

m = run_model(100)
print("Hottest point")
for year in (5000, 10000):
    profile = m["T"][int(year * m["years"] / m["dt"])]
    print(f"  {year} years: {profile.max():.0f} °C, {m['z'][profile.argmax()]:.0f} m above the sill")
