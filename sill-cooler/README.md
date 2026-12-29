# Sill cooling

A 1D model of heat moving from a sill (a sheet of hot intruded rock) up through 1 km of rock to the surface. The problem comes from the O21 past paper. I solved it numerically in Python.

![Temperature against time and height above the sill](output_smol.png)

The sill is at the bottom of the plot and the surface at the top. The heat spreads upwards while the sill cools, so the hottest point moves away from the sill. After 5000 years the hottest point is 309 °C, about 60 m above the sill. After 10,000 years it is 146 °C, about 280 m above.

## Model

Temperature follows the heat equation

$$\frac{\partial T}{\partial t} = \kappa \frac{\partial^2 T}{\partial z^2}, \qquad \kappa = \frac{k}{\rho c_p}$$

where $z$ is height above the sill. The surface stays at $T_s$ and all the rock starts at $T_s$. The sill temperature follows a set curve:

$$T(0, t) = T_s + \Delta T \, e^{-t/\tau} \cos\!\left(\frac{t}{4\tau}\right)$$

| Parameter | Value |
|-----------|-------|
| Distance from sill to surface | 1000 m |
| Density $\rho$ | 2700 kg/m³ |
| Heat capacity $c_p$ | 1000 J/(kg K) |
| Conductivity $k$ | 2.5 W/(m K) |
| Surface temperature $T_s$ | 20 °C |
| Temperature scale $\Delta T$ | 800 °C |
| Timescale $\tau$ | 5000 years |

The sill is only a boundary condition. The model leaves out its thickness, latent heat and heat loss.

## Method

I solve the equation with an explicit scheme, forward in time and centred in space (FTCS). The grid has 100 points and the run covers 20,000 years. The scheme is stable for $\Delta t \le \Delta z^2 / 2\kappa$. The code uses $\Delta z^2 / 2.5\kappa$, about 1.4 years.

`uv run checks/compare_series.py` compares the result with a series solution for the same boundary conditions. The largest error is 0.16 °C at 1000 years and 0.01 °C at 10,000 years. Half the grid spacing gives about a quarter of the error, as expected for a second-order scheme.

## How to run it

```bash
uv run cooler.py
```

This writes `output_smol.png`.
