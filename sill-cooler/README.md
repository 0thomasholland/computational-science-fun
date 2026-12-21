# Sill Cooling

A 1D model of heat conducting from a sill up through 1 km of rock to the surface. The problem comes from the O21 past paper; I solved it numerically in Python.

![Temperature against time and height above the sill](output_smol.png)

The sill is at the bottom of the plot and the surface at the top. The heat spreads upwards while the sill itself cools, so the hottest point moves away from the sill. It is about 60 m above it after 5000 years (309 °C) and 280 m above it after 10,000 years (146 °C).

## Model

Temperature follows the heat equation

$$\frac{\partial T}{\partial t} = \kappa \frac{\partial^2 T}{\partial z^2}, \qquad \kappa = \frac{k}{\rho c_p}$$

where $z$ is height above the sill. The surface is held at $T_s$, the rock starts at $T_s$ everywhere, and the sill temperature is prescribed:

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

The sill is only a boundary condition. Its thickness, latent heat and own heat loss are not modelled.

## Method

The equation is solved with an explicit scheme, forward in time and centred in space (FTCS), on 100 points over 20,000 years. The scheme is stable for $\Delta t \le \Delta z^2 / 2\kappa$. The code uses $\Delta z^2 / 2.5\kappa$, about 1.4 years.

Checked against a series solution for the same boundary conditions, the largest error is 0.19 °C at 1000 years and 0.04 °C at 10,000 years. The error falls by about four times when the grid spacing is halved, as expected for a second-order scheme.

## Running

```bash
uv run cooler.py
```

This writes `output_smol.png`.

## Known problems

- The sill temperature is applied one time step late, and the first step starts at 20 °C instead of 820 °C. The effect is small: correcting it reduces the error at 5000 years from 0.085 °C to 0.037 °C.
