# Seismic wave modeller

A 2D simulator of waves through rock, written in Rust. It solves the velocity–stress equations with finite differences on a staggered grid (the Virieux scheme). It saves the waves as frames for a video.

![Three sources in a 16 km × 16 km uniform medium](output/1.gif)

Three sources in a uniform medium 16 km across. The colour shows how fast the ground is moving.

![Two sources in a two-layer medium](output/3.gif)

Two sources in a 10 km × 10 km model with slower rock above 5000 m and faster rock below (`two_layer_config.toml`). Waves reflect off the boundary between them and pass through it.

## Method

The grid stores velocities and stresses at different points, half a cell apart:

```
σxx,σzz ----vx---- σxx,σzz ----vx---- σxx,σzz
   |                 |                 |
   vz      σxz      vz      σxz      vz
   |                 |                 |
σxx,σzz ----vx---- σxx,σzz ----vx---- σxx,σzz
```

Each time step updates the velocities from the stresses, then the stresses from the velocities:

$$\frac{\partial v_x}{\partial t} = \frac{1}{\rho}\!\left[\frac{\partial \sigma_{xx}}{\partial x} + \frac{\partial \sigma_{xz}}{\partial z}\right], \qquad \frac{\partial v_z}{\partial t} = \frac{1}{\rho}\!\left[\frac{\partial \sigma_{xz}}{\partial x} + \frac{\partial \sigma_{zz}}{\partial z}\right]$$

$$\frac{\partial \sigma_{xx}}{\partial t} = (\lambda+2\mu)\frac{\partial v_x}{\partial x} + \lambda\frac{\partial v_z}{\partial z}, \qquad \frac{\partial \sigma_{zz}}{\partial t} = \lambda\frac{\partial v_x}{\partial x} + (\lambda+2\mu)\frac{\partial v_z}{\partial z}$$

$$\frac{\partial \sigma_{xz}}{\partial t} = \mu\!\left[\frac{\partial v_x}{\partial z} + \frac{\partial v_z}{\partial x}\right]$$

**Sources** add a Ricker wavelet equally to σxx and σzz, like a small explosion. They make only compression waves (P-waves). Shear waves (S-waves) appear when P-waves hit an edge or a boundary between rocks.

**Materials** can vary across the grid. The velocity points use the arithmetic mean of the density around them. The σxz points use the harmonic mean of μ.

**Energy** is a check on the run. The program prints it every `report_period` steps, with the potential part calculated from the stresses:

$$W = \frac{(\lambda+2\mu)(\sigma_{xx}^2+\sigma_{zz}^2) - 2\lambda\,\sigma_{xx}\sigma_{zz}}{8\mu(\lambda+\mu)} + \frac{\sigma_{xz}^2}{2\mu}$$

## Speed

Rayon, a Rust library, shares the updates between threads. My first version calculated them in parallel, but collected them in a list and wrote them back one at a time. Compared with the serial code, it was about 8 times slower on a 300 × 300 grid and 4 times slower on 1000 × 1000. Writing the results in place fixed this. With 12 threads:

| Grid | Serial | Parallel |
|------|--------|----------|
| 300 × 300, 0.5 s | 0.24 s | 0.15 s |
| 1000 × 1000, 0.1 s | 0.62 s | 0.20 s |

These times leave out drawing the frames, which takes most of a normal run.

## Checks

`cargo test --release -- --nocapture` checks that:

- total energy stays constant after the source finishes (to within 0.1% in a uniform model)
- P-waves travel at the right speed (2960 m/s for an expected 3000 m/s)
- all four edges reflect in the same way
- P-waves on their own have no curl
- the serial and parallel versions give identical results

`cargo test --release speed -- --ignored --nocapture` repeats the timings above.

## How to run it

You need Rust and `make`, plus `ffmpeg` for videos.

```bash
make run ITER=30          # 300 × 300 grid, 1.5 s, frames in output/30/
make video ITER=30        # output/30.mp4 and output/30.gif
```

`CONFIG` chooses the model and `ITER` the output number:

```bash
make run CONFIG=two_layer_config.toml ITER=31
```

Use a new `ITER` each time. The numbers 1, 2, 3, 10 and 20 hold the videos in this repository, and `make video` overwrites them. `make clean-output` deletes the frames and keeps the videos.

## Configuration

| File | Model |
|------|-------|
| `minimal_config.toml` | One source, 3 km × 3 km |
| `example_config.toml` | Three sources, 5 km × 5 km, with comments on each option |
| `two_layer_config.toml` | Two layers, 10 km × 10 km |
| `large_config.toml` | Three sources, 16 km × 16 km |

Add blocks of different rock with `[[regions]]`, using grid indices. Later regions overwrite earlier ones:

```toml
[[regions]]
x_start = 0
x_end   = 999
z_start = 500
z_end   = 999
vp  = 5000.0      # P-wave velocity (m/s)
vs  = 2887.0      # S-wave velocity (m/s), less than vp
rho = 3000.0      # density (kg/m³)
```

`trigger_time` delays a source, in seconds. `field` chooses what to plot: `vx`, `vz`, `vmag`, `divergence`, `curl`, `sigma_xx`, `sigma_zz` or `sigma_xz`.

If you leave out `dt`, the program sets it from the stability limit:

```
dt = cfl_safety * min(dx, dz) / (vp_max * √2)
```

Use at least 10 grid points for the shortest wavelength, which belongs to the S-waves. At 20 Hz and 1732 m/s that wavelength is 87 m, so the spacing should be 8.7 m or less. The example files use 10 m, which is slightly too coarse.

## Limits

All four edges are rigid walls, so every wave reflects back into the model. There is no free surface, so there are no Rayleigh waves.

## Next

- [ ] Free surface at the top edge
- [ ] Absorbing edges
- [ ] Fourth-order differences in space
- [ ] Read velocity and density models from a file
