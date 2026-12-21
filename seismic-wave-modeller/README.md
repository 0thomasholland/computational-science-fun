# Seismic Wave Modeller

A 2D elastic wave simulator written in Rust. It solves the velocity–stress equations with finite differences on a staggered grid (the Virieux scheme) and saves the wavefield as frames for a video.

![Three sources in a 16 km × 16 km uniform medium](output/1.gif)

Three sources in a uniform medium 16 km across. The colour shows how fast the ground is moving.

![Two sources in a two-layer medium](output/3.gif)

Two sources in a 10 km × 10 km model with slower rock below 5000 m on the plot and faster rock above (`two_layer_config.toml`). Waves reflect off the boundary between them and pass through it.

## Method

Velocities and stresses are stored at different points on the grid, half a cell apart:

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

**Sources** add a Ricker wavelet equally to σxx and σzz, like a small explosion. They only make P-waves. S-waves appear when those hit an edge or a boundary between rocks.

**Materials** can vary across the grid. Density is averaged arithmetically onto the velocity points, and μ harmonically onto the σxz points.

**Energy** is printed every 100 steps as a check. The potential part is calculated from the stresses:

$$W = \frac{(\lambda+2\mu)(\sigma_{xx}^2+\sigma_{zz}^2) - 2\lambda\,\sigma_{xx}\sigma_{zz}}{8\mu(\lambda+\mu)} + \frac{\sigma_{xz}^2}{2\mu}$$

## Checks

- Once the source has finished, total energy stays within about 0.35% on a 300 × 300 grid.
- P-waves travel at 2960 m/s in rock where they should travel at 3000 m/s.

## Running

You need Rust and `make`, plus `ffmpeg` for videos.

```bash
make run ITER=30          # 300 × 300 grid, 1.5 s, frames in output/30/
make video ITER=30        # output/30.mp4 and output/30.gif
```

`CONFIG` chooses the model and `ITER` the output number:

```bash
make run CONFIG=two_layer_config.toml ITER=31
```

Use a new `ITER` each time. The numbers 1, 2, 3, 10 and 20 hold the videos in this repository, and `make video` overwrites them. `make clean-output` deletes the whole `output/` folder, including those videos.

## Configuration

| File | Model |
|------|-------|
| `minimal_config.toml` | One source, 3 km × 3 km |
| `example_config.toml` | Three sources, 5 km × 5 km, with comments on each option |
| `two_layer_config.toml` | Two layers, 10 km × 10 km |
| `large_config.toml` | Three sources, 16 km × 16 km |

Blocks of different rock are added with `[[regions]]`, using grid indices. Later regions overwrite earlier ones:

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

If `dt` is left out, it is set from the stability limit:

$$\Delta t = \texttt{cfl\_safety} \times \frac{\min(\Delta x, \Delta z)}{v_{p,\max}\sqrt{2}}$$

As a rule of thumb, use at least 10 grid points for the shortest wavelength, which belongs to the S-waves. At 20 Hz and 1732 m/s that is 87 m, so the spacing should be 8.7 m or less. The example files use 10 m, slightly coarser than this.

## Known problems

- **The parallel version is slower than the serial one.** With 12 threads it took about 8 times as long on a 300 × 300 grid and 4 times as long on 1000 × 1000. It works out the updates in parallel, but collects them all in a list and writes them back one at a time. The results are identical.
- **Only two of the four edges are rigid walls.** At the far edges the normal stress stays at zero instead, so waves reflect with the opposite sign. There is no true free surface, so there are no Rayleigh waves.
- **Divergence and curl are approximate.** They ignore the half-cell offsets, so a pure P-wave shows some false curl, up to 20% of the divergence.
- **Plots draw z upwards**, so depth increases towards the top.
- **`image_width`, `image_height` and `report_period` have no effect.**

## Next

- [ ] Write updates in place so that the parallel version is faster
- [ ] Free surface at the top edge
- [ ] Absorbing edges
- [ ] Fourth-order differences in space
- [ ] Read velocity and density models from a file
