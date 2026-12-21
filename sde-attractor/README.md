# Two Limit Cycles with Noise

A 2D system with two circular limit cycles. Without noise, it settles onto one circle and goes round it for ever. With noise, it sometimes gets pushed over the barrier onto the other one.

I solve it in Julia in two ways: following one random trajectory at a time, and evolving the probability density of all of them.

<img src="density.gif" width="420" alt="Fokker–Planck density from t = 0 to 12">

The probability density from the Fokker–Planck solver, from t = 0 to 12. It starts as a blob inside the lower cycle, spreads around it, and leaks across to the upper one.

![A single trajectory from the SDE solver](https://media.githubusercontent.com/media/0thomasholland/computational-science-fun/refs/heads/main/sde-attractor/runs/run_013/figure.png)

One trajectory over 200 time units, coloured by time. The long straight spikes away from the circles are probably numerical errors, not part of the physics (see [Known problems](#known-problems)).

## Equations

### Potential

Cycle $i$ is a circle with centre $(c_{x,i}, c_{y,i})$ and radius $R_i$. The signed distance to it is

$$d_i = \sqrt{(x - c_{x,i})^2 + (y - c_{y,i})^2} - R_i$$

which is negative inside the circle and positive outside. The potential is

$$V(x, y) = \lambda \, d_1^2 \, d_2^2$$

so $V = 0$ on both circles. The code picks $\lambda$ so that $V$ equals `barrier` at the saddle between them. The centres and radii can be set separately, and the barrier height sets how hard it is to cross. The scaling is only right for concentric circles or circles that sit side by side, not for ones that overlap or are nested off-centre.

### Motion

The position $\mathbf{u} = (x, y)$ follows

$$d\mathbf{u} = \left(-\nabla V + f_\text{ang}\right) dt + \sigma \, d\mathbf{W}$$

The first term pulls towards the circles. The second drives rotation around both centres, weighted towards the nearer cycle:

$$f_\text{ang} = \sum_{i} w_i \, \omega_i \begin{pmatrix} -(y - c_{y,i}) \\ x - c_{x,i} \end{pmatrix}, \qquad w_1 = \frac{d_2^2}{d_1^2 + d_2^2}, \quad w_2 = \frac{d_1^2}{d_1^2 + d_2^2}$$

### Probability density

The density $\rho(x, y, t)$ of the same system follows the Fokker–Planck equation, where $f$ is the whole drift term above:

$$\frac{\partial \rho}{\partial t} = -\nabla \cdot (f \rho) + \frac{\sigma^2}{2} \nabla^2 \rho$$

This is solved on a 120 × 220 grid with upwind advection, central differences for diffusion and RK4 in time.

### Crossing times

For low noise and no rotation, Kramers' formula gives the mean time to cross the barrier as

$$\tau \approx C \exp\!\left(\frac{2 \Delta V}{\sigma^2}\right)$$

where $C$ depends on the shape of the potential. With the default settings $2\Delta V/\sigma^2 \approx 0.9$, so the noise is not low and crossings are common.

## Running

Julia 1.13 is the version in the manifest. Install the packages once:

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
```

| Command | What it does |
|---------|--------------|
| `julia --project run.jl` | Solves one trajectory and saves the data and figure in `runs/run_NNN/` |
| `julia --project -t auto sde_push.jl` | Solves the Fokker–Planck equation and saves frames, `mass_partition.png` and `density.mp4` in `fp_runs/run_NNN/` |
| `julia --project replot.jl 3` | Redraws the figure for run 3 |
| `julia --project make_video.jl` | Rebuilds the video for the run named in the file |
| `julia --project vector_field.jl` | Plots the drift as arrows |

Parameters are set at the top of `run.jl` and `sde_push.jl`, and snapshot times in `t_ends`. The files have `# %%` markers, so `run.jl` can also be run block by block in VS Code. Trajectory data (`.jld2`) is not in the repository, so `replot.jl` only works on runs you have made yourself.

### Parameters

| Field | Meaning |
|-------|---------|
| `cx1, cy1, R1` | Centre and radius of cycle 1 |
| `cx2, cy2, R2` | Centre and radius of cycle 2 |
| `barrier` | Height of the potential at the saddle |
| `ω1, ω2` | Angular velocity on each cycle, anticlockwise if positive |
| `σ` | Noise amplitude |
| `tspan, u0, solver, dt` | Time range, starting point, solver and first time step |

### Files

| File | Contents |
|------|----------|
| `src/potential.jl` | Potential, gradient and barrier |
| `src/system.jl` | Parameters, drift, noise and crossing detection |
| `src/plots.jl` | Trajectory figure |
| `src/io.jl` | Saving and loading runs |

## Runs

Runs 1–6 use concentric circles. Run 7 switches to signed distances, run 8 moves the circles apart, and runs 12 and 13 plot $d_1 - d_2$ to show which cycle the system is on.

## Known problems

- **Trajectory steps are too large.** `dt` only sets the first step. The adaptive solver then takes steps of about 10⁻³, and the path can jump far from the circles. Limiting the step to 10⁻⁴ removes the jumps. `run_013` needs to be run again with this fixed.
- **Crossing directions are unreliable.** The code works out the direction from the drift instead of from which side the path crossed to, and gets about half wrong. Noise near the boundary also logs many crossings that are not full transitions.
- **The printed Kramers estimate is too small.** The code uses $\exp(\Delta V/\sigma^2)$, without the factor of 2 or the constant $C$. It prints 1.56 for the default settings, while simulations gave a mean of about 20.
- **The density is too spread out.** Upwind advection smears it, which makes the rings about a third too wide on this grid.
- **`mass_partition.png` draws cycle 1 in white on a white background.**
- **Video export can fail on Apple silicon.** The bundled ffmpeg was killed by macOS on the machine I use. The frames are still saved.
