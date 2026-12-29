# Two limit cycles with noise

A 2D system with two circular limit cycles, which are loops that the system settles onto. Without noise, it goes round one circle for ever. Noise sometimes pushes it over the barrier onto the other one.

I solve it in Julia in two ways: as single random trajectories, using a stochastic differential equation (SDE), and as the probability density of all of them.

<img src="density.gif" width="420" alt="Fokker–Planck density from t = 0 to 12">

The probability density from the Fokker–Planck solver, from t = 0 to 12. It starts as a blob inside the lower cycle, spreads around it, and leaks across to the upper one.

![A single trajectory from the SDE solver](https://media.githubusercontent.com/media/0thomasholland/computational-science-fun/refs/heads/main/sde-attractor/runs/run_014/figure.png)

One trajectory over 200 time units. Dotted lines mark each move from one circle to the other.

## Equations

### Potential

Cycle $i$ is a circle with centre $(c_{x,i}, c_{y,i})$ and radius $R_i$. The signed distance to it is

$$d_i = \sqrt{(x - c_{x,i})^2 + (y - c_{y,i})^2} - R_i$$

which is negative inside the circle and positive outside. The potential is

$$V(x, y) = \lambda \, d_1^2 \, d_2^2$$

so $V = 0$ on both circles. The code picks $\lambda$ so that $V$ equals `barrier` at the saddle between them. You can set the centres and radii separately. A higher barrier is harder to cross. The circles must be concentric or side by side. The code rejects ones that overlap or are nested off-centre, because this scaling would be wrong for them.

### Motion

The position $\mathbf{u} = (x, y)$ follows

$$d\mathbf{u} = \left(-\nabla V + f_\text{ang}\right) dt + \sigma \, d\mathbf{W}$$

The first term pulls towards the circles. The second drives rotation around both centres, weighted towards the nearer cycle:

$$f_\text{ang} = \sum_{i} w_i \, \omega_i \begin{pmatrix} -(y - c_{y,i}) \\ x - c_{x,i} \end{pmatrix}, \qquad w_1 = \frac{d_2^2}{d_1^2 + d_2^2}, \quad w_2 = \frac{d_1^2}{d_1^2 + d_2^2}$$

### Probability density

The density $\rho(x, y, t)$ of the same system follows the Fokker–Planck equation, where $f$ is the whole drift term above:

$$\frac{\partial \rho}{\partial t} = -\nabla \cdot (f \rho) + \frac{\sigma^2}{2} \nabla^2 \rho$$

I solve this on a 120 × 220 grid, with fourth-order Runge–Kutta steps in time. The rings are thinner than one grid cell, and plain upwind differences made them a third too wide. The flux between cells now uses the Scharfetter–Gummel scheme, which is exact for a constant drift across the face. Nothing flows out through the edges of the grid, so the total stays at 1.

`checks/density.jl` compares this with 20,000 random trajectories. At $t = 4$ the solver puts 22.4% of the probability in cycle 2, and 22.3 ± 0.3% of the trajectories are there.

### Crossing times

For low noise and no rotation, Kramers' formula gives the mean time to cross the barrier as

$$\tau \approx C \exp\!\left(\frac{2 \Delta V}{\sigma^2}\right)$$

where $C$ depends on the shape of the potential. The code prints only the exponential part. With the default settings $2\Delta V/\sigma^2 \approx 0.9$, so the noise is not low and crossings are common.

`checks/crossing_time.jl` measures the mean time to get from cycle 1 to cycle 2 over 400 trajectories:

| σ | No rotation | $\omega = 1$ |
|---|-------------|--------------|
| 1.5 | 34 ± 2 | 21 ± 1 |
| 1.0 | 109 ± 5 | 120 ± 6 |
| 0.8 | 280 ± 10 | 490 ± 20 |
| 0.7 | 660 ± 30 | 1860 ± 90 |

Kramers' formula says $\ln \tau$ should rise by $2 \Delta V = 2$ for each unit of $1/\sigma^2$. Without rotation I get slopes of 1.7 to 2.1. With rotation they are 2.5 to 3.1, so the formula does not describe the default system.

## How to run it

You need Julia 1.13, plus `ffmpeg` for the videos. Install the packages once:

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
```

| Command | What it does |
|---------|--------------|
| `julia --project run.jl` | Solves one trajectory and saves the data and figure in `runs/run_NNN/` |
| `julia --project -t auto sde_push.jl` | Solves the Fokker–Planck equation and saves frames, `mass_partition.png` and `density.mp4` in `fp_runs/run_NNN/` |
| `julia --project replot.jl 3` | Redraws the figure for run 3 |
| `julia make_video.jl 2` | Rebuilds the video for density run 2 |
| `julia --project vector_field.jl` | Plots the drift as arrows |
| `julia --project -t auto checks/crossing_time.jl` | Measures the crossing times above |
| `julia --project -t auto checks/density.jl` | Compares the density with random trajectories |

Set the parameters at the top of `run.jl` and `sde_push.jl`. In `sde_push.jl`, `t_ends` sets the snapshot times. `run.jl` has `# %%` markers, so you can also run it block by block in VS Code. The repository does not include trajectory data (`.jld2`), so `replot.jl` only works on runs you have made yourself.

### Parameters

| Field | Meaning |
|-------|---------|
| `cx1, cy1, R1` | Centre and radius of cycle 1 |
| `cx2, cy2, R2` | Centre and radius of cycle 2 |
| `barrier` | Height of the potential at the saddle |
| `ω1, ω2` | Angular velocity on each cycle, anticlockwise if positive |
| `σ` | Noise amplitude |
| `tspan, u0, solver, dt` | Time range, starting point, solver and time step |

### Files

| File | Contents |
|------|----------|
| `src/potential.jl` | Potential, gradient and barrier |
| `src/system.jl` | Parameters, drift, noise and transition detection |
| `src/fokker_planck.jl` | Fokker–Planck solver |
| `src/plots.jl` | Trajectory figure |
| `src/io.jl` | Saving and loading runs |

## Runs

- Runs 1–6 use concentric circles.
- Run 7 switches to signed distances.
- Run 8 moves the circles apart.
- Runs 12 and 13 plot $d_1 - d_2$ to show which cycle the system is on.
- Run 14 uses a fixed time step. Before that the solver chose its own step, which produced long spikes away from the circles.

The saved density runs use the older upwind scheme, so their rings are too wide.
