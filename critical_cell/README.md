# Sandpile model

A Fortran version of the [Bak–Tang–Wiesenfeld sandpile](https://en.wikipedia.org/wiki/Abelian_sandpile_model). The program drops grains one at a time onto a grid. A cell that gets too full topples onto its neighbours. They can topple in turn and start an avalanche.

The model is known for self-organised criticality. After enough grains, it settles into a state where avalanches come in all sizes and follow a power law.

![Avalanche sizes from 50,000 grains on a 40 × 40 grid](avalanches.png)

Avalanche sizes from 50,000 grains on a 40 × 40 grid. The straight part has a slope of about −1.06. It ends when avalanches become large enough to reach the edges of the grid.

| Folder | Grid | Topples at | Default run |
|--------|------|------------|-------------|
| `2d/` | 40 × 40 | 4 grains | 4000 grains |
| `3d/` | 20 × 20 × 20 | 6 grains | 15,000 grains |
| `multithreading/` | 64 × 64, OpenMP | 4 grains | 10,000 grains |

## Rules

1. Every cell starts with a small random number of grains (0–2 in 2D, 0–4 in 3D).
2. The program adds one grain to a random cell.
3. Every cell at or above the threshold loses that many grains and gives one to each neighbour. Grains that go over the edge are lost.
4. Step 3 repeats until every cell is below the threshold, then the program adds the next grain.

All the cells at or above the threshold topple together. The program collects the changes in a separate array and adds them at the end of each sweep. This also lets the OpenMP version share the work between threads.

## How to run it

You need `gfortran` and `make`, plus [uv](https://docs.astral.sh/uv/) and `ffmpeg` for the videos. To build the program, run it and write `animation.mp4`, use this command in any of the three folders:

```bash
make pipeline
```

In `multithreading/`, `THREADS` sets the number of threads, which is 1 by default:

```bash
make run THREADS=8
```

All three take an optional grid size, number of grains and random seed, for example `make run ARGS="40 50000 1"`. To make a video of a different size, also set `VIS_GRID_SIZE`. `output.csv` holds the starting grid followed by only the cells that changed at each step.

## When does it become critical?

The number of grains on the grid rises until losses at the edges balance the grains added. The 40 × 40 grid settles at about 2.09 grains per cell after about 1800 grains. The 20 × 20 × 20 grid settles at about 3.07 after about 9400.

## Does OpenMP help?

Only on large grids, and not by much:

| Version | 2000 × 2000, 200 grains | 64 × 64, 3000 grains |
|---------|-------------------------|----------------------|
| `2d/`, serial | 3.1 s | 0.06 s |
| 1 thread | 4.4 s | 0.10 s |
| 2 threads | 3.2 s | 0.29 s |
| 4 threads | 2.5 s | 0.41 s |
| 8 threads | 2.3 s | 0.86 s |

Few cells topple in the large run, so most of its time goes on scanning the grid. On the small grid, starting and stopping the threads costs more than the work they share. The serial and OpenMP versions give identical output for the same seed.

My first loops ran along the rows, which is the slow direction for Fortran arrays. Swapping them took the serial time on the large grid from 4.3 s to 3.1 s.

## Checks

```bash
make -C 2d run ARGS="40 50000 1"
uv run checks/avalanches.py 2d/output.csv --plot avalanches.png   # avalanche sizes and density
bash checks/timing.sh                                             # OpenMP timings
```
