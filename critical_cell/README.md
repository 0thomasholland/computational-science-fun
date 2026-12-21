# Sandpile model

A Fortran version of the [Bak–Tang–Wiesenfeld sandpile](https://en.wikipedia.org/wiki/Abelian_sandpile_model). Grains are dropped one at a time onto a grid. A cell that gets too full topples onto its neighbours, which can topple in turn and start an avalanche.

The model is known for self-organised criticality: left to run, it settles into a state where avalanches come in all sizes, following a power law. This code does not measure avalanche sizes yet.

| Folder | Grid | Topples at | Default run |
|--------|------|------------|-------------|
| `2d/` | 40 × 40 | 4 grains | 1000 grains |
| `3d/` | 20 × 20 × 20 | 6 grains | 1000 grains |
| `multithreading/` | 2000 × 2000, OpenMP | 4 grains | 10,000 grains |

## Rules

1. Every cell starts with a small random number of grains (0–2 in 2D, 0–4 in 3D).
2. One grain is added to a random cell.
3. Every cell at or above the threshold loses that many grains and gives one to each neighbour. Grains pushed over the edge are lost.
4. Step 3 repeats until no cell is over the threshold, then the next grain is added.

All the cells that are over the threshold topple together. The changes are collected in a separate array and added at the end of each sweep, which also lets the OpenMP version share the work between threads.

## Running

You need `gfortran` and `make`, plus [uv](https://docs.astral.sh/uv/) and `ffmpeg` for the videos. In `2d/`, one command does everything and writes `animation.mp4`:

```bash
make pipeline
```

In `3d/` there is no video step in the Makefile yet, so run it separately:

```bash
make run
uv run visualise.py --input output.csv --output animation.mp4 --fps 15 --grid-size 20 20 20
```

In `multithreading/`, set the number of threads, which is 1 by default:

```bash
make run THREADS=8
```

Grid size and number of grains are set at the top of each `main.f90`. `output.csv` holds the starting grid followed by only the cells that changed at each step.

## Does OpenMP help?

Only a little. These are times for 200 grains on the 2000 × 2000 grid, during which nothing toppled, so they mostly measure scanning the grid:

| Version | Time |
|---------|------|
| `2d/` code, serial | 4.3 s |
| OpenMP, 1 thread | 6.8 s |
| OpenMP, 2 threads | 4.8 s |
| OpenMP, 4 threads | 3.8 s |
| OpenMP, 8 threads | 3.4 s |

On a 64 × 64 grid with avalanches, adding threads made it slower. With a fixed random seed, the OpenMP and serial versions gave identical output.

The loops also run over `i` on the outside and `j` on the inside, which is the slow order for Fortran arrays. Swapping them brought the serial time down to about 3.2 s and the 8-thread time to 2.2 s. That change is not in the code yet.

## Known problems

- The default runs stop too early to reach the critical state. The 2D grid needs about 1800 grains and the 3D grid about 9800. The 10,000 grains in the OpenMP version barely change a grid of 4 million cells.
- The OpenMP visualiser keeps every frame in memory, which is far too much for the default grid.
- `make pipeline` in `3d/` and `multithreading/` finishes without making a video or giving an error.
- Avalanches are labelled one iteration late in `output.csv`, and the videos show the frame number as the iteration.
- The x and y labels are swapped in the 2D video.
- `check_critical` in the OpenMP version has a data race on `found_flag`. It has not caused a wrong result in the runs compared so far.

## Next

- [ ] Record avalanche sizes and plot their distribution
- [ ] Swap the loop order
- [ ] Set the grid size and number of grains from the command line
