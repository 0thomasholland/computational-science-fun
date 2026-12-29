# Computational science projects

Small computational physics and maths projects that I have written while learning. Each README explains the method and shows the results.

## Projects

### [Seismic wave modeller](seismic-wave-modeller/README.md) (Rust)

A 2D simulator of waves through rock, using finite differences on a staggered grid. The model can have layers and blocks of different rock. At their boundaries, waves reflect, bend and convert between compression (P) and shear (S) waves.

![P-waves from three sources in a 16 km × 16 km uniform medium, reflecting off the edges](seismic-wave-modeller/output/1.gif)

### [Two limit cycles with noise](sde-attractor/README.md) (Julia)

A system that circles one of two loops, until random noise pushes it onto the other. I solve it in two ways: one random trajectory at a time, and with the Fokker–Planck equation for the whole probability density.

<img src="sde-attractor/density.gif" width="360" alt="Probability density starting inside the lower cycle, circulating around it and leaking into the upper one">

### [Sill cooling](sill-cooler/README.md) (Python)

Heat conduction through 1 km of rock above a cooling sill, from a past exam paper. The hottest rock does not stay next to the sill: after 10,000 years it is about 280 m above it.

![Temperature against time and height above the sill](sill-cooler/output_smol.png)

### [Sandpile model](critical_cell/README.md) (Fortran)

The Bak–Tang–Wiesenfeld sandpile, in which adding single grains sets off avalanches. There are 2D, 3D and multithreaded versions.

### [N-body gravity](nBodySolver/README.md) (Julia)

A small library for point masses under Newtonian gravity, with a leapfrog integrator. It has tests, but no example simulation yet.

## Running the projects

Each README has its own instructions. With [Nix](https://nixos.org), `nix develop` in this folder gives a shell with Rust, Julia, gfortran, uv, make, ffmpeg and Git LFS.

[Git LFS](https://git-lfs.com) stores the images and videos. Without Git LFS, a clone has small text files in their place.
