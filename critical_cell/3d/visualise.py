#!/usr/bin/env python3
# /// script
# requires-python = ">=3.14"
# dependencies = [
#     "matplotlib",
#     "numpy",
# ]
# ///
"""
3D Visualization of Critical Cellular Automaton
Reads output from the Fortran simulation and creates an animated MP4 video
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation


def parse_output_file(filename, grid_size=(20, 20, 20), max_frames=1500):
    """Rebuild the grid from its starting state and the changes after it.

    Returns at most max_frames evenly spaced states, with the grain number of each.
    """
    with open(filename) as f:
        num_states = sum(line.startswith("#") for line in f)
    stride = max(1, -(-num_states // max_frames))

    grid = np.zeros(grid_size, dtype=np.int32)
    states, grains = [], []
    grain, index = 0, -1

    def keep():
        if index >= 0 and index % stride == 0:
            states.append(grid.copy())
            grains.append(grain)

    with open(filename) as f:
        for line in f:
            if line.startswith("#"):
                keep()
                index += 1
                grain = 0 if line.startswith("#INIT") else int(line[2:])
            else:
                *cell, value = map(int, line.split(","))
                grid[tuple(n - 1 for n in cell)] = value
    keep()

    return states, grains


def create_visualization(
    grid_states, grains, output_file="animation.mp4", fps=30, grid_size=(20, 20, 20)
):
    nx, ny, nz = grid_size
    fig = plt.figure(figsize=(10, 10))
    ax = fig.add_subplot(111, projection="3d")

    vmax = max(int(g.max()) for g in grid_states)

    def update(frame):
        ax.clear()

        grid = grid_states[frame]
        i_coords, j_coords, k_coords = np.where(grid > 0)

        if len(i_coords) > 0:
            values = grid[i_coords, j_coords, k_coords]
            normalized = np.log1p(values) / np.log1p(vmax)
            normalized = normalized**2
            sizes = 50 + normalized * 400
            colors_rgb = plt.cm.hot(normalized)
            colors_rgba = colors_rgb.copy()
            colors_rgba[:, 3] = normalized

            scatter = ax.scatter(
                i_coords,
                j_coords,
                k_coords,
                c=colors_rgba,
                s=sizes,
                edgecolors="none",
            )

        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.set_zlabel("Z")
        ax.set_xlim(0, nx)
        ax.set_ylim(0, ny)
        ax.set_zlim(0, nz)

        rotation_angle = (frame / len(grid_states)) * 360
        ax.view_init(elev=20, azim=rotation_angle)

        total_grains = np.sum(grid)
        ax.set_title(
            f"Grains added: {grains[frame]} | On the grid: {total_grains}",
            fontsize=12,
            fontweight="bold",
        )

        return (ax,)

    print(f"Creating animation with {len(grid_states)} frames...")
    anim = FuncAnimation(
        fig,
        update,
        frames=len(grid_states),
        interval=1000 // fps,
        blit=False,
        repeat=True,
    )

    print(f"Saving animation to '{output_file}'...")
    try:
        from matplotlib.animation import FFMpegWriter

        writer = FFMpegWriter(fps=fps, bitrate=1800)
        anim.save(output_file, writer=writer, dpi=100)
        print(f"Animation saved to '{output_file}'")
    except Exception as e:
        print(f"Error saving animation: {e}")
        print("Make sure you have ffmpeg installed:")
        print("  macOS: brew install ffmpeg")
        print("  Ubuntu: sudo apt-get install ffmpeg")
        sys.exit(1)

    plt.close(fig)


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Visualize critical cellular automaton simulation as 3D rotating video"
    )
    parser.add_argument(
        "--input",
        "-i",
        default="output.csv",
        help="Input CSV file from Fortran simulation (default: output.csv)",
    )
    parser.add_argument(
        "--output",
        "-o",
        default="animation.mp4",
        help="Output MP4 file (default: animation.mp4)",
    )
    parser.add_argument(
        "--fps", type=int, default=30, help="Frames per second (default: 30)"
    )
    parser.add_argument(
        "--grid-size",
        type=int,
        nargs=3,
        default=[20, 20, 20],
        metavar=("NX", "NY", "NZ"),
        help="Grid dimensions (default: 20 20 20)",
    )
    parser.add_argument(
        "--max-frames", type=int, default=600, help="Most frames to draw (default: 600)"
    )

    args = parser.parse_args()
    grid_size = tuple(args.grid_size)

    if not Path(args.input).exists():
        print(f"Error: Input file '{args.input}' not found.")
        sys.exit(1)

    print(f"Reading simulation data from '{args.input}'...")
    grid_states, grains = parse_output_file(args.input, grid_size, args.max_frames)

    if not grid_states:
        print("Error: No valid data found in input file.")
        sys.exit(1)

    print(f"Using {len(grid_states)} frames")
    print(f"Grid size: {grid_size[0]} x {grid_size[1]} x {grid_size[2]}")

    create_visualization(
        grid_states, grains, output_file=args.output, fps=args.fps, grid_size=grid_size
    )


if __name__ == "__main__":
    main()
