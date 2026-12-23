#!/usr/bin/env python3
# /// script
# requires-python = ">=3.14"
# dependencies = [
#     "matplotlib",
#     "numpy",
# ]
# ///
"""
2D Visualization of Critical Cellular Automaton
"""

import subprocess
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.use("Agg")


def parse_output_file(filename, grid_size=(40, 40), max_frames=1500):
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
    grid_states, grains, output_file="animation.mp4", fps=30
):
    """Pipe frames straight to ffmpeg, which is faster than FuncAnimation."""
    dpi = 100
    fig_w, fig_h = 8, 8
    px_w, px_h = int(fig_w * dpi), int(fig_h * dpi)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    max_value = np.max(grid_states)

    im = ax.imshow(
        grid_states[0].T,
        cmap="Greys",
        vmin=0,
        vmax=max_value,
        origin="lower",
        interpolation="nearest",
    )
    plt.colorbar(im, ax=ax, label="Grain Count")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    title = ax.set_title("", fontsize=12, fontweight="bold")

    # Draw static elements once so they're in the buffer
    fig.canvas.draw()

    ffmpeg_cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo",
        "-vcodec", "rawvideo",
        "-s", f"{px_w}x{px_h}",
        "-pix_fmt", "rgba",
        "-r", str(fps),
        "-i", "pipe:0",
        "-vcodec", "libx264",
        "-preset", "ultrafast",
        "-pix_fmt", "yuv420p",
        "-b:v", "2000k",
        output_file,
    ]

    print(f"Creating animation with {len(grid_states)} frames...")
    print(f"Saving animation to '{output_file}'...")

    try:
        proc = subprocess.Popen(
            ffmpeg_cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
    except FileNotFoundError:
        print("Error: ffmpeg not found. Install with: brew install ffmpeg")
        sys.exit(1)

    try:
        for frame in range(len(grid_states)):
            im.set_array(grid_states[frame].T)
            title.set_text(
                f"Grains added: {grains[frame]} | On the grid: {grid_states[frame].sum()}"
            )
            fig.canvas.draw()
            proc.stdin.write(fig.canvas.buffer_rgba().tobytes())

            if (frame + 1) % 500 == 0:
                print(f"  {frame + 1}/{len(grid_states)} frames written")

        proc.stdin.close()
        proc.wait()
    except BrokenPipeError:
        print("Error: ffmpeg pipe broke unexpectedly")
        proc.kill()
        sys.exit(1)

    plt.close(fig)
    print(f"Animation saved to '{output_file}'")


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Visualize 2D critical cellular automaton"
    )
    parser.add_argument("--input", "-i", default="output.csv")
    parser.add_argument("--output", "-o", default="animation.mp4")
    parser.add_argument("--fps", type=int, default=30)
    parser.add_argument(
        "--grid-size", type=int, nargs=2, default=[40, 40], metavar=("NX", "NY")
    )
    parser.add_argument("--max-frames", type=int, default=1500)

    args = parser.parse_args()
    grid_size = tuple(args.grid_size)

    if not Path(args.input).exists():
        print(f"Error: Input file '{args.input}' not found.")
        sys.exit(1)

    print(f"Reading simulation data from '{args.input}'...")
    grid_states, grains = parse_output_file(args.input, grid_size, args.max_frames)

    if len(grid_states) == 0:
        print("Error: No valid data found in input file.")
        sys.exit(1)

    print(f"Using {len(grid_states)} frames")
    print(f"Grid size: {grid_size[0]} x {grid_size[1]}")

    create_visualization(
        grid_states, grains, output_file=args.output, fps=args.fps
    )


if __name__ == "__main__":
    main()
