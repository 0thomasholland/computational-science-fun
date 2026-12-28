# sde_push.jl: Fokker-Planck PDE solver (forward push of probability density).
# Uses the same SDEParams and potential as run.jl.

using Pkg;
Pkg.activate(@__DIR__);
using DualLimitCycle
using CairoMakie
using FFMPEG_jll


# Snapshot times
t_ends = collect(0.0:0.1:12.0)


# Parameters (mirror run.jl)

p = SDEParams(
    cx1=0.0, cy1=0.0, R1=4.0,   # cycle 1
    cx2=0.0, cy2=10.0, R2=4.0,   # cycle 2
    barrier=1.0,
    ω1=1.0,
    ω2=1.0,
    σ=1.5,
    tspan=(0.0, 200.0),
    u0=[1.0, 0.0],
    solver=:SOSRA,
    dt=1e-5,
)



# Grid

g = FPGrid()

# Plot

function plot_fp(xs, ys, ρ, g::FPGrid, p::SDEParams, t::Float64)
    fig = Figure(size=(650, 900))
    ax = Axis(fig[1, 1],
        xlabel="x",
        ylabel="y",
        title="Fokker-Planck density  t = $t",
        aspect=DataAspect(),
    )

    hm = heatmap!(ax, xs, ys, ρ,
        colormap=:inferno,
        interpolate=true,
    )
    Colorbar(fig[1, 2], hm, label="p(x, y, t)")

    θ = range(0, 2π, length=300)
    lines!(ax, p.cx1 .+ p.R1 .* cos.(θ), p.cy1 .+ p.R1 .* sin.(θ),
        color=:white, linewidth=1.5, linestyle=:dash, label="cycle 1")
    lines!(ax, p.cx2 .+ p.R2 .* cos.(θ), p.cy2 .+ p.R2 .* sin.(θ),
        color=:cyan, linewidth=1.5, linestyle=:dash, label="cycle 2")

    scatter!(ax, [p.cx1, p.cx2], [p.cy1, p.cy2],
        color=:white, marker=:cross, markersize=14, label="centres")

    axislegend(ax, position=:lt, framecolor=:grey)
    return fig
end

# I/O helpers

snapshot_name(t::Float64) = string(t)

"""
Create the next fp_runs/run_NNN directory under base_dir and return its path.
Uses the same numbering scheme as run.jl (run_001, run_002, …).
"""
function fp_run_dir(base_dir::AbstractString)
    n = next_run_number(base_dir)
    dir = run_dir(base_dir, n)
    return dir
end

# Video

function make_video(run_dir::AbstractString; fps::Int=10)
    pngs = filter(readdir(run_dir, join=true)) do f
        endswith(f, ".png") && tryparse(Float64, splitext(basename(f))[1]) !== nothing
    end
    isempty(pngs) && error("No PNGs found in $run_dir")
    sort!(pngs, by=f -> parse(Float64, splitext(basename(f))[1]))

    list_path = joinpath(run_dir, "frames.txt")
    open(list_path, "w") do io
        for p in pngs
            println(io, "file '$(abspath(p))'")
            println(io, "duration $(1/fps)")
        end
    end

    out_path = joinpath(run_dir, "density.mp4")
    run(`$(FFMPEG_jll.ffmpeg()) -y -f concat -safe 0 -i $list_path
        -vf "scale=trunc(iw/2)*2:trunc(ih/2)*2"
        -c:v libx264 -pix_fmt yuv420p $out_path`)
    rm(list_path)
    println("Video saved → ", out_path)
    return out_path
end

# Mass partition plot

function plot_mass_partition(ts, m1, m2, run_dir::AbstractString, p::SDEParams)
    y_divide = (p.cy1 + p.cy2) / 2
    fig = Figure(size=(700, 400))
    ax = Axis(fig[1, 1],
        xlabel="t",
        ylabel="mass fraction",
        title="Basin mass partitioning  (divide: y = $y_divide)",
    )
    lines!(ax, ts, m1, color=:dodgerblue, linewidth=2, label="cycle 1 (y < $y_divide)")
    lines!(ax, ts, m2, color=:crimson, linewidth=2, label="cycle 2 (y ≥ $y_divide)")
    axislegend(ax, position=:rt, framecolor=:grey)
    path = joinpath(run_dir, "mass_partition.png")
    save(path, fig)
    println("Mass partition plot saved → ", path)
end

# Run

BASE_DIR = joinpath(@__DIR__, "fp_runs")
run_directory = fp_run_dir(BASE_DIR)
println("Saving snapshots to: ", run_directory)

plot_tasks = Task[]
mass_times = Float64[]
mass1_arr = Float64[]   # mass in cycle-1 basin (y < divide)
mass2_arr = Float64[]   # mass in cycle-2 basin (y ≥ divide)

solve_fp(sort(t_ends), g, p;
    on_snapshot=(xs, ys, t, ρ) -> begin
        # Mass partition (compute on calling thread before spawning plot)
        y_divide = (p.cy1 + p.cy2) / 2
        dx = step(xs)
        dy = step(ys)
        m1 = sum(ρ[i, j] for i in 1:length(xs), j in 1:length(ys) if ys[j] < y_divide) * dx * dy
        m2 = sum(ρ[i, j] for i in 1:length(xs), j in 1:length(ys) if ys[j] >= y_divide) * dx * dy
        push!(mass_times, t)
        push!(mass1_arr, m1)
        push!(mass2_arr, m2)

        push!(plot_tasks,
            Threads.@spawn begin
                fig = plot_fp(xs, ys, ρ, g, p, t)
                path = joinpath(run_directory, snapshot_name(t) * ".png")
                save(path, fig)
                println("  saved → ", path)
            end
        )
    end
)

# Block until all in-flight plot tasks have written their files
foreach(wait, plot_tasks)

plot_mass_partition(mass_times, mass1_arr, mass2_arr, run_directory, p)

make_video(run_directory; fps=10)
