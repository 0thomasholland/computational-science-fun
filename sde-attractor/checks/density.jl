# Compare the Fokker–Planck solver with 20,000 random trajectories.
#
#   julia --project -t auto checks/density.jl

using DualLimitCycle
using Random, Statistics

p = SDEParams(cy2=10.0, R1=4.0, R2=4.0, σ=1.5)
g = FPGrid()
times = [1.0, 4.0]
in_ring(x, y) = abs(x) < 0.6 && y < -2   # bottom of cycle 1

function trajectories(p, g, times; n=20_000, dt=5e-4)
    x, y = zeros(n, length(times)), zeros(n, length(times))
    Threads.@threads for i in 1:n
        rng = Xoshiro(i)
        u, du = [g.μx + g.σ0x * randn(rng), g.μy + g.σ0y * randn(rng)], zeros(2)
        step = 0
        for (k, t) in enumerate(times)
            while step < round(Int, t / dt)
                drift!(du, u, p, 0.0)
                u .+= du .* dt .+ p.σ * sqrt(dt) .* randn.(rng)
                step += 1
            end
            x[i, k], y[i, k] = u
        end
    end
    return x, y
end

x, y = trajectories(p, g, times)
divide = (p.cy1 + p.cy2) / 2

solve_fp(times, g, p; on_snapshot=(xs, ys, t, ρ) -> begin
    k = findfirst(==(t), times)
    paths = mean(y[:, k] .>= divide)
    grid = sum(ρ[:, ys .>= divide]) / sum(ρ)
    error = sqrt(paths * (1 - paths) / size(y, 1))
    println("  in cycle 2: density $(round(100grid; digits=1))%, ",
            "trajectories $(round(100paths; digits=1)) ± $(round(100error; digits=1))%")

    width(points, weights) = sqrt(sum(weights .* (points .- p.R1) .^ 2) / sum(weights))
    cells = [(hypot(a, b), ρ[i, j]) for (i, a) in enumerate(xs), (j, b) in enumerate(ys) if in_ring(a, b)]
    ring = [hypot(x[i, k], y[i, k]) for i in axes(x, 1) if in_ring(x[i, k], y[i, k])]
    println("  ring width: density $(round(width(first.(cells), last.(cells)); digits=3)), ",
            "trajectories $(round(width(ring, ones(length(ring))); digits=3)) ± $(round(0.075 / sqrt(2length(ring)); digits=3))")
end)
