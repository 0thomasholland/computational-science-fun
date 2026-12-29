# Mean time to get from cycle 1 to cycle 2, against the noise strength.
# Kramers' formula says ln(time) should rise by 2ΔV for each unit of 1/σ².
#
#   julia --project -t auto checks/crossing_time.jl

using DualLimitCycle
using Random, Statistics

function crossing_time(p, rng; dt=5e-4)
    u, du, t = [p.cx1 + p.R1, p.cy1], zeros(2), 0.0
    while abs(hypot(u[1] - p.cx2, u[2] - p.cy2) - p.R2) > 0.1
        drift!(du, u, p, t)
        u .+= du .* dt .+ p.σ * sqrt(dt) .* randn.(rng)
        t += dt
    end
    return t
end

for ω in (0.0, 1.0)
    println("Angular velocity $ω")
    previous = nothing
    for σ in (1.5, 1.0, 0.8, 0.7)
        p = SDEParams(cy2=10.0, R1=4.0, R2=4.0, ω1=ω, ω2=ω, σ=σ)
        times = zeros(400)
        Threads.@threads for n in eachindex(times)
            times[n] = crossing_time(p, Xoshiro(n))
        end
        average = mean(times)
        print("  σ = $σ: $(round(average; sigdigits=3)) ± $(round(std(times) / 20; sigdigits=1))")
        if previous !== nothing
            slope = (log(average) - previous[1]) / (1 / σ^2 - previous[2])
            print(", slope $(round(slope; digits=2)) (Kramers: $(2 * p.barrier))")
        end
        println()
        previous = (log(average), 1 / σ^2)
    end
end
