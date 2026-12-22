# Position error after one circular orbit, for decreasing time steps.
# A second order integrator should improve by about 4 times per halving.
# Run from nBodySolver/ with: julia --project checks/orbit_accuracy.jl

using nBodySolver, StaticArrays, LinearAlgebra

function orbit_error(nsteps)
    G, m, r = nBodySolver.G, 1e30, 1.5e11
    v = sqrt(G * m / 2r)
    bodies = State(
        [SVector(-r/2, 0.0, 0.0), SVector(r/2, 0.0, 0.0)],
        [SVector(0.0, -v, 0.0), SVector(0.0, v, 0.0)],
        [m, m],
    )
    sim = SimState(bodies, 0.0)
    period = 2π * sqrt(r^3 / (2 * G * m))
    for _ in 1:nsteps
        step!(sim, period / nsteps)
    end
    return norm(sim.bodies.positions[2] - bodies.positions[2]) / r
end

errors = [(n, orbit_error(n)) for n in (500, 1000, 2000, 4000)]
for (i, (n, e)) in enumerate(errors)
    ratio = i == 1 ? "" : "  improved $(round(errors[i-1][2] / e; digits=2)) times"
    println("$n steps: position error / separation = $(round(e; sigdigits=3))$ratio")
end
