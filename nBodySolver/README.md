# N-Body Gravity

A small Julia library that moves point masses under each other's gravity in 3D. The solver works; there is no example simulation or plotting yet.

## Method

- `compute_forces` adds up the Newtonian attraction between every pair of bodies, in SI units.
- `step!` advances the system with a kick-drift-kick leapfrog, which is second order. On a circular two-body orbit, halving the time step cuts the position error after one period by about four times.
- `total_energy` returns kinetic plus potential energy, to check how well a run conserves it.

Forces are not softened, so bodies that pass very close to each other need a very small time step.

## Example

Two bodies of 10³⁰ kg on a circular orbit:

```julia
using nBodySolver, StaticArrays

m, r = 1e30, 1.5e11                            # kg, m
v = sqrt(nBodySolver.G * m / 2r)               # circular orbit speed

bodies = State(
    [SVector(-r/2, 0.0, 0.0), SVector(r/2, 0.0, 0.0)],
    [SVector(0.0, -v, 0.0), SVector(0.0, v, 0.0)],
    [m, m],
)
sim = SimState(bodies, 0.0)

for _ in 1:10_000
    step!(sim, 1e4)                            # seconds
end
```

Start Julia with `julia --project` and run `] instantiate` the first time.

## Tests

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

One of the three tests fails. It drops two bodies from rest and checks that energy is conserved, but they collide after about 5.6 × 10⁶ s and the test runs on to 10⁹ s. The circular orbit tests pass.

## Next

- [ ] Stop the free-fall test before the collision
- [ ] Add an example with a plot of the orbits and the energy
