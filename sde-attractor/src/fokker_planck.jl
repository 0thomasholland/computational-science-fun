# fokker_planck.jl: probability density of the same system, solved on a grid.

Base.@kwdef struct FPGrid
    xmin::Float64 = -6.0
    xmax::Float64 = 6.0
    ymin::Float64 = -6.0
    ymax::Float64 = 16.0
    nx::Int = 120
    ny::Int = 220
    # Initial condition: Gaussian centred at (μx, μy)
    μx::Float64 = 1.0
    μy::Float64 = 0.0
    σ0x::Float64 = 0.5
    σ0y::Float64 = 0.5
end

# Drift evaluated on a 2D grid

function build_grid(g::FPGrid, p::SDEParams)
    xs = range(g.xmin, g.xmax, length=g.nx)
    ys = range(g.ymin, g.ymax, length=g.ny)
    dx = step(xs)
    dy = step(ys)

    Fx = zeros(g.nx, g.ny)
    Fy = zeros(g.nx, g.ny)

    Threads.@threads for j in 1:g.ny
        du = zeros(2)
        u = zeros(2)   # thread-local buffers
        for i in 1:g.nx
            u[1] = xs[i]
            u[2] = ys[j]
            drift!(du, u, p, 0.0)
            Fx[i, j] = du[1]
            Fy[i, j] = du[2]
        end
    end

    return xs, ys, dx, dy, Fx, Fy
end

# Initial PDF

function initial_pdf(xs, ys, g::FPGrid)
    ρ = zeros(g.nx, g.ny)
    dx = step(xs)
    dy = step(ys)
    for j in 1:g.ny, i in 1:g.nx
        ρ[i, j] = exp(
            -0.5 * ((xs[i] - g.μx) / g.σ0x)^2
            -
            0.5 * ((ys[j] - g.μy) / g.σ0y)^2
        )
    end
    ρ ./= (sum(ρ) * dx * dy)
    return ρ
end

# Fokker-Planck RHS

function fp_rhs!(dρ, ρ, Fx, Fy, dx, dy, σ²_half, nx, ny)
    dρ .= 0.0
    inv_dx = 1.0 / dx
    inv_dy = 1.0 / dy
    inv_dx2 = inv_dx^2
    inv_dy2 = inv_dy^2
    # Conservative upwind: discretise -∂(Fx·ρ)/∂x - ∂(Fy·ρ)/∂y via donor-cell fluxes.
    # Internal fluxes cancel between neighbours → mass exactly conserved in the interior.
    Threads.@threads for j in 2:ny-1
        @inbounds for i in 2:nx-1
            flux_xR = Fx[i, j] >= 0.0 ? Fx[i, j] * ρ[i, j] : Fx[i+1, j] * ρ[i+1, j]
            flux_xL = Fx[i-1, j] >= 0.0 ? Fx[i-1, j] * ρ[i-1, j] : Fx[i, j] * ρ[i, j]
            flux_yT = Fy[i, j] >= 0.0 ? Fy[i, j] * ρ[i, j] : Fy[i, j+1] * ρ[i, j+1]
            flux_yB = Fy[i, j-1] >= 0.0 ? Fy[i, j-1] * ρ[i, j-1] : Fy[i, j] * ρ[i, j]

            diff = σ²_half * (
                (ρ[i+1, j] - 2ρ[i, j] + ρ[i-1, j]) * inv_dx2 +
                (ρ[i, j+1] - 2ρ[i, j] + ρ[i, j-1]) * inv_dy2
            )

            dρ[i, j] = -(flux_xR - flux_xL) * inv_dx - (flux_yT - flux_yB) * inv_dy + diff
        end
    end
end

function cfl_dt(Fx, Fy, dx, dy, σ; safety=0.4)
    max_fx = maximum(abs.(Fx))
    max_fy = maximum(abs.(Fy))
    dt_adv = safety / (max_fx / dx + max_fy / dy)
    dt_diff = safety * min(dx, dy)^2 / σ^2
    return min(dt_adv, dt_diff)
end

function rk4_step!(ρ, Fx, Fy, dx, dy, σ²_half, nx, ny, dt, k1, k2, k3, k4, ρ_tmp)
    fp_rhs!(k1, ρ, Fx, Fy, dx, dy, σ²_half, nx, ny)

    @. ρ_tmp = ρ + (dt / 2) * k1
    fp_rhs!(k2, ρ_tmp, Fx, Fy, dx, dy, σ²_half, nx, ny)

    @. ρ_tmp = ρ + (dt / 2) * k2
    fp_rhs!(k3, ρ_tmp, Fx, Fy, dx, dy, σ²_half, nx, ny)

    @. ρ_tmp = ρ + dt * k3
    fp_rhs!(k4, ρ_tmp, Fx, Fy, dx, dy, σ²_half, nx, ny)

    @. ρ += (dt / 6) * (k1 + 2k2 + 2k3 + k4)
end

"""
    solve_fp(checkpoints, g, p; on_snapshot)

Integrate the FP equation from t=0 to `maximum(checkpoints)` in a single run.
`checkpoints` must be sorted ascending.
At each checkpoint, fires `on_snapshot(xs, ys, t, ρ_copy)` before continuing —
the copy is independent so on_snapshot can be dispatched asynchronously.
"""
function solve_fp(checkpoints::AbstractVector{Float64}, g::FPGrid, p::SDEParams;
    on_snapshot=nothing)
    xs, ys, dx, dy, Fx, Fy = build_grid(g, p)
    ρ = initial_pdf(xs, ys, g)
    σ²_half = p.σ^2 / 2
    dt = cfl_dt(Fx, Fy, dx, dy, p.σ)

    k1 = similar(ρ)
    k2 = similar(ρ)
    k3 = similar(ρ)
    k4 = similar(ρ)
    ρ_tmp = similar(ρ)

    t = 0.0
    steps = 0

    for target in checkpoints
        while t < target
            dt_actual = min(dt, target - t)
            rk4_step!(ρ, Fx, Fy, dx, dy, σ²_half, g.nx, g.ny, dt_actual, k1, k2, k3, k4, ρ_tmp)
            t += dt_actual
            steps += 1
        end
        mass = sum(ρ) * dx * dy
        println("t = $target  |  steps so far: $steps  |  dt ≈ $(round(dt, sigdigits=3))  |  mass = $(round(mass, sigdigits=5))")
        on_snapshot !== nothing && on_snapshot(xs, ys, target, copy(ρ))
    end
end
