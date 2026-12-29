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

# Fluxes between cells

bernoulli(z) = abs(z) < 1e-8 ? 1 - z / 2 : z / expm1(z)

"""
    face_weights(F, h, D, dim)

Scharfetter–Gummel weights for the faces between neighbouring cells along `dim`,
where `D` is σ²/2. The flux through a face is

    flux = out * ρ[i] - back * ρ[i+1]

This is the exact steady flux for a constant drift across the face. It stays accurate
when the drift is strong enough to make the density change a lot within one cell,
which it does on the thin rings around the cycles.
"""
function face_weights(F, h, D, dim)
    n = size(F, dim)
    v = (selectdim(F, dim, 1:n-1) .+ selectdim(F, dim, 2:n)) ./ 2
    return D / h .* bernoulli.(-v .* h ./ D), D / h .* bernoulli.(v .* h ./ D)
end

# Fokker-Planck RHS

# What leaves one cell enters its neighbour, and nothing crosses the edges of the
# grid, so the total probability stays constant.
function fp_rhs!(dρ, ρ, weights, dx, dy)
    x_out, x_back, y_out, y_back = weights
    nx, ny = size(ρ)
    Threads.@threads for j in 1:ny
        @inbounds for i in 1:nx
            right = i < nx ? x_out[i, j] * ρ[i, j] - x_back[i, j] * ρ[i+1, j] : 0.0
            left = i > 1 ? x_out[i-1, j] * ρ[i-1, j] - x_back[i-1, j] * ρ[i, j] : 0.0
            top = j < ny ? y_out[i, j] * ρ[i, j] - y_back[i, j] * ρ[i, j+1] : 0.0
            bottom = j > 1 ? y_out[i, j-1] * ρ[i, j-1] - y_back[i, j-1] * ρ[i, j] : 0.0
            dρ[i, j] = -(right - left) / dx - (top - bottom) / dy
        end
    end
end

"""
Time step at which no cell can lose more than `safety` of its contents in one step.
"""
function stable_dt(weights, dx, dy, nx, ny; safety=0.9)
    x_out, x_back, y_out, y_back = weights
    loss = zeros(nx, ny)
    loss[1:end-1, :] .+= x_out ./ dx
    loss[2:end, :] .+= x_back ./ dx
    loss[:, 1:end-1] .+= y_out ./ dy
    loss[:, 2:end] .+= y_back ./ dy
    return safety / maximum(loss)
end

function rk4_step!(ρ, weights, dx, dy, dt, k1, k2, k3, k4, ρ_tmp)
    fp_rhs!(k1, ρ, weights, dx, dy)

    @. ρ_tmp = ρ + (dt / 2) * k1
    fp_rhs!(k2, ρ_tmp, weights, dx, dy)

    @. ρ_tmp = ρ + (dt / 2) * k2
    fp_rhs!(k3, ρ_tmp, weights, dx, dy)

    @. ρ_tmp = ρ + dt * k3
    fp_rhs!(k4, ρ_tmp, weights, dx, dy)

    @. ρ += (dt / 6) * (k1 + 2k2 + 2k3 + k4)
end

"""
    solve_fp(checkpoints, g, p; on_snapshot)

Integrate the FP equation from t=0 to `maximum(checkpoints)` in a single run.
`checkpoints` must be sorted ascending.
At each checkpoint, fires `on_snapshot(xs, ys, t, ρ_copy)` before continuing.
It gets its own copy of the density, so it can keep it or use it on another thread.
"""
function solve_fp(checkpoints::AbstractVector{Float64}, g::FPGrid, p::SDEParams;
    on_snapshot=nothing)
    xs, ys, dx, dy, Fx, Fy = build_grid(g, p)
    ρ = initial_pdf(xs, ys, g)
    D = p.σ^2 / 2
    weights = (face_weights(Fx, dx, D, 1)..., face_weights(Fy, dy, D, 2)...)
    dt = stable_dt(weights, dx, dy, g.nx, g.ny)

    # Far from the cycles the density is vanishingly small, and arithmetic on
    # subnormal numbers is slow. Treat them as zero.
    Threads.@threads :static for _ in 1:Threads.nthreads()
        set_zero_subnormals(true)
    end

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
            rk4_step!(ρ, weights, dx, dy, dt_actual, k1, k2, k3, k4, ρ_tmp)
            t += dt_actual
            steps += 1
        end
        mass = sum(ρ) * dx * dy
        println("t = $target  |  steps so far: $steps  |  dt ≈ $(round(dt, sigdigits=3))  |  mass = $(round(mass, sigdigits=5))")
        on_snapshot !== nothing && on_snapshot(xs, ys, target, copy(ρ))
    end
end
