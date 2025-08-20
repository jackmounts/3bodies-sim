using LinearAlgebra
using GLMakie
using CairoMakie
using Dates
using Random

function accelerations(rs, m, eps2)
    a = [zeros(2) for _ in 1:3]
    for i in 1:3, j in 1:3
        i == j && continue
        r = rs[j] .- rs[i]
        r2 = r[1]^2 + r[2]^2 + eps2
        invr3 = inv(r2 * sqrt(r2))
        a[i] .+= (6.67430e-11 * m[j]) .* r .* invr3
        d = sqrt(max(r2 - eps2, 0.0))
        if d > 0 && d < r_collide
            a[i] .+= k_rep * (r_collide - d) .* (r ./ d)
        end
    end
    a
end

function velocity_verlet_step!(rs, vs, m, dt, eps2)
    a0 = accelerations(rs, m, eps2)
    for i in 1:3
        rs[i] .+= vs[i] .* dt .+ 0.5 .* a0[i] .* dt^2
    end
    a1 = accelerations(rs, m, eps2)
    for i in 1:3
        vs[i] .+= 0.5 .* (a0[i] .+ a1[i]) .* dt
    end
end

m = [5.0e24, 6.0e24, 4.8e24]
a = 1.0e7

r_collide = 0.10a
k_rep = 5e-4

Random.seed!()

R_inner = (0.6 + 0.2*rand()) * a
R_outer = (1.1 + 0.3*rand()) * a
if R_inner >= R_outer
    tmp = R_inner; R_inner = 0.8*a; R_outer = 1.3*a
end

function sample_annulus_point(Rin::Float64, Rout::Float64)
    r = sqrt(rand()*(Rout^2 - Rin^2) + Rin^2)
    θ = 2π*rand()
    [r*cos(θ), r*sin(θ)]
end

function sample_positions_in_ring(n::Int, Rin::Float64, Rout::Float64; min_sep::Float64)
    pts = Vector{Vector{Float64}}()
    tries = 0
    while length(pts) < n && tries < 50_000
        p = sample_annulus_point(Rin, Rout)
        ok = all(hypot(p[1]-q[1], p[2]-q[2]) >= min_sep for q in pts)
        ok && push!(pts, p)
        tries += 1
    end
    length(pts) == n || error("failed to place bodies in ring; relax min_sep or widen ring")
    pts
end

min_sep = 0.25a
ps = sample_positions_in_ring(3, R_inner, R_outer; min_sep=min_sep)
rs = [ps[1], ps[2], ps[3]]

Mtot = sum(m)
ϵr = 1e-9*a

function rotate2(v::AbstractVector{<:Real}, ang::Float64)
    c = cos(ang); s = sin(ang)
    [c*v[1] - s*v[2], s*v[1] + c*v[2]]
end

vs = Vector{Vector{Float64}}(undef, 3)
base_k = 0.70
delta_k = 0.05 + 0.05*rand()
deltas = shuffle([-delta_k, 0.0, +delta_k])
for i in 1:3
    r = rs[i]
    rc = max(ϵr, hypot(r[1], r[2]))
    θ = atan(r[2], r[1])
    θop = θ + π
    target = R_outer .* [cos(θop), sin(θop)]
    d = target .- r
    nd = hypot(d[1], d[2])
    d̂ = nd > 0 ? [d[1]/nd, d[2]/nd] : [-r[1]/rc, -r[2]/rc]
    mag = 0.25 + rand() * (0.35 - 0.25)
    δ = (rand(Bool) ? 1.0 : -1.0) * mag  # ±[0.25, 0.35] rad; avoids near-center heading
    d̂ = rotate2(d̂, δ)
    vcirc = sqrt(6.67430e-11 * Mtot / rc)
    k = base_k * (1 + deltas[i])
    vs[i] = (k*vcirc) .* d̂
end

P = zeros(2)
for i in 1:3
    P .+= m[i] .* vs[i]
end
v_shift = P ./ Mtot
for i in 1:3
    vs[i] .-= v_shift
end

COM = (m[1].*rs[1] .+ m[2].*rs[2] .+ m[3].*rs[3]) ./ Mtot
for i in 1:3
    rs[i] .-= COM
end

eps2 = (0.002a)^2

GLMakie.activate!()
f = Figure(size = (900, 900))
ax = Axis(f[1, 1], xlabel = "x (m)", ylabel = "y (m)", aspect = DataAspect())
limits!(ax, (-2a, 2a), (-2a, 2a))

pos_obs = [Observable((rs[i][1], rs[i][2])) for i in 1:3]
trail_obs = [Observable([(rs[i][1], rs[i][2])]) for i in 1:3]
trail_max = 3000 

lines!(ax, trail_obs[1], color = (:red, 0.7), linewidth = 2)
lines!(ax, trail_obs[2], color = (:green, 0.7), linewidth = 2)
lines!(ax, trail_obs[3], color = (:dodgerblue, 0.7), linewidth = 2)

scatter!(ax, lift(p -> [p], pos_obs[1]), markersize = 14, color = :red)
scatter!(ax, lift(p -> [p], pos_obs[2]), markersize = 14, color = :green)
scatter!(ax, lift(p -> [p], pos_obs[3]), markersize = 14, color = :dodgerblue)

screen = display(f)

dt = 0.5
steps_per_frame = 8

@async begin
    while isopen(screen)
        for _ in 1:steps_per_frame
            velocity_verlet_step!(rs, vs, m, dt, eps2)
        end
        for i in 1:3
            pos_obs[i][] = (rs[i][1], rs[i][2])
            tr = trail_obs[i][]
            push!(tr, pos_obs[i][])
            length(tr) > trail_max && deleteat!(tr, 1:(length(tr) - trail_max))
            trail_obs[i][] = tr
        end
        sleep(1/60)
    end
end

while isopen(screen)
    sleep(0.1)
end

mkpath("snapshots")
ts = Dates.format(Dates.now(), dateformat"ddmmHHSSMM")
outfile = joinpath("snapshots", "3bs-snapshot-" * ts * ".png")
CairoMakie.save(outfile, f)
println("Saved snapshot to ", outfile)