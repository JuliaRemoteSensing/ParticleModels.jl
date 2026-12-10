# ── Filippov, Zurita & Rosner (2000) Sequential Fractal Aggregate Generator ──

function _lcg_next(state::UInt64)
    return state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
end

function _lcg_u01(state::UInt64)
    s = _lcg_next(state)
    return s, Float64(s >> 11) * (1.0 / Float64(UInt64(1) << 53))
end

function _lcg_unit_vec(state::UInt64)
    s, u1 = _lcg_u01(state)
    s, u2 = _lcg_u01(s)
    z = 2.0 * u1 - 1.0
    phi = 2π * u2
    rxy = sqrt(max(0.0, 1.0 - z * z))
    return s, (rxy * cos(phi), rxy * sin(phi), z)
end

function _orthonormal_basis(u::Point3)
    ref = abs(u[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
    # e1 = normalize(cross(u, ref))
    c1 = (u[2] * ref[3] - u[3] * ref[2],
          u[3] * ref[1] - u[1] * ref[3],
          u[1] * ref[2] - u[2] * ref[1])
    e1 = _normalize3(c1)
    e2 = (u[2] * e1[3] - u[3] * e1[2],
          u[3] * e1[1] - u[1] * e1[3],
          u[1] * e1[2] - u[2] * e1[1])
    return e1, e2
end

"""
    FractalAggregate(monomer_count, monomer_radius;
                     fractal_dimension=1.8, prefactor=1.3, gap=0.0, seed=1)

Non-overlapping spherical-monomer fractal aggregate (e.g., black carbon / soot
or mineral dust cluster) satisfying the fractal scaling law

```math
N_s = k_f \\left(\\frac{R_g}{a}\\right)^{D_f}
```

generated via the sequential particle–cluster aggregation algorithm of Filippov,
Zurita & Rosner (2000, *J. Colloid Interface Sci.* **229**, 261–273).

Every monomer pair satisfies center separation `d >= 2 * monomer_radius * (1 + gap)`,
making `Particle(FractalAggregate(...), HomogeneousMedium(...))` directly
convertible to `TransitionMatrices.ClusterShape` for STMM / SMUTHI / MLFMA solves.
"""
struct FractalAggregate <: AbstractParticleShape
    positions::Vector{Point3}
    monomer_radius::Float64
    fractal_dimension::Float64
    prefactor::Float64
    gap::Float64
    seed::Int
end

function FractalAggregate(monomer_count::Integer, monomer_radius::Real;
        fractal_dimension::Real=1.8, prefactor::Real=1.3,
        gap::Real=0.0, seed::Integer=1)
    N = Int(monomer_count)
    N >= 1 || throw(ArgumentError("monomer_count must be >= 1"))
    a = _require_positive("monomer_radius", monomer_radius)
    Df = Float64(fractal_dimension)
    kf = Float64(prefactor)
    gp = Float64(gap)
    (isfinite(Df) && 1.0 <= Df <= 3.0) ||
        throw(ArgumentError("fractal_dimension must lie in [1, 3] (got $fractal_dimension)"))
    (isfinite(kf) && 0.5 <= kf <= 2.5) ||
        throw(ArgumentError("prefactor must lie in [0.5, 2.5] (got $prefactor)"))
    (isfinite(gp) && gp >= 0.0) ||
        throw(ArgumentError("gap must be finite and non-negative (got $gap)"))

    d_touch = 2.0 * a * (1.0 + gp)
    d_min2 = (d_touch * (1.0 - 1e-13))^2
    state = reinterpret(UInt64, Int64(seed)) * 0x9e3779b97f4a7c15 + 0x243f6a8885a308d3

    pos = Vector{Point3}(undef, N)
    pos[1] = (0.0, 0.0, 0.0)
    if N >= 2
        state, dir = _lcg_unit_vec(state)
        pos[2] = _mul3(d_touch, dir)
        # Recenter 2-monomer dimer around origin
        cm = _mul3(0.5, pos[2])
        pos[1] = _sub3(pos[1], cm)
        pos[2] = _sub3(pos[2], cm)
    end

    for k in 3:N
        # Filippov et al. (2000) Eq. (11) target distance Gamma_k from (k-1)-monomer CM
        rg_k2 = a * a * (k / kf)^(2.0 / Df)
        rg_prev2 = a * a * ((k - 1) / kf)^(2.0 / Df)
        # Account for current cluster actual sum_r2 so sequential errors never drift
        actual_sum2 = sum(p[1]^2 + p[2]^2 + p[3]^2 for p in view(pos, 1:(k - 1)))
        # Exact target: (actual_sum2 + ((k-1)/k) * Gamma^2) / k + 0.6*a^2 == rg_k2
        target_sum2 = max(0.0, k * (rg_k2 - 0.6 * a * a))
        gamma2 = (k / (k - 1)) * (target_sum2 - actual_sum2)
        if gamma2 <= 0.0
            # Fallback to Filippov analytic step when actual_sum2 already exceeds target
            gamma2 = max(0.0, (k * k / (k - 1)) * rg_k2 - (k / (k - 1)) * a * a - k * rg_prev2)
        end
        gamma = sqrt(max(0.0, gamma2))

        placed = false
        # Try circle-intersection placement at exact distance Gamma from CM touching monomer j
        for attempt in 1:64
            state, u_idx = _lcg_u01(state)
            j = min(k - 1, floor(Int, u_idx * (k - 1)) + 1)
            pj = pos[j]
            rj = _norm3(pj)
            if rj > 1e-12 && gamma > 1e-12 && abs(rj - d_touch) <= gamma <= rj + d_touch
                u = _mul3(1.0 / rj, pj)
                cos_alpha = clamp((rj * rj + gamma * gamma - d_touch * d_touch) / (2.0 * rj * gamma), -1.0, 1.0)
                sin_alpha = sqrt(max(0.0, 1.0 - cos_alpha * cos_alpha))
                e1, e2 = _orthonormal_basis(u)
                state, u_phi = _lcg_u01(state)
                phi = 2π * u_phi
                cphi, sphi = cos(phi), sin(phi)
                cand = (
                    gamma * (cos_alpha * u[1] + sin_alpha * (cphi * e1[1] + sphi * e2[1])),
                    gamma * (cos_alpha * u[2] + sin_alpha * (cphi * e1[2] + sphi * e2[2])),
                    gamma * (cos_alpha * u[3] + sin_alpha * (cphi * e1[3] + sphi * e2[3])),
                )
                ok = true
                for m in 1:(k - 1)
                    dx = cand[1] - pos[m][1]
                    dy = cand[2] - pos[m][2]
                    dz = cand[3] - pos[m][3]
                    if dx * dx + dy * dy + dz * dz < d_min2
                        ok = false
                        break
                    end
                end
                if ok
                    pos[k] = cand
                    placed = true
                    break
                end
            end
        end

        # Guaranteed fallback: touch an outer monomer along a non-overlapping direction
        if !placed
            best_cand = (0.0, 0.0, 0.0)
            best_err = Inf
            for attempt in 1:256
                state, u_idx = _lcg_u01(state)
                j = min(k - 1, floor(Int, u_idx * (k - 1)) + 1)
                state, dir = _lcg_unit_vec(state)
                cand = _add3(pos[j], _mul3(d_touch, dir))
                ok = true
                for m in 1:(k - 1)
                    dx = cand[1] - pos[m][1]
                    dy = cand[2] - pos[m][2]
                    dz = cand[3] - pos[m][3]
                    if dx * dx + dy * dy + dz * dz < d_min2
                        ok = false
                        break
                    end
                end
                if ok
                    err = abs(_norm3(cand) - gamma)
                    if err < best_err
                        best_err = err
                        best_cand = cand
                        placed = true
                    end
                end
            end
            if !placed
                # Deterministic touching placement outward from the farthest monomer
                i_out = argmax([_norm3(pos[m]) for m in 1:(k - 1)])
                p_out = pos[i_out]
                u_out = _norm3(p_out) > 1e-12 ? _normalize3(p_out) : (1.0, 0.0, 0.0)
                best_cand = _add3(p_out, _mul3(d_touch, u_out))
            end
            pos[k] = best_cand
        end

        # Recenter k-monomer aggregate at origin
        cx = sum(pos[m][1] for m in 1:k) / k
        cy = sum(pos[m][2] for m in 1:k) / k
        cz = sum(pos[m][3] for m in 1:k) / k
        for m in 1:k
            pos[m] = (pos[m][1] - cx, pos[m][2] - cy, pos[m][3] - cz)
        end
    end

    return FractalAggregate(pos, a, Df, kf, gp, Int(seed))
end

"""
    monomer_positions(agg::FractalAggregate) -> Vector{NTuple{3,Float64}}

Return the center coordinates of the spherical monomers in `agg`.
"""
monomer_positions(agg::FractalAggregate) = copy(agg.positions)

"""
    radius_of_gyration(agg::FractalAggregate) -> Float64

Return the solid-sphere radius of gyration
``R_g = \\sqrt{\\frac{1}{N}\\sum_{i=1}^N |\\mathbf{r}_i - \\bar{\\mathbf{r}}|^2 + \\frac{3}{5} a^2}``.
"""
function radius_of_gyration(agg::FractalAggregate)
    N = length(agg.positions)
    cx = sum(p[1] for p in agg.positions) / N
    cy = sum(p[2] for p in agg.positions) / N
    cz = sum(p[3] for p in agg.positions) / N
    mean_r2 = sum((p[1] - cx)^2 + (p[2] - cy)^2 + (p[3] - cz)^2 for p in agg.positions) / N
    return sqrt(mean_r2 + 0.6 * agg.monomer_radius^2)
end

function contains(agg::FractalAggregate, x::Real, y::Real, z::Real)
    r2 = agg.monomer_radius^2
    @inbounds for p in agg.positions
        dx = x - p[1]
        dy = y - p[2]
        dz = z - p[3]
        if dx * dx + dy * dy + dz * dz <= r2
            return true
        end
    end
    return false
end

volume(agg::FractalAggregate) = length(agg.positions) * (4 / 3) * π * agg.monomer_radius^3
surface_area(agg::FractalAggregate) = length(agg.positions) * 4 * π * agg.monomer_radius^2

function bounding_box(agg::FractalAggregate)
    a = agg.monomer_radius
    return (
        (minimum(p[1] for p in agg.positions) - a,
         minimum(p[2] for p in agg.positions) - a,
         minimum(p[3] for p in agg.positions) - a),
        (maximum(p[1] for p in agg.positions) + a,
         maximum(p[2] for p in agg.positions) + a,
         maximum(p[3] for p in agg.positions) + a),
    )
end

function to_mesh(agg::FractalAggregate; resolution=:low)
    base = Sphere(agg.monomer_radius)
    return _merge_meshes(to_mesh(translate(base, p); resolution=resolution) for p in agg.positions)
end
