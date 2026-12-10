# ── Hydrometeor Microphysical Empirical Relations (Rain, Ice & Snow) ─────────

"""
    raindrop_axis_ratio(D_m::Real; model=:brandes2002) -> Float64

Return the oblate minor-to-major axis ratio `c / a` (`<= 1`) for an equilibrium
raindrop of volume-equivalent diameter `D_m` in meters.

Supported `model` choices:
- `:brandes2002` (default): Brandes, Zhang & Vivekanandan (2002, *J. Appl. Meteor.* **41**, 674–685)
- `:thurai2007`: Thurai et al. (2007, *J. Atmos. Oceanic Technol.* **24**, 1019–1032)
- `:pruppacher_beard1970`: Pruppacher & Beard (1970) linear wind-tunnel relation
"""
function raindrop_axis_ratio(D_m::Real; model::Symbol=:brandes2002)
    D = _require_positive("D_m", D_m)
    d = 1000.0 * D # diameter in mm
    d <= 9.0 + 1e-12 || throw(ArgumentError("raindrop diameter ($d mm) must be <= 9.0 mm"))
    if model === :brandes2002
        r = 0.9951 + 0.02510 * d - 0.03644 * d^2 + 0.005303 * d^3 - 0.0002492 * d^4
        return clamp(r, 0.4, 1.0)
    elseif model === :thurai2007
        if d < 0.7
            return 1.0
        elseif d <= 1.5
            r = 1.173 - 0.5165 * d + 0.4698 * d^2 - 0.1317 * d^3 - 8.5e-3 * d^4
            return clamp(r, 0.4, 1.0)
        else
            r = 1.065 - 6.25e-2 * d - 3.99e-3 * d^2 + 7.66e-4 * d^3 - 4.095e-5 * d^4
            return clamp(r, 0.4, 1.0)
        end
    elseif model === :pruppacher_beard1970
        return d < 0.5 ? 1.0 : clamp(1.03 - 0.062 * d, 0.4, 1.0)
    else
        throw(ArgumentError("unknown raindrop axis-ratio model :$model (expected :brandes2002, :thurai2007, or :pruppacher_beard1970)"))
    end
end

"""
    raindrop_particle(D_m::Real; shape_model=:beard_chuang,
                      axis_ratio_model=:brandes2002,
                      water=water_permittivity()) -> Particle

Construct a physical raindrop [`Particle`](@ref) of volume-equivalent diameter
`D_m` (in meters) paired with `HomogeneousMedium(water)`.

`shape_model` selects `:beard_chuang` ([`BeardChuangRaindrop`](@ref), default)
or `:spheroid` (volume-equivalent oblate [`Spheroid`](@ref) with axis ratio
from [`raindrop_axis_ratio`](@ref)).
"""
function raindrop_particle(D_m::Real; shape_model::Symbol=:beard_chuang,
        axis_ratio_model::Symbol=:brandes2002,
        water::AbstractDielectricModel=water_permittivity())
    D = _require_positive("D_m", D_m)
    r_eq = 0.5 * D
    shape = if shape_model === :beard_chuang
        BeardChuangRaindrop(r_eq; diameter_mm=1000.0 * D)
    elseif shape_model === :spheroid
        ar = raindrop_axis_ratio(D; model=axis_ratio_model)
        # Volume-equivalent oblate spheroid: a^2 * c = r_eq^3 with c/a = ar => a = r_eq / cbrt(ar)
        a = r_eq / cbrt(ar)
        c = a * ar
        Spheroid(a, c)
    else
        throw(ArgumentError("shape_model must be :beard_chuang or :spheroid, got :$shape_model"))
    end
    return Particle(shape, HomogeneousMedium(water))
end

"""
    MassDiameterRelation(a, b)

Empirical power-law mass–diameter relation ``m(D) = a\\, D^b`` in SI units
(`m` in kg, maximum dimension `D` in m).
"""
struct MassDiameterRelation
    a::Float64
    b::Float64
    function MassDiameterRelation(a::Real, b::Real)
        af = _require_positive("a", a)
        bf = _require_positive("b", b)
        bf <= 3.0 || throw(ArgumentError("mass-diameter exponent b must be <= 3.0 (got $b)"))
        return new(af, bf)
    end
end

"""
    brown_francis_1995() -> MassDiameterRelation

Brown & Francis (1995, *J. Atmos. Oceanic Technol.* **12**, 410–414) ice/snow
aggregate mass–diameter relation (`a = 0.0185 kg m⁻¹·⁹`, `b = 1.9`).
"""
brown_francis_1995() = MassDiameterRelation(0.0185, 1.9)

"""
    hogan_2012() -> MassDiameterRelation

Hogan et al. (2012) modified Brown–Francis ice/snow aggregate mass–diameter
relation (`a = 0.0121 kg m⁻¹·⁹`, `b = 1.9`).
"""
hogan_2012() = MassDiameterRelation(0.0121, 1.9)

"""
    heymsfield_2010(regime::Symbol=:composite) -> MassDiameterRelation

Heymsfield, Schmitt, Bansemer & Twohy (2010, *J. Atmos. Sci.* **67**,
3303–3318) ice cloud mass–diameter power law (`b = 2.1`, converted to SI
`kg m⁻²·¹`). Supported regimes: `:composite`, `:cold`, `:warm`, `:convective`.
"""
function heymsfield_2010(regime::Symbol=:composite)
    cgs_to_si = 10.0^1.2 # 10^-3 kg/g * (100 cm/m)^2.1
    if regime === :composite
        return MassDiameterRelation(0.00528 * cgs_to_si, 2.1)
    elseif regime === :cold
        return MassDiameterRelation(0.00574 * cgs_to_si, 2.1)
    elseif regime === :warm
        return MassDiameterRelation(0.00359 * cgs_to_si, 2.1)
    elseif regime === :convective
        return MassDiameterRelation(0.00630 * cgs_to_si, 2.1)
    else
        throw(ArgumentError("unknown Heymsfield (2010) regime :$regime (expected :composite, :cold, :warm, or :convective)"))
    end
end

"""
    particle_mass(rel::MassDiameterRelation, D_m::Real; max_density=917.0) -> Float64

Return particle mass in kg for diameter `D_m` (in m), capped at the mass of a
solid ice sphere of density `max_density` (kg/m³).
"""
function particle_mass(rel::MassDiameterRelation, D_m::Real; max_density::Real=917.0)
    D = _require_positive("D_m", D_m)
    rho_max = _require_positive("max_density", max_density)
    m_law = rel.a * (D^rel.b)
    m_cap = rho_max * (π / 6.0) * D^3
    return min(m_law, m_cap)
end

"""
    effective_snow_density(rel::MassDiameterRelation, D_m::Real;
                           max_density=917.0, min_density=5.0) -> Float64

Return the effective bulk snow density ``\\rho_{\\mathrm{eff}}(D) = 6 m(D) / (\\pi D^3)``
in kg/m³, clamped to `[min_density, max_density]`.
"""
function effective_snow_density(rel::MassDiameterRelation, D_m::Real;
        max_density::Real=917.0, min_density::Real=5.0)
    D = _require_positive("D_m", D_m)
    rho_max = _require_positive("max_density", max_density)
    rho_min = _require_positive("min_density", min_density)
    rho_min <= rho_max || throw(ArgumentError("min_density must be <= max_density"))
    rho = 6.0 * particle_mass(rel, D; max_density=rho_max) / (π * D^3)
    return clamp(rho, rho_min, rho_max)
end

"""
    snow_particle(D_m::Real; mass_relation=brown_francis_1995(),
                  liquid_water_fraction=0.0, aspect_ratio=0.6,
                  mixing=MaxwellGarnettMixing()) -> Particle

Construct a mass-conserving soft-spheroid snow [`Particle`](@ref) of
volume-equivalent diameter `D_m` (in m) whose effective density is derived from
`mass_relation` and mapped into [`SnowPermittivity`](@ref).
"""
function snow_particle(D_m::Real; mass_relation::MassDiameterRelation=brown_francis_1995(),
        liquid_water_fraction::Real=0.0, aspect_ratio::Real=0.6,
        mixing::AbstractMixingModel=MaxwellGarnettMixing())
    D = _require_positive("D_m", D_m)
    ar = _require_positive("aspect_ratio", aspect_ratio)
    rho = effective_snow_density(mass_relation, D)
    r_eq = 0.5 * D
    a = r_eq / cbrt(ar)
    c = a * ar
    diel = SnowPermittivity(rho; liquid_water_fraction=liquid_water_fraction, mixing=mixing)
    return Particle(Spheroid(a, c), HomogeneousMedium(diel))
end
