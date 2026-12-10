const _ICE_DENSITY_KG_M3 = 917.0

"""
    SnowPermittivity(density; liquid_water_fraction=0.0,
                     mixing=MaxwellGarnettMixing(),
                     ice=IcePermittivity(), water=WaterPermittivity(),
                     air=AirPermittivity())

Effective complex relative permittivity of dry or wet snow parameterized by
dry-snow bulk density `density` (in kg/m³, `0 < density <= 917`) and volumetric
liquid-water fraction `liquid_water_fraction` (`0 <= f_w < 1`).

Dry snow is computed by mixing air (background) and pure ice via `mixing`; when
`liquid_water_fraction > 0`, liquid water is mixed into the dry-snow matrix.
"""
struct SnowPermittivity{M<:AbstractMixingModel,I<:AbstractDielectricModel,
        W<:AbstractDielectricModel,A<:AbstractDielectricModel} <: AbstractDielectricModel
    density::Float64
    liquid_water_fraction::Float64
    mixing::M
    ice::I
    water::W
    air::A
    function SnowPermittivity(density::Real; liquid_water_fraction::Real=0.0,
            mixing::M=MaxwellGarnettMixing(),
            ice::I=IcePermittivity(),
            water::W=WaterPermittivity(),
            air::A=AirPermittivity()) where
            {M<:AbstractMixingModel,I<:AbstractDielectricModel,
             W<:AbstractDielectricModel,A<:AbstractDielectricModel}
        rho = Float64(density)
        fw = Float64(liquid_water_fraction)
        (isfinite(rho) && 0.0 < rho <= _ICE_DENSITY_KG_M3) ||
            throw(ArgumentError("snow density must be in (0, 917] kg/m³ (got $density)"))
        (isfinite(fw) && 0.0 <= fw < 1.0) ||
            throw(ArgumentError("liquid_water_fraction must be in [0, 1) (got $liquid_water_fraction)"))
        !(mixing isa WienerBoundsMixing) ||
            throw(ArgumentError("SnowPermittivity requires a scalar-valued mixing rule, not WienerBoundsMixing"))
        if hasproperty(ice, :convention) && hasproperty(water, :convention) &&
           ice.convention !== water.convention
            throw(ArgumentError("ice ($(ice.convention)) and water ($(water.convention)) models must use the same time-harmonic convention"))
        end
        return new{M,I,W,A}(rho, fw, mixing, ice, water, air)
    end
end

function epsilon(model::SnowPermittivity, frequency::Real, temperature::Real)
    T = Float64(temperature)
    # Unmelted ice inclusions in wet/melting snow remain at <= 273.15 K
    T_ice = (model.liquid_water_fraction > 0.0 && T > 273.15) ? 273.15 : T
    f_ice = clamp(model.density / _ICE_DENSITY_KG_M3, 0.0, 1.0)
    f_air = 1.0 - f_ice
    eps_dry = if f_air == 0.0
        epsilon(model.ice, frequency, T_ice)
    else
        effective_permittivity(model.mixing, [model.air, model.ice], [f_air, f_ice];
            frequency=frequency, temperature=T_ice)
    end
    model.liquid_water_fraction == 0.0 && return eps_dry
    fw = model.liquid_water_fraction
    eps_w = epsilon(model.water, frequency, T)
    return _effective_permittivity(model.mixing, ComplexF64[eps_dry, eps_w], [1.0 - fw, fw])
end
