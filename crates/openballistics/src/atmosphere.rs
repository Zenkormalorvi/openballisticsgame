// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Atmosphere models: air density and speed of sound as functions of
//! altitude.
//!
//! The trajectory solver queries the atmosphere at every evaluation of the
//! equations of motion, so density and speed of sound vary along the path
//! with altitude.

use crate::error::Error;
use crate::units::{Density, Length, Pressure, Temperature, Velocity};

/// The state of the air at one altitude.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Air {
    /// Mass density of the air.
    pub density: Density,
    /// Speed of sound in the air.
    pub speed_of_sound: Velocity,
    /// Air temperature.
    pub temperature: Temperature,
}

/// An atmosphere model.
///
/// Implement this trait to supply custom atmospheric data (for example a
/// measured sounding).
pub trait Atmosphere {
    /// Returns the air at the given altitude above mean sea level.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AltitudeOutOfRange`] if the model is not valid at that
    /// altitude. Custom models should report leaving their range with this
    /// variant: the adaptive integrator treats it as a signal to retry with
    /// a shorter step, whereas other errors stop the computation.
    fn air_at(&self, altitude: Length) -> Result<Air, Error>;
}

/// An idealised atmosphere with the same density and speed of sound at every
/// altitude.
///
/// Real air thins with height, so this is not a physical model of the
/// atmosphere. It exists for closed-form test cases (such as the
/// constant-density solutions in R. L. McCoy, *Modern Exterior Ballistics*,
/// Ch. 5) and for problems that specify it. A density of zero gives a
/// vacuum.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "Air", into = "Air")
)]
pub struct UniformAtmosphere {
    air: Air,
}

impl UniformAtmosphere {
    /// Creates a uniform atmosphere.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the density is finite and
    /// not negative, the speed of sound is finite and positive, and the
    /// temperature is finite and positive (kelvin).
    pub fn new(
        density: Density,
        speed_of_sound: Velocity,
        temperature: Temperature,
    ) -> Result<Self, Error> {
        check(
            "density",
            density.kilograms_per_cubic_meter(),
            density.is_finite() && density.kilograms_per_cubic_meter() >= 0.0,
            "a finite, non-negative density in kg/m³",
        )?;
        check(
            "speed of sound",
            speed_of_sound.meters_per_second(),
            speed_of_sound.is_finite() && speed_of_sound.meters_per_second() > 0.0,
            "a finite, positive speed in m/s",
        )?;
        check(
            "temperature",
            temperature.kelvin(),
            temperature.is_finite() && temperature.kelvin() > 0.0,
            "a finite temperature above absolute zero, in K",
        )?;
        Ok(Self {
            air: Air {
                density,
                speed_of_sound,
                temperature,
            },
        })
    }
}

#[cfg(feature = "serde")]
impl TryFrom<Air> for UniformAtmosphere {
    type Error = Error;
    fn try_from(air: Air) -> Result<Self, Error> {
        Self::new(air.density, air.speed_of_sound, air.temperature)
    }
}

#[cfg(feature = "serde")]
impl From<UniformAtmosphere> for Air {
    fn from(value: UniformAtmosphere) -> Self {
        value.air
    }
}

impl Atmosphere for UniformAtmosphere {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        if altitude.is_finite() {
            Ok(self.air)
        } else {
            Err(Error::AltitudeOutOfRange {
                altitude_m: altitude.meters(),
                min_m: f64::NEG_INFINITY,
                max_m: f64::INFINITY,
            })
        }
    }
}

/// The U.S. Standard Atmosphere, 1976 (NOAA-S/T 76-1562, NASA-TM-X-74335),
/// which is identical to the ICAO Standard Atmosphere up to 32 km.
///
/// Dry air, defined by sea-level temperature T₀ = 288.15 K and pressure
/// P₀ = 101 325 Pa, and a molecular-scale temperature that is linear in
/// geopotential height H within each layer (Table 4 of the standard):
///
/// | Layer base H (km′) | Lapse rate (K/km′) |
/// |---|---|
/// | 0 | −6.5 |
/// | 11 | 0.0 |
/// | 20 | +1.0 |
/// | 32 | +2.8 |
/// | 47 | 0.0 |
/// | 51 | −2.8 |
/// | 71 | −2.0 |
///
/// Equations, with numbers from the standard: geopotential height from
/// geometric altitude Z, H = r₀ Z / (r₀ + Z) (18); temperature
/// T_M = T_M,b + L_b (H − H_b) (23); pressure
/// P = P_b [T_M,b / T_M]^(g₀′ M₀ / (R* L_b)) for L_b ≠ 0 (33a) and
/// P = P_b exp(−g₀′ M₀ (H − H_b) / (R* T_M,b)) for L_b = 0 (33b); density
/// ρ = P M₀ / (R* T_M) (42); speed of sound C_s = √(γ R* T_M / M₀) (50).
/// Constants (Table 2 and p. 9 of the standard): R* = 8314.32 J/(kmol·K),
/// M₀ = 28.9644 kg/kmol, g₀′ = 9.806 65 m²/(s²·m′), r₀ = 6 356 766 m,
/// γ = 1.40. The layer base pressures P_b are not tabulated in the
/// standard; as it prescribes, they are obtained by evaluating (33a)/(33b)
/// layer by layer upward from P₀.
///
/// Validity: geopotential heights from −5 km′ (the standard's lowest
/// tabulated level) to geometric altitudes of 80 km, below which the mean
/// molecular weight equals its sea-level value and the kinetic temperature
/// equals the molecular-scale temperature. Outside that range
/// [`Atmosphere::air_at`] returns an error.
///
/// This model gives standard conditions only. For a firing site with
/// measured conditions, use a site-anchored model.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct StandardAtmosphere {
    #[cfg_attr(feature = "serde", serde(skip, default = "standard_layers"))]
    layers: [Layer; 7],
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Layer {
    /// Base geopotential height, m′.
    base_height: f64,
    /// Molecular-scale temperature at the base, K.
    base_temperature: f64,
    /// Lapse rate, K per m′.
    lapse_rate: f64,
    /// Pressure at the base, Pa.
    base_pressure: f64,
}

/// USSA 1976 p. 3 (Table 2 misprints the exponent as 10⁻³): gas constant
/// R*, J/(kmol·K).
const USSA_GAS_CONSTANT: f64 = 8314.32;
/// USSA 1976 p. 9: sea-level mean molecular weight M₀, kg/kmol.
const USSA_MOLECULAR_WEIGHT: f64 = 28.9644;
/// USSA 1976 Table 2: g₀′, m²/(s²·m′) (numerically equal to g_n).
const USSA_G0_PRIME: f64 = 9.806_65;
/// USSA 1976 p. 8 (Table 2 misprints the unit as km): effective earth
/// radius r₀, m.
const USSA_EARTH_RADIUS: f64 = 6_356_766.0;
/// USSA 1976 Table 2: ratio of specific heats γ.
const USSA_GAMMA: f64 = 1.40;
/// USSA 1976 Table 2: sea-level temperature T₀, K.
const USSA_T0: f64 = 288.15;
/// USSA 1976 Table 2: sea-level pressure P₀, Pa.
const USSA_P0: f64 = 101_325.0;
/// USSA 1976 Table 4: layer base geopotential heights (m′) and lapse rates
/// (K/m′).
const USSA_LAYERS: [(f64, f64); 7] = [
    (0.0, -6.5e-3),
    (11_000.0, 0.0),
    (20_000.0, 1.0e-3),
    (32_000.0, 2.8e-3),
    (47_000.0, 0.0),
    (51_000.0, -2.8e-3),
    (71_000.0, -2.0e-3),
];
/// Lowest valid geopotential height, m′ (USSA 1976 p. 12).
const USSA_MIN_GEOPOTENTIAL: f64 = -5000.0;
/// Highest valid geometric altitude, m (mean molecular weight constant below).
const USSA_MAX_ALTITUDE: f64 = 80_000.0;

/// Pressure at geopotential height `h` within a layer, USSA 1976 (33a)/(33b).
fn layer_pressure(layer: &Layer, h: f64) -> f64 {
    let dh = h - layer.base_height;
    let g_m_over_r = USSA_G0_PRIME * USSA_MOLECULAR_WEIGHT / USSA_GAS_CONSTANT;
    if layer.lapse_rate == 0.0 {
        layer.base_pressure * libm::exp(-g_m_over_r * dh / layer.base_temperature)
    } else {
        let t = layer.base_temperature + layer.lapse_rate * dh;
        layer.base_pressure * libm::pow(layer.base_temperature / t, g_m_over_r / layer.lapse_rate)
    }
}

fn standard_layers() -> [Layer; 7] {
    let mut layers = [Layer {
        base_height: 0.0,
        base_temperature: USSA_T0,
        lapse_rate: 0.0,
        base_pressure: USSA_P0,
    }; 7];
    let mut previous: Option<Layer> = None;
    for (layer, &(base_height, lapse_rate)) in layers.iter_mut().zip(USSA_LAYERS.iter()) {
        if let Some(p) = previous {
            // Temperature and pressure at the top of the layer below, (23)
            // and (33a)/(33b).
            layer.base_temperature =
                p.base_temperature + p.lapse_rate * (base_height - p.base_height);
            layer.base_pressure = layer_pressure(&p, base_height);
        }
        layer.base_height = base_height;
        layer.lapse_rate = lapse_rate;
        previous = Some(*layer);
    }
    layers
}

impl StandardAtmosphere {
    /// The U.S. Standard Atmosphere, 1976.
    #[must_use]
    pub fn new() -> Self {
        Self {
            layers: standard_layers(),
        }
    }

    /// Pressure at the given geometric altitude above mean sea level.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AltitudeOutOfRange`] outside the model's valid range.
    pub fn pressure_at(&self, altitude: Length) -> Result<Pressure, Error> {
        let (layer, h) = self.layer_at(altitude)?;
        Ok(Pressure::from_pascals(layer_pressure(&layer, h)))
    }

    /// The layer containing `altitude` and the geopotential height there.
    fn layer_at(&self, altitude: Length) -> Result<(Layer, f64), Error> {
        let z = altitude.meters();
        // Geometric altitude of the lowest valid geopotential height, (19).
        let min_z =
            USSA_EARTH_RADIUS * USSA_MIN_GEOPOTENTIAL / (USSA_EARTH_RADIUS - USSA_MIN_GEOPOTENTIAL);
        // Check the geometric range before converting: (18) is only
        // meaningful for Z > −r₀.
        if !(z.is_finite() && z >= min_z && z <= USSA_MAX_ALTITUDE) {
            return Err(Error::AltitudeOutOfRange {
                altitude_m: z,
                min_m: min_z,
                max_m: USSA_MAX_ALTITUDE,
            });
        }
        // (18) with Γ = 1.
        let h = USSA_EARTH_RADIUS * z / (USSA_EARTH_RADIUS + z);
        if h < USSA_MIN_GEOPOTENTIAL {
            return Err(Error::AltitudeOutOfRange {
                altitude_m: z,
                min_m: min_z,
                max_m: USSA_MAX_ALTITUDE,
            });
        }
        // The first layer also covers negative heights (USSA 1976 p. 12).
        let layer = self
            .layers
            .iter()
            .rev()
            .find(|l| h >= l.base_height)
            .or_else(|| self.layers.first())
            .copied()
            .ok_or(Error::AltitudeOutOfRange {
                altitude_m: z,
                min_m: min_z,
                max_m: USSA_MAX_ALTITUDE,
            })?;
        Ok((layer, h))
    }
}

impl Default for StandardAtmosphere {
    fn default() -> Self {
        Self::new()
    }
}

impl Atmosphere for StandardAtmosphere {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        let (layer, h) = self.layer_at(altitude)?;
        let t = layer.base_temperature + layer.lapse_rate * (h - layer.base_height);
        let p = layer_pressure(&layer, h);
        Ok(Air {
            density: Density::from_kilograms_per_cubic_meter(
                p * USSA_MOLECULAR_WEIGHT / (USSA_GAS_CONSTANT * t),
            ),
            speed_of_sound: Velocity::from_meters_per_second(libm::sqrt(
                USSA_GAMMA * USSA_GAS_CONSTANT * t / USSA_MOLECULAR_WEIGHT,
            )),
            temperature: Temperature::from_kelvin(t),
        })
    }
}

/// The humidity of the air at a site.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Humidity {
    /// Relative humidity as a fraction from 0 (dry) to 1 (saturated).
    Relative(f64),
    /// Dew-point temperature.
    DewPoint(Temperature),
}

/// The atmosphere at a firing site from measured station pressure,
/// temperature and humidity.
///
/// # Model
///
/// - Density: the CIPM-2007 equation for the density of moist air
///   (A. Picard, R. S. Davis, M. Gläser, K. Fujii, "Revised formula for the
///   density of moist air (CIPM-2007)", *Metrologia* 45 (2008) 149–155),
///   eq. (1) with the molar mass of dry air (3) at the chosen CO₂ mole
///   fraction (default 0.0004), the saturation vapour pressure (A1.1), the
///   enhancement factor (A1.2), the water-vapour mole fraction (A1.3) and
///   the compressibility factor (A1.4).
/// - Variation with height: the temperature falls at 6.5 K per geopotential
///   kilometre above the site (the lowest layer of the U.S. Standard
///   Atmosphere, 1976, Table 4), the water-vapour mole fraction stays at its
///   site value, and the pressure follows the hydrostatic equation
///   dP/dH = −g₀′ M P / (Z R T) for the moist mixture of molar mass
///   M = (1 − x_v) M_a + x_v M_v. This is integrated as the ideal-gas
///   closed form (U.S. Standard Atmosphere eq. (33a) with M and R) times the
///   real-gas factor exp(−(g₀′ M / R) ∫ (1/Z − 1)/T dH), the integral
///   evaluated with composite Simpson's rule (16 panels).
/// - Speed of sound: ideal-gas mixture, a = √(γ R T / M), with constant
///   molar heat capacities 3.5 R for dry air (γ = 1.40, the value adopted by
///   the U.S. Standard Atmosphere, 1976) and 4 R for water vapour (three
///   translational and three rotational degrees of freedom). This
///   formulation omits three effects, each a few parts in 10⁴ of the speed
///   of sound at most: real-gas (virial) corrections, the slight
///   temperature dependence of γ for dry air, and the partial excitation of
///   water-vapour bending vibration in warm, humid air (about −3 × 10⁻⁴ at
///   50 °C saturated, −3 × 10⁻⁵ at 20 °C saturated). The standard
///   atmospheres use the same ideal-gas formulation.
/// - Gravity: the hydrostatic equation uses geopotential height with the
///   standard g₀′ (the convention of the standard atmospheres), not the
///   local gravity of the site's latitude.
/// - Humidity aloft: the water-vapour mole fraction is held at its site
///   value, so the relative humidity rises with height and may exceed 1;
///   condensation is not modelled. Dew points are over liquid water
///   (CIPM-2007 (A1.1) is the vapour pressure over water).
///
/// # Validity
///
/// The CIPM-2007 equation is validated for 600 hPa to 1100 hPa and 15 °C to
/// 27 °C, with a relative standard uncertainty of 22 × 10⁻⁶. Shooting
/// conditions often lie outside that range; the model still evaluates there
/// and [`SiteAtmosphere::within_formula_range`] reports whether the site
/// conditions are inside the validated range. Heights are accepted from
/// 2,000 m′ below the site up to 11,000 m′ geopotential altitude (the top of
/// the constant-lapse layer); outside that [`Atmosphere::air_at`] returns an
/// error, as it does where the temperature aloft would fall below −100 °C.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(
    feature = "serde",
    serde(try_from = "SiteConditions", into = "SiteConditions")
)]
pub struct SiteAtmosphere {
    conditions: SiteConditions,
    /// Site geopotential height, m′.
    site_geopotential: f64,
    /// Water-vapour mole fraction.
    vapour_fraction: f64,
    /// Molar mass of the moist mixture, kg/mol.
    molar_mass: f64,
    /// Molar mass of dry air, kg/mol.
    dry_molar_mass: f64,
}

/// The measured conditions a [`SiteAtmosphere`] is built from.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct SiteConditions {
    /// Site altitude above mean sea level.
    pub altitude: Length,
    /// Station (absolute) pressure at the site, not corrected to sea level.
    pub pressure: Pressure,
    /// Air temperature at the site.
    pub temperature: Temperature,
    /// Humidity at the site.
    pub humidity: Humidity,
    /// Mole fraction of carbon dioxide (CIPM-2007 reference 0.0004).
    pub carbon_dioxide_fraction: f64,
}

impl SiteConditions {
    /// Site conditions with the CIPM-2007 reference CO₂ mole fraction 0.0004.
    #[must_use]
    pub fn new(
        altitude: Length,
        pressure: Pressure,
        temperature: Temperature,
        humidity: Humidity,
    ) -> Self {
        Self {
            altitude,
            pressure,
            temperature,
            humidity,
            carbon_dioxide_fraction: 0.0004,
        }
    }

    /// Sets the mole fraction of carbon dioxide.
    #[must_use]
    pub fn with_carbon_dioxide_fraction(mut self, fraction: f64) -> Self {
        self.carbon_dioxide_fraction = fraction;
        self
    }
}

/// CIPM-2007: molar gas constant R, J/(mol·K).
const CIPM_R: f64 = 8.314_472;
/// CIPM-2007 (3): molar mass of dry air at x_CO2 = 0.0004, kg/mol, and its
/// CO₂ slope.
const CIPM_MA_REF: f64 = 28.965_46e-3;
const CIPM_MA_CO2_SLOPE: f64 = 12.011e-3;
/// CIPM-2007: molar mass of water, kg/mol.
const CIPM_MV: f64 = 18.015_28e-3;
/// CIPM-2007 (A1.1) saturation vapour pressure constants.
const CIPM_A: f64 = 1.237_884_7e-5;
const CIPM_B: f64 = -1.912_131_6e-2;
const CIPM_C: f64 = 33.937_110_47;
const CIPM_D: f64 = -6.343_164_5e3;
/// CIPM-2007 (A1.2) enhancement factor constants.
const CIPM_ALPHA: f64 = 1.000_62;
const CIPM_BETA: f64 = 3.14e-8;
const CIPM_GAMMA: f64 = 5.6e-7;
/// CIPM-2007 (A1.4) compressibility constants.
const CIPM_A0: f64 = 1.581_23e-6;
const CIPM_A1: f64 = -2.933_1e-8;
const CIPM_A2: f64 = 1.104_3e-10;
const CIPM_B0: f64 = 5.707e-6;
const CIPM_B1: f64 = -2.051e-8;
const CIPM_C0: f64 = 1.989_8e-4;
const CIPM_C1: f64 = -2.376e-6;
const CIPM_D_Z: f64 = 1.83e-11;
const CIPM_E_Z: f64 = -0.765e-8;
/// Temperature lapse rate of the lowest standard-atmosphere layer, K/m′
/// (U.S. Standard Atmosphere, 1976, Table 4).
const SITE_LAPSE_RATE: f64 = -6.5e-3;
/// Top of the constant-lapse layer, m′ (U.S. Standard Atmosphere, 1976,
/// Table 4).
const SITE_MAX_GEOPOTENTIAL: f64 = 11_000.0;
/// Lowest accepted height below the site, m′.
const SITE_MAX_DEPTH: f64 = 2000.0;
/// Lowest accepted air temperature, K (−100 °C). Below about 121 K the
/// CIPM-2007 compressibility polynomial (A1.4) can turn negative.
const SITE_MIN_TEMPERATURE: f64 = 173.15;
/// Highest accepted site temperature, K (+100 °C).
const SITE_MAX_TEMPERATURE: f64 = 373.15;
/// Highest accepted site pressure, Pa (about twice sea-level pressure).
const SITE_MAX_PRESSURE: f64 = 2.0e5;
/// Lowest accepted site pressure, Pa.
const SITE_MIN_PRESSURE: f64 = 1.0e3;
/// Lowest accepted site geopotential altitude, m′ (USSA 1976 lower limit).
const SITE_MIN_GEOPOTENTIAL: f64 = -5000.0;

/// Saturation vapour pressure over water, CIPM-2007 (A1.1). T in K, Pa.
fn saturation_vapour_pressure(t_kelvin: f64) -> f64 {
    libm::exp(CIPM_A * t_kelvin * t_kelvin + CIPM_B * t_kelvin + CIPM_C + CIPM_D / t_kelvin)
}

/// Enhancement factor, CIPM-2007 (A1.2). p in Pa, t in °C.
fn enhancement_factor(p: f64, t_celsius: f64) -> f64 {
    CIPM_ALPHA + CIPM_BETA * p + CIPM_GAMMA * t_celsius * t_celsius
}

/// Compressibility factor, CIPM-2007 (A1.4). p in Pa, T in K.
fn compressibility(p: f64, t_kelvin: f64, x_v: f64) -> f64 {
    let t = t_kelvin - 273.15;
    1.0 - (p / t_kelvin)
        * (CIPM_A0
            + CIPM_A1 * t
            + CIPM_A2 * t * t
            + (CIPM_B0 + CIPM_B1 * t) * x_v
            + (CIPM_C0 + CIPM_C1 * t) * x_v * x_v)
        + (p * p) / (t_kelvin * t_kelvin) * (CIPM_D_Z + CIPM_E_Z * x_v * x_v)
}

/// Density of moist air, CIPM-2007 (1). SI units.
fn moist_air_density(p: f64, t_kelvin: f64, x_v: f64, m_a: f64) -> f64 {
    let z = compressibility(p, t_kelvin, x_v);
    p * m_a / (z * CIPM_R * t_kelvin) * (1.0 - x_v * (1.0 - CIPM_MV / m_a))
}

/// Geopotential height from geometric altitude, U.S. Standard Atmosphere,
/// 1976, eq. (18).
fn geopotential(z: f64) -> f64 {
    USSA_EARTH_RADIUS * z / (USSA_EARTH_RADIUS + z)
}

impl SiteAtmosphere {
    /// Builds the site atmosphere from measured conditions.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the site altitude is from
    /// −5,000 m′ to below 11,000 m′ geopotential, the station pressure is
    /// from 1,000 Pa to 200,000 Pa, the temperature is from −100 °C to
    /// +100 °C, the relative humidity is from 0 to 1 (or the dew point is
    /// not above the air temperature), the CO₂ mole fraction is from 0 to
    /// 0.01, and the resulting water-vapour mole fraction is below 1.
    pub fn new(conditions: SiteConditions) -> Result<Self, Error> {
        let z = conditions.altitude.meters();
        let p = conditions.pressure.pascals();
        let t = conditions.temperature.kelvin();
        let co2 = conditions.carbon_dioxide_fraction;
        check(
            "site altitude",
            z,
            z.is_finite() && z > -USSA_EARTH_RADIUS / 2.0,
            "a finite altitude in metres",
        )?;
        let h_site = geopotential(z);
        check(
            "site altitude",
            z,
            (SITE_MIN_GEOPOTENTIAL..SITE_MAX_GEOPOTENTIAL).contains(&h_site),
            "an altitude from −5,000 m′ to below 11,000 m′ geopotential",
        )?;
        check(
            "pressure",
            p,
            p.is_finite() && (SITE_MIN_PRESSURE..=SITE_MAX_PRESSURE).contains(&p),
            "a station pressure from 1,000 Pa to 200,000 Pa",
        )?;
        check(
            "temperature",
            t,
            t.is_finite() && (SITE_MIN_TEMPERATURE..=SITE_MAX_TEMPERATURE).contains(&t),
            "a temperature from −100 °C to +100 °C (173.15 K to 373.15 K)",
        )?;
        check(
            "CO2 mole fraction",
            co2,
            co2.is_finite() && (0.0..=0.01).contains(&co2),
            "a mole fraction from 0 to 0.01",
        )?;
        let x_v = match conditions.humidity {
            Humidity::Relative(h) => {
                check(
                    "relative humidity",
                    h,
                    h.is_finite() && (0.0..=1.0).contains(&h),
                    "a fraction from 0 to 1",
                )?;
                // CIPM-2007 (A1.3), first form.
                h * enhancement_factor(p, t - 273.15) * saturation_vapour_pressure(t) / p
            }
            Humidity::DewPoint(td) => {
                let td = td.kelvin();
                check(
                    "dew point",
                    td,
                    td.is_finite() && td > 0.0 && td <= t,
                    "a temperature not above the air temperature, in K",
                )?;
                // CIPM-2007 (A1.3), second form.
                enhancement_factor(p, td - 273.15) * saturation_vapour_pressure(td) / p
            }
        };
        check(
            "water vapour mole fraction",
            x_v,
            x_v.is_finite() && (0.0..1.0).contains(&x_v),
            "a mole fraction below 1 (check pressure and humidity)",
        )?;
        // CIPM-2007 (3).
        let m_a = CIPM_MA_REF + CIPM_MA_CO2_SLOPE * (co2 - 0.0004);
        let molar_mass = (1.0 - x_v) * m_a + x_v * CIPM_MV;
        Ok(Self {
            conditions,
            site_geopotential: h_site,
            vapour_fraction: x_v,
            molar_mass,
            dry_molar_mass: m_a,
        })
    }

    /// Builds a site atmosphere from a density altitude: the altitude in the
    /// U.S. Standard Atmosphere, 1976 at which the standard density equals
    /// the actual air density.
    ///
    /// The air is taken as dry at the given temperature, and the station
    /// pressure is chosen so that the CIPM-2007 density at the site equals
    /// the standard density at the density altitude.
    ///
    /// # Errors
    ///
    /// Returns an error if the density altitude is outside the standard
    /// atmosphere's range or the inputs are otherwise invalid.
    pub fn from_density_altitude(
        site_altitude: Length,
        density_altitude: Length,
        temperature: Temperature,
    ) -> Result<Self, Error> {
        let target = StandardAtmosphere::new()
            .air_at(density_altitude)?
            .density
            .kilograms_per_cubic_meter();
        let t = temperature.kelvin();
        check(
            "temperature",
            t,
            t.is_finite() && t > 0.0,
            "a finite temperature above absolute zero, in K",
        )?;
        // Newton on p: ρ(p) is very nearly linear in p.
        let mut p = target * CIPM_R * t / CIPM_MA_REF;
        for _ in 0..50 {
            let rho = moist_air_density(p, t, 0.0, CIPM_MA_REF);
            let h = p * 1e-6;
            let slope = (moist_air_density(p + h, t, 0.0, CIPM_MA_REF)
                - moist_air_density(p - h, t, 0.0, CIPM_MA_REF))
                / (2.0 * h);
            let step = (rho - target) / slope;
            p -= step;
            if libm::fabs(step) <= 1e-12 * p {
                return Self::new(SiteConditions::new(
                    site_altitude,
                    Pressure::from_pascals(p),
                    temperature,
                    Humidity::Relative(0.0),
                ));
            }
        }
        Err(Error::InvalidParameter {
            parameter: "density altitude",
            value: density_altitude.meters(),
            expected: "a density altitude for which a station pressure can be found",
        })
    }

    /// The conditions the model was built from.
    #[must_use]
    pub fn conditions(&self) -> SiteConditions {
        self.conditions
    }

    /// The water-vapour mole fraction at the site (CIPM-2007 (A1.3)).
    #[must_use]
    pub fn vapour_mole_fraction(&self) -> f64 {
        self.vapour_fraction
    }

    /// Whether the site pressure and temperature lie inside the range over
    /// which the CIPM-2007 equation is validated (600 hPa to 1100 hPa,
    /// 15 °C to 27 °C).
    #[must_use]
    pub fn within_formula_range(&self) -> bool {
        let p = self.conditions.pressure.hectopascals();
        let t = self.conditions.temperature.celsius();
        (600.0..=1100.0).contains(&p) && (15.0..=27.0).contains(&t)
    }

    /// Air pressure at the given altitude above mean sea level.
    ///
    /// # Errors
    ///
    /// Returns [`Error::AltitudeOutOfRange`] outside the model's range.
    pub fn pressure_at(&self, altitude: Length) -> Result<Pressure, Error> {
        let dh = self.height_above_site(altitude)?;
        Ok(Pressure::from_pascals(self.pressure_at_height(dh)))
    }

    /// Geopotential height above the site, checked against the valid range.
    fn height_above_site(&self, altitude: Length) -> Result<f64, Error> {
        let z = altitude.meters();
        if !(z.is_finite() && z > -USSA_EARTH_RADIUS / 2.0) {
            return Err(self.out_of_range(altitude));
        }
        let h = geopotential(z);
        let dh = h - self.site_geopotential;
        if dh < -SITE_MAX_DEPTH
            || h > SITE_MAX_GEOPOTENTIAL
            || self.temperature_at(dh) < SITE_MIN_TEMPERATURE
        {
            return Err(self.out_of_range(altitude));
        }
        Ok(dh)
    }

    fn out_of_range(&self, altitude: Length) -> Error {
        let z_of = |h: f64| USSA_EARTH_RADIUS * h / (USSA_EARTH_RADIUS - h);
        Error::AltitudeOutOfRange {
            altitude_m: altitude.meters(),
            min_m: z_of(self.site_geopotential - SITE_MAX_DEPTH),
            max_m: z_of(SITE_MAX_GEOPOTENTIAL),
        }
    }

    /// Temperature (K) at geopotential height difference `dh` above the site.
    fn temperature_at(&self, dh: f64) -> f64 {
        self.conditions.temperature.kelvin() + SITE_LAPSE_RATE * dh
    }

    /// Ideal-gas hydrostatic pressure at `dh` above the site (USSA (33a)
    /// with the moist molar mass and CIPM R).
    fn ideal_pressure_at(&self, dh: f64) -> f64 {
        let t0 = self.conditions.temperature.kelvin();
        let exponent = USSA_G0_PRIME * self.molar_mass / (CIPM_R * SITE_LAPSE_RATE);
        self.conditions.pressure.pascals() * libm::pow(t0 / self.temperature_at(dh), exponent)
    }

    /// Pressure at `dh` above the site including the real-gas effect.
    ///
    /// With P = P_ideal · e^y, the hydrostatic equation
    /// d ln P / dH = −g₀′ M / (Z R T) becomes
    /// dy/dH = −(g₀′ M / R) (1/Z(P_ideal e^y, T) − 1) / T, y(0) = 0, which is
    /// integrated with 16 classical Runge–Kutta steps (the correction is of
    /// order 1e-4 and smooth, so the integration error is below 1e-11
    /// relative in P across the accepted range).
    fn pressure_at_height(&self, dh: f64) -> f64 {
        const STEPS: u32 = 16;
        let k = USSA_G0_PRIME * self.molar_mass / CIPM_R;
        let rate = |h: f64, y: f64| {
            let t = self.temperature_at(h);
            let p = self.ideal_pressure_at(h) * libm::exp(y);
            let z = compressibility(p, t, self.vapour_fraction);
            -k * (1.0 / z - 1.0) / t
        };
        let step = dh / f64::from(STEPS);
        let mut y = 0.0_f64;
        for i in 0..STEPS {
            let h = step * f64::from(i);
            let k1 = rate(h, y);
            let k2 = rate(h + step / 2.0, y + step / 2.0 * k1);
            let k3 = rate(h + step / 2.0, y + step / 2.0 * k2);
            let k4 = rate(h + step, y + step * k3);
            y += step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        self.ideal_pressure_at(dh) * libm::exp(y)
    }
}

impl Atmosphere for SiteAtmosphere {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        let dh = self.height_above_site(altitude)?;
        let t = self.temperature_at(dh);
        let p = self.pressure_at_height(dh);
        let density = moist_air_density(p, t, self.vapour_fraction, self.dry_molar_mass);
        // Ideal-gas mixture: molar C_p = (1 − x_v)·3.5R + x_v·4R.
        let x = self.vapour_fraction;
        let cp_over_r = (1.0 - x) * 3.5 + x * 4.0;
        let gamma = cp_over_r / (cp_over_r - 1.0);
        let speed = libm::sqrt(gamma * CIPM_R * t / self.molar_mass);
        Ok(Air {
            density: Density::from_kilograms_per_cubic_meter(density),
            speed_of_sound: Velocity::from_meters_per_second(speed),
            temperature: Temperature::from_kelvin(t),
        })
    }
}

#[cfg(feature = "serde")]
impl TryFrom<SiteConditions> for SiteAtmosphere {
    type Error = Error;
    fn try_from(conditions: SiteConditions) -> Result<Self, Error> {
        Self::new(conditions)
    }
}

#[cfg(feature = "serde")]
impl From<SiteAtmosphere> for SiteConditions {
    fn from(value: SiteAtmosphere) -> Self {
        value.conditions
    }
}

/// The Army Standard Metro atmosphere, in the exponential form given by
/// R. L. McCoy, *Modern Exterior Ballistics*, Ch. 8, §8.5, equations (8.10),
/// (8.11), (8.13) and (8.15)–(8.17), (8.20), (8.21).
///
/// This is the reference atmosphere of many published small-arms ballistic
/// coefficients. The model is anchored at a firing site: given the site
/// altitude, temperature and pressure, the site density is
///
/// ρ_site = ρ_std · (P / P_std) · 518.67 / (T_site + 459.67)   (T in °F)
///
/// with ρ_std = 0.0751265 lb/ft³ and P_std = 29.53 inHg. At a height Y above
/// the site,
///
/// - temperature T(Y) = (T_site + 459.67) e^(−K Y) − 459.67 °F, K = 6.015 × 10⁻⁶ /ft,
/// - density ρ(Y) = ρ_site e^(−h Y), h = 3.158 × 10⁻⁵ /ft,
/// - speed of sound a = 49.19 √(T(Y) + 459.67) ft/s.
///
/// The book prints (8.10) with exponent +KY; the decreasing form −KY is the
/// one that reproduces the book's own Table 8.1 and is used here.
///
/// Humidity: the standard density and the speed-of-sound coefficient above
/// are the Army Standard Metro values, which correspond to 78 % relative
/// humidity (McCoy Table 8.3). The book's humidity correction for other
/// humidities is not applied, so this model assumes the standard 78 %
/// relative humidity at every temperature.
///
/// Validity: the book states the fitted forms are essentially exact to
/// 20,000 ft above the site and should not be used above 40,000 ft. Heights
/// from 2,000 ft below the site to 40,000 ft above it are accepted; outside
/// that range [`Atmosphere::air_at`] returns an error. The book gives no
/// lower limit; heights below the site continue the same exponential form,
/// which this crate accepts for up to 2,000 ft.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "MetroSite", into = "MetroSite")
)]
pub struct ArmyStandardMetro {
    site_altitude: Length,
    site_temperature: Temperature,
    site_pressure: Pressure,
    site_density: Density,
}

/// Serialized form of an [`ArmyStandardMetro`]: the site conditions it was
/// built from. Validated and recomputed on deserialization.
#[cfg(feature = "serde")]
#[derive(Clone, Copy, serde::Serialize, serde::Deserialize)]
struct MetroSite {
    site_altitude: Length,
    temperature: Temperature,
    pressure: Pressure,
}

#[cfg(feature = "serde")]
impl TryFrom<MetroSite> for ArmyStandardMetro {
    type Error = Error;
    fn try_from(site: MetroSite) -> Result<Self, Error> {
        Self::at_site(site.site_altitude, site.temperature, site.pressure)
    }
}

#[cfg(feature = "serde")]
impl From<ArmyStandardMetro> for MetroSite {
    fn from(value: ArmyStandardMetro) -> Self {
        Self {
            site_altitude: value.site_altitude,
            temperature: value.site_temperature,
            pressure: value.site_pressure,
        }
    }
}

/// Army Standard Metro sea-level density, 0.0751265 lb/ft³ (McCoy (8.16)).
/// The drag functions `drag::IngallsDrag` and `drag::SmallSphereDrag` are
/// defined with Miller's printed 0.075126 lb/ft³ and 1120.27 ft/s instead
/// (UCRL-52755, p. 6); the densities differ by 6.7e-6 relative.
const METRO_DENSITY_LB_PER_FT3: f64 = 0.075_126_5;
/// Army Standard Metro standard pressure, 29.53 inHg (McCoy (8.21)).
const METRO_PRESSURE_INHG: f64 = 29.53;
/// Army Standard Metro standard temperature, 59 °F (McCoy p. 167).
const METRO_TEMPERATURE_F: f64 = 59.0;
/// Temperature decay factor K, 1/ft (McCoy (8.11)).
const METRO_K_PER_FOOT: f64 = 6.015e-6;
/// Density decay factor h, 1/ft (McCoy (8.17)).
const METRO_H_PER_FOOT: f64 = 3.158e-5;
/// Speed-of-sound coefficient, ft/s per √°R (McCoy (8.13)).
const METRO_SOUND_COEFFICIENT: f64 = 49.19;
/// Lowest accepted height relative to the site, ft.
const METRO_MIN_HEIGHT_FT: f64 = -2000.0;
/// Highest accepted height relative to the site, ft (McCoy p. 167).
const METRO_MAX_HEIGHT_FT: f64 = 40_000.0;

impl ArmyStandardMetro {
    /// The standard sea-level Army Standard Metro atmosphere: site at sea
    /// level, 59 °F, 29.53 inHg.
    ///
    /// Its density 0.0751265 lb/ft³ (McCoy (8.16)) and speed of sound
    /// 49.19 √518.67 = 1120.2692 ft/s (McCoy (8.13)) differ slightly from
    /// the printed values 0.075126 lb/ft³ and 1120.27 ft/s that define
    /// [`IngallsDrag`](crate::drag::IngallsDrag) and
    /// [`SmallSphereDrag`](crate::drag::SmallSphereDrag): with C = 1 lb/in²
    /// the Ingalls retardation here is 1 + 6.7 × 10⁻⁶ times the circular's,
    /// a difference under 1 × 10⁻⁵ in drag.
    #[must_use]
    pub fn standard() -> Self {
        Self {
            site_altitude: Length::from_meters(0.0),
            site_temperature: Temperature::from_fahrenheit(METRO_TEMPERATURE_F),
            site_pressure: Pressure::from_inches_of_mercury(METRO_PRESSURE_INHG),
            site_density: Density::from_pounds_per_cubic_foot(METRO_DENSITY_LB_PER_FT3),
        }
    }

    /// Army Standard Metro anchored at a firing site with the given altitude
    /// above mean sea level, air temperature and (station) pressure.
    ///
    /// The model is evaluated relative to `site_altitude`, so a shot using it
    /// should set the same value with
    /// [`Shot::with_muzzle_altitude`](crate::trajectory::Shot::with_muzzle_altitude)
    /// (or the muzzle's actual altitude, if it differs from the site's).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless all values are finite, the
    /// temperature is above absolute zero and the pressure is positive.
    pub fn at_site(
        site_altitude: Length,
        temperature: Temperature,
        pressure: Pressure,
    ) -> Result<Self, Error> {
        check(
            "site altitude",
            site_altitude.meters(),
            site_altitude.is_finite(),
            "a finite altitude in metres",
        )?;
        check(
            "temperature",
            temperature.kelvin(),
            temperature.is_finite() && temperature.kelvin() > 0.0,
            "a finite temperature above absolute zero, in K",
        )?;
        check(
            "pressure",
            pressure.pascals(),
            pressure.is_finite() && pressure.pascals() > 0.0,
            "a finite, positive pressure in Pa",
        )?;
        // McCoy (8.20): density ratio from pressure and temperature, with
        // 518.67 °R = 59 °F the standard temperature.
        let pressure_ratio = pressure.inches_of_mercury() / METRO_PRESSURE_INHG;
        let temperature_ratio =
            Temperature::from_fahrenheit(METRO_TEMPERATURE_F).rankine() / temperature.rankine();
        let density = Density::from_pounds_per_cubic_foot(
            METRO_DENSITY_LB_PER_FT3 * pressure_ratio * temperature_ratio,
        );
        Ok(Self {
            site_altitude,
            site_temperature: temperature,
            site_pressure: pressure,
            site_density: density,
        })
    }

    /// Air density at the site.
    #[must_use]
    pub fn site_density(&self) -> Density {
        self.site_density
    }
}

impl Atmosphere for ArmyStandardMetro {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        let height_ft = (altitude - self.site_altitude).feet();
        if !(height_ft.is_finite()
            && (METRO_MIN_HEIGHT_FT..=METRO_MAX_HEIGHT_FT).contains(&height_ft))
        {
            return Err(Error::AltitudeOutOfRange {
                altitude_m: altitude.meters(),
                min_m: (self.site_altitude + Length::from_feet(METRO_MIN_HEIGHT_FT)).meters(),
                max_m: (self.site_altitude + Length::from_feet(METRO_MAX_HEIGHT_FT)).meters(),
            });
        }
        // McCoy (8.10) with the decreasing exponent (see type docs).
        let rankine = self.site_temperature.rankine() * libm::exp(-METRO_K_PER_FOOT * height_ft);
        // McCoy (8.15), (8.17).
        let density = self.site_density * libm::exp(-METRO_H_PER_FOOT * height_ft);
        // McCoy (8.13).
        let speed_of_sound =
            Velocity::from_feet_per_second(METRO_SOUND_COEFFICIENT * libm::sqrt(rankine));
        Ok(Air {
            density,
            speed_of_sound,
            temperature: Temperature::from_rankine(rankine),
        })
    }
}

fn check(
    parameter: &'static str,
    value: f64,
    ok: bool,
    expected: &'static str,
) -> Result<(), Error> {
    if ok {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter,
            value,
            expected,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn metro_standard_sea_level() {
        // McCoy Table 8.3 (starred values): Army Standard Metro sea level
        // a = 1120.27 ft/s at 59 °F; density 0.0751265 lb/ft³ (8.16).
        let air = ArmyStandardMetro::standard()
            .air_at(Length::from_meters(0.0))
            .unwrap();
        assert!((air.speed_of_sound.feet_per_second() - 1120.27).abs() < 0.005);
        assert!((air.density.pounds_per_cubic_foot() - 0.075_126_5).abs() < 1e-12);
        assert!((air.temperature.fahrenheit() - 59.0).abs() < 1e-9);
    }

    #[test]
    fn metro_reproduces_book_table_8_1() {
        // McCoy Table 8.1 (Army Standard Metro, altitude above MSL):
        // altitude ft, temperature °F, density ratio.
        let rows = [
            (5000.0, 43.6, 0.854),
            (10_000.0, 28.7, 0.729),
            (20_000.0, 0.2, 0.532),
            (35_000.0, -39.5, 0.331),
        ];
        let metro = ArmyStandardMetro::standard();
        for (alt, temp, ratio) in rows {
            let air = metro.air_at(Length::from_feet(alt)).unwrap();
            assert!(
                (air.temperature.fahrenheit() - temp).abs() <= 0.05 + 1e-9,
                "T at {alt}"
            );
            let r = air.density.pounds_per_cubic_foot() / 0.075_126_5;
            assert!((r - ratio).abs() <= 0.0005 + 1e-9, "ratio at {alt}: {r}");
        }
    }

    #[test]
    fn metro_site_density_ratio() {
        // McCoy (8.20): at 29.53 inHg and 59 °F the ratio is exactly 1; at
        // 0 °F it is 518.67/459.67 = 1.12835...
        let site = ArmyStandardMetro::at_site(
            Length::from_meters(0.0),
            Temperature::from_fahrenheit(0.0),
            Pressure::from_inches_of_mercury(29.53),
        )
        .unwrap();
        let r = site.site_density().pounds_per_cubic_foot() / 0.075_126_5;
        assert!((r - 518.67 / 459.67).abs() < 1e-12);
    }

    #[test]
    fn metro_site_at_altitude_matches_book_table() {
        // McCoy Table 8.1, Army Standard Metro at 5,000 ft: 43.6 °F,
        // 24.47 inHg, density ratio 0.854. Anchoring the model at a site with
        // those conditions must give that density ratio there, by (8.20):
        // (24.47/29.53)(518.67/503.27) = 0.8540.
        let site = ArmyStandardMetro::at_site(
            Length::from_feet(5000.0),
            Temperature::from_fahrenheit(43.6),
            Pressure::from_inches_of_mercury(24.47),
        )
        .unwrap();
        let air = site.air_at(Length::from_feet(5000.0)).unwrap();
        let r = air.density.pounds_per_cubic_foot() / 0.075_126_5;
        assert!((r - 0.854).abs() <= 0.0005, "{r}");
    }

    #[test]
    fn metro_rejects_out_of_range_heights() {
        let metro = ArmyStandardMetro::standard();
        assert!(metro.air_at(Length::from_feet(40_001.0)).is_err());
        assert!(metro.air_at(Length::from_feet(-2001.0)).is_err());
        assert!(metro.air_at(Length::from_feet(40_000.0)).is_ok());
    }

    #[test]
    fn standard_atmosphere_reproduces_ussa_1976_tables() {
        // U.S. Standard Atmosphere, 1976, Tables I and II, geometric
        // altitude: Z (m), T (K), P (mb), ρ (kg/m³), C_s (m/s).
        // Printed temperature, density and speed of sound are rounded; the
        // printed pressures are truncated, so the computed pressure must lie
        // between the printed value and one unit in its last digit above it.
        // (Z, T, P, unit of last P digit, ρ, unit of last ρ digit, C_s)
        let rows: [(f64, f64, f64, f64, f64, f64, f64); 18] = [
            (-1000.0, 294.651, 1139.3, 0.1, 1.3470, 1e-4, 344.11),
            (0.0, 288.150, 1013.25, 0.01, 1.2250, 1e-4, 340.29),
            (500.0, 284.900, 954.61, 0.01, 1.1673, 1e-4, 338.37),
            (1000.0, 281.651, 898.76, 0.01, 1.1117, 1e-4, 336.43),
            (2000.0, 275.154, 795.01, 0.01, 1.0066, 1e-4, 332.53),
            (3000.0, 268.659, 701.21, 0.01, 0.909_25, 1e-5, 328.58),
            (5000.0, 255.676, 540.48, 0.01, 0.736_43, 1e-5, 320.55),
            (8000.0, 236.215, 356.51, 0.01, 0.525_79, 1e-5, 308.11),
            (11_000.0, 216.774, 226.99, 0.01, 0.364_80, 1e-5, 295.15),
            (15_000.0, 216.650, 121.11, 0.01, 0.194_76, 1e-5, 295.07),
            (20_000.0, 216.650, 55.293, 0.001, 0.088_910, 1e-6, 295.07),
            (25_000.0, 221.552, 25.492, 0.001, 0.040_084, 1e-6, 298.39),
            (32_000.0, 228.490, 8.8906, 0.0001, 0.013_555, 1e-6, 303.02),
            (47_000.0, 269.684, 1.1585, 0.0001, 0.001_496_5, 1e-7, 329.21),
            (51_000.0, 270.650, 0.704_58, 1e-5, 9.0690e-4, 1e-8, 329.80),
            (60_000.0, 247.021, 0.219_58, 1e-5, 3.0968e-4, 1e-8, 315.07),
            (71_000.0, 216.846, 0.044_795, 1e-6, 7.1966e-5, 1e-9, 295.20),
            (80_000.0, 198.639, 0.010_524, 1e-6, 1.8458e-5, 1e-9, 282.54),
        ];
        let atmosphere = StandardAtmosphere::new();
        for (z, t, p_mb, p_unit, rho, rho_unit, cs) in rows {
            let air = atmosphere.air_at(Length::from_meters(z)).unwrap();
            assert!(
                (air.temperature.kelvin() - t).abs() <= 0.0005 + 1e-9,
                "T at {z}"
            );
            let rho_c = air.density.kilograms_per_cubic_meter();
            // Rounded: within half a unit of the last printed digit. Above
            // 50 km the printed density can disagree by up to one unit with
            // the standard's own eq. (42) applied to its own printed P and T
            // (at 71 km: P M₀/(R* T) = 7.19651e-5 from the printed P, T,
            // printed ρ 7.1966e-5), so one unit is allowed there.
            let allowed = if z > 50_000.0 { 1.0 } else { 0.5 };
            assert!(
                (rho_c - rho).abs() <= allowed * rho_unit + 1e-12,
                "rho at {z}: {rho_c}"
            );
            assert!(
                (air.speed_of_sound.meters_per_second() - cs).abs() <= 0.005 + 1e-9,
                "Cs at {z}"
            );
            let p = atmosphere
                .pressure_at(Length::from_meters(z))
                .unwrap()
                .hectopascals();
            assert!(p >= p_mb - 1e-9 && p < p_mb + p_unit, "P at {z}: {p}");
        }
    }

    #[test]
    fn standard_atmosphere_range() {
        let atmosphere = StandardAtmosphere::new();
        assert!(atmosphere.air_at(Length::from_meters(80_001.0)).is_err());
        assert!(atmosphere.air_at(Length::from_meters(-5100.0)).is_err());
        assert!(atmosphere.air_at(Length::from_meters(-4900.0)).is_ok());
        // Far below −r₀ the geopotential formula changes sign; must be an
        // error, never NaN.
        assert!(atmosphere.air_at(Length::from_meters(-1.0e7)).is_err());
        assert!(atmosphere.pressure_at(Length::from_meters(-6.4e6)).is_err());
        // Continuity of pressure across a layer boundary (11 km′).
        let z = USSA_EARTH_RADIUS * 11_000.0 / (USSA_EARTH_RADIUS - 11_000.0);
        let below = atmosphere
            .pressure_at(Length::from_meters(z - 1e-6))
            .unwrap();
        let above = atmosphere
            .pressure_at(Length::from_meters(z + 1e-6))
            .unwrap();
        assert!(((below.pascals() - above.pascals()) / above.pascals()).abs() < 1e-9);
    }

    fn site(t_c: f64, rh: f64, p_pa: f64, z: f64) -> SiteAtmosphere {
        SiteAtmosphere::new(SiteConditions::new(
            Length::from_meters(z),
            Pressure::from_pascals(p_pa),
            Temperature::from_celsius(t_c),
            Humidity::Relative(rh),
        ))
        .unwrap()
    }

    #[test]
    fn site_density_matches_cipm_2007_check_value() {
        // CIPM-2007 eq. (1) evaluated independently (two separate scripts)
        // at 101 325 Pa, 20 °C, 50 % RH, x_CO2 = 0.0004: 1.199314 kg/m³,
        // with x_v = 0.0115893.
        let s = site(20.0, 0.5, 101_325.0, 0.0);
        let air = s.air_at(Length::from_meters(0.0)).unwrap();
        assert!((air.density.kilograms_per_cubic_meter() - 1.199_314).abs() < 1e-6);
        assert!((s.vapour_mole_fraction() - 0.011_589_3).abs() < 1e-7);
        assert!(s.within_formula_range());
        assert!(!site(-10.0, 0.5, 101_325.0, 0.0).within_formula_range());
    }

    #[test]
    fn dry_site_speed_of_sound_is_the_standard_value() {
        // Dry air at 15 °C, 101 325 Pa: ideal gas √(γ R T / M) with γ = 1.4
        // and the CIPM-2007 R = 8.314472 J/(mol·K), M_a = 28.96546 g/mol:
        // √(1.4 · 8.314472 · 288.15 / 0.02896546) = 340.2908 m/s. The U.S.
        // Standard Atmosphere (older R and M₀) prints 340.29 m/s.
        let air = site(15.0, 0.0, 101_325.0, 0.0)
            .air_at(Length::from_meters(0.0))
            .unwrap();
        let expected = libm::sqrt(1.4 * 8.314_472 * 288.15 / 0.028_965_46);
        assert!((air.speed_of_sound.meters_per_second() - expected).abs() < 1e-9);
        assert!((air.speed_of_sound.meters_per_second() - 340.29).abs() < 0.005);
    }

    #[test]
    fn site_humidity_agrees_with_book_at_moderate_temperatures() {
        // McCoy Table 8.3, ICAO columns at 29.92 inHg (density ratio to
        // 0.0764742 lb/ft³, speed of sound in ft/s). The book uses simple
        // humidity factors (8.24), (8.26) and 3-figure rounding; agreement
        // within 0.002 in the ratio and 0.5 ft/s is expected up to 70 °F,
        // where those factors are adequate.
        let rows = [
            (32.0, 0.0, 1.055, 1087.0),
            (32.0, 1.0, 1.053, 1087.9),
            (59.0, 0.5, 0.997, 1117.8),
            (59.0, 1.0, 0.994, 1119.1),
            (70.0, 0.5, 0.975, 1130.2),
        ];
        for (t_f, rh, ratio, a) in rows {
            let s = SiteAtmosphere::new(SiteConditions::new(
                Length::from_meters(0.0),
                Pressure::from_inches_of_mercury(29.92),
                Temperature::from_fahrenheit(t_f),
                Humidity::Relative(rh),
            ))
            .unwrap();
            let air = s.air_at(Length::from_meters(0.0)).unwrap();
            let r = air.density.pounds_per_cubic_foot() / 0.076_474_2;
            assert!((r - ratio).abs() < 0.002, "{t_f} {rh}: {r}");
            assert!(
                (air.speed_of_sound.feet_per_second() - a).abs() < 0.5,
                "{t_f} {rh}"
            );
        }
    }

    #[test]
    fn site_pressure_is_hydrostatic() {
        // dP/dH = −g₀′ ρ (hydrostatic equation in geopotential height,
        // USSA 1976 eqs. (4), (16)), checked by central differences
        // (truncation error ≈ 6e-10 at dz = 0.5 m) at extreme accepted
        // conditions and heights up to the 11 km′ limit.
        let cases = [
            site(-40.0, 1.0, 110_000.0, 0.0),
            site(50.0, 1.0, 60_000.0, 4000.0),
            site(25.0, 0.8, 85_000.0, 1500.0),
        ];
        for s in &cases {
            let z0 = s.conditions().altitude.meters();
            for dz_site in [-1900.0, 0.0, 500.0, 3000.0, 6000.0] {
                let z = z0 + dz_site;
                let Ok(air) = s.air_at(Length::from_meters(z)) else {
                    continue;
                };
                let dz = 0.5;
                let p_hi = s
                    .pressure_at(Length::from_meters(z + dz))
                    .unwrap()
                    .pascals();
                let p_lo = s
                    .pressure_at(Length::from_meters(z - dz))
                    .unwrap()
                    .pascals();
                let dp_dh = (p_hi - p_lo) / (geopotential(z + dz) - geopotential(z - dz));
                let expected = -USSA_G0_PRIME * air.density.kilograms_per_cubic_meter();
                assert!(
                    ((dp_dh - expected) / expected).abs() < 2e-9,
                    "at {z}: {dp_dh} vs {expected}"
                );
            }
        }
        let s = &cases[2];
        let p0 = s
            .pressure_at(Length::from_meters(1500.0))
            .unwrap()
            .pascals();
        assert!((p0 - 85_000.0).abs() < 1e-9);
    }

    #[test]
    fn site_pressure_matches_direct_integration() {
        // Independent method: integrate d ln P / dH = −g₀′ M / (Z(P, T) R T)
        // directly with 4000 RK4 steps (no ideal-gas split) from the site up
        // to the highest accepted height at the most compressible accepted
        // conditions (−40 °C, 1100 hPa, saturated). At that site the
        // temperature reaches the −100 °C floor before 11 km′.
        let s = site(-40.0, 1.0, 110_000.0, 0.0);
        let m = s.molar_mass;
        let x_v = s.vapour_mole_fraction();
        let t0 = s.conditions().temperature.kelvin();
        let rate = |h: f64, lnp: f64| {
            let t = t0 + SITE_LAPSE_RATE * h;
            let z = compressibility(libm::exp(lnp), t, x_v);
            -USSA_G0_PRIME * m / (z * CIPM_R * t)
        };
        let h_top = (SITE_MIN_TEMPERATURE - t0) / SITE_LAPSE_RATE;
        let n = 4000;
        let step = h_top / f64::from(n);
        let mut lnp = libm::log(110_000.0);
        for i in 0..n {
            let h = step * f64::from(i);
            let k1 = rate(h, lnp);
            let k2 = rate(h + step / 2.0, lnp + step / 2.0 * k1);
            let k3 = rate(h + step / 2.0, lnp + step / 2.0 * k2);
            let k4 = rate(h + step, lnp + step * k3);
            lnp += step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        let z = USSA_EARTH_RADIUS * h_top / (USSA_EARTH_RADIUS - h_top);
        let p = s.pressure_at(Length::from_meters(z)).unwrap().pascals();
        let reference = libm::exp(lnp);
        assert!(
            ((p - reference) / reference).abs() < 1e-10,
            "{p} vs {reference}"
        );
    }

    #[test]
    fn site_dew_point_and_humidity_forms_agree() {
        // CIPM-2007 (A1.3): x_v = h f(p,t) p_sv(t)/p = f(p,t_d) p_sv(t_d)/p.
        // A dew point equal to the air temperature is saturation, h = 1.
        let at = |humidity: Humidity| {
            SiteAtmosphere::new(SiteConditions::new(
                Length::from_meters(0.0),
                Pressure::from_pascals(95_000.0),
                Temperature::from_celsius(22.0),
                humidity,
            ))
            .unwrap()
            .vapour_mole_fraction()
        };
        let saturated = at(Humidity::Relative(1.0));
        let dew = at(Humidity::DewPoint(Temperature::from_celsius(22.0)));
        assert!(((saturated - dew) / dew).abs() < 1e-15);
        // A lower dew point: x_v = f(p, t_d) p_sv(t_d) / p, computed here
        // from the CIPM constants directly.
        let td = 283.15_f64;
        let p = 95_000.0;
        let psv = libm::exp(
            1.237_884_7e-5 * td * td - 1.912_131_6e-2 * td + 33.937_110_47 - 6.343_164_5e3 / td,
        );
        let f = 1.000_62 + 3.14e-8 * p + 5.6e-7 * 10.0 * 10.0;
        let expected = f * psv / p;
        let got = at(Humidity::DewPoint(Temperature::from_kelvin(td)));
        assert!(((got - expected) / expected).abs() < 1e-14);
    }

    #[test]
    fn site_carbon_dioxide_changes_dry_molar_mass() {
        // CIPM-2007 (3): M_a = [28.96546 + 12.011 (x_CO2 − 0.0004)] g/mol.
        for co2 in [0.0, 0.0004, 0.01] {
            let s = SiteAtmosphere::new(
                SiteConditions::new(
                    Length::from_meters(0.0),
                    Pressure::from_pascals(101_325.0),
                    Temperature::from_celsius(20.0),
                    Humidity::Relative(0.0),
                )
                .with_carbon_dioxide_fraction(co2),
            )
            .unwrap();
            let expected = (28.965_46 + 12.011 * (co2 - 0.0004)) * 1e-3;
            assert!((s.dry_molar_mass - expected).abs() < 1e-15);
        }
    }

    #[test]
    fn humid_speed_of_sound_closed_form() {
        // Ideal mixture: C_p/R = 3.5(1 − x) + 4x, γ = C_p/(C_p − R),
        // M = (1 − x) M_a + x M_v, a = √(γ R T / M).
        let s = site(30.0, 0.9, 98_000.0, 0.0);
        let x = s.vapour_mole_fraction();
        let cp = 3.5 * (1.0 - x) + 4.0 * x;
        let gamma = cp / (cp - 1.0);
        let m = (1.0 - x) * 28.965_46e-3 + x * 18.015_28e-3;
        let expected = libm::sqrt(gamma * 8.314_472 * 303.15 / m);
        let a = s
            .air_at(Length::from_meters(0.0))
            .unwrap()
            .speed_of_sound
            .meters_per_second();
        assert!(((a - expected) / expected).abs() < 1e-14);
    }

    #[test]
    fn formula_range_boundaries() {
        assert!(site(15.0, 0.5, 60_000.0, 0.0).within_formula_range());
        assert!(site(27.0, 0.5, 110_000.0, 0.0).within_formula_range());
        assert!(!site(14.99, 0.5, 101_325.0, 0.0).within_formula_range());
        assert!(!site(20.0, 0.5, 59_999.0, 0.0).within_formula_range());
        assert!(!site(20.0, 0.5, 110_001.0, 0.0).within_formula_range());
    }

    #[test]
    fn density_altitude() {
        // By definition the site density equals the standard density at the
        // density altitude (USSA 1976 Table I: ρ(1000 m) = 1.1117 kg/m³).
        let s = SiteAtmosphere::from_density_altitude(
            Length::from_meters(300.0),
            Length::from_meters(1000.0),
            Temperature::from_celsius(30.0),
        )
        .unwrap();
        let rho = s
            .air_at(Length::from_meters(300.0))
            .unwrap()
            .density
            .kilograms_per_cubic_meter();
        let standard = StandardAtmosphere::new()
            .air_at(Length::from_meters(1000.0))
            .unwrap()
            .density
            .kilograms_per_cubic_meter();
        assert!(((rho - standard) / standard).abs() < 1e-11);
        assert!((rho - 1.1117).abs() < 0.00005);
    }

    #[test]
    fn site_rejects_bad_inputs_and_heights() {
        let bad = SiteAtmosphere::new(SiteConditions::new(
            Length::from_meters(0.0),
            Pressure::from_pascals(101_325.0),
            Temperature::from_celsius(20.0),
            Humidity::Relative(1.5),
        ));
        assert!(bad.is_err());
        let s = site(20.0, 0.5, 101_325.0, 0.0);
        assert!(s.air_at(Length::from_meters(-2100.0)).is_err());
        assert!(s.air_at(Length::from_meters(11_100.0)).is_err());
        assert!(s.air_at(Length::from_meters(-1.0e7)).is_err());
        // Water-vapour mole fraction ≥ 1: 60 °C saturated at 200 hPa.
        assert!(
            SiteAtmosphere::new(SiteConditions::new(
                Length::from_meters(0.0),
                Pressure::from_pascals(20_000.0),
                Temperature::from_celsius(60.0),
                Humidity::Relative(1.0),
            ))
            .is_err()
        );
        // Physical bounds on the site conditions.
        assert!(
            SiteAtmosphere::new(SiteConditions::new(
                Length::from_meters(0.0),
                Pressure::from_pascals(1.0e8),
                Temperature::from_celsius(20.0),
                Humidity::Relative(0.0),
            ))
            .is_err()
        );
        assert!(
            SiteAtmosphere::new(SiteConditions::new(
                Length::from_meters(-30_000.0),
                Pressure::from_pascals(101_325.0),
                Temperature::from_celsius(20.0),
                Humidity::Relative(0.0),
            ))
            .is_err()
        );
        // Temperature aloft below −100 °C: a −90 °C site, 2 km up.
        let cold = site(-90.0, 0.0, 30_000.0, 5000.0);
        assert!(cold.air_at(Length::from_meters(7000.0)).is_err());
    }

    #[test]
    fn uniform_is_uniform() {
        let u = UniformAtmosphere::new(
            Density::from_kilograms_per_cubic_meter(1.2),
            Velocity::from_meters_per_second(340.0),
            Temperature::from_celsius(15.0),
        )
        .unwrap();
        assert_eq!(
            u.air_at(Length::from_meters(0.0)).unwrap(),
            u.air_at(Length::from_meters(5000.0)).unwrap()
        );
        assert!(
            UniformAtmosphere::new(
                Density::from_kilograms_per_cubic_meter(-1.0),
                Velocity::from_meters_per_second(340.0),
                Temperature::from_celsius(15.0),
            )
            .is_err()
        );
    }
}
