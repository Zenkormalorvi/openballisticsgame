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
    /// altitude.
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
        let rows: [(f64, f64, f64, f64, f64, f64, f64); 13] = [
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
        ];
        let atmosphere = StandardAtmosphere::new();
        for (z, t, p_mb, p_unit, rho, rho_unit, cs) in rows {
            let air = atmosphere.air_at(Length::from_meters(z)).unwrap();
            assert!(
                (air.temperature.kelvin() - t).abs() <= 0.0005 + 1e-9,
                "T at {z}"
            );
            let rho_c = air.density.kilograms_per_cubic_meter();
            // Rounded: within half a unit of the last printed digit.
            assert!(
                (rho_c - rho).abs() <= 0.5 * rho_unit + 1e-12,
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
