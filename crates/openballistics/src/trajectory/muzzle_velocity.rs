// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Muzzle velocity as a function of propellant temperature.

use alloc::vec::Vec;

use crate::error::Error;
use crate::units::{Temperature, TemperatureSensitivity, Velocity};

/// A user-supplied relation between propellant temperature and muzzle
/// velocity.
///
/// This is an empirical relation: interior ballistics is outside the scope
/// of this library, so the relation is whatever the caller measured or
/// obtained from the ammunition maker. Two forms are offered: a linear
/// sensitivity about a reference point, and a table interpolated linearly
/// and never extrapolated.
#[derive(Debug, Clone, PartialEq)]
pub struct MuzzleVelocity {
    relation: Relation,
}

#[derive(Debug, Clone, PartialEq)]
enum Relation {
    Linear {
        reference_velocity: Velocity,
        reference_temperature: Temperature,
        sensitivity: TemperatureSensitivity,
    },
    Table(Vec<(Temperature, Velocity)>),
}

impl MuzzleVelocity {
    /// V(T) = V_ref + s (T − T_ref): a linear sensitivity `sensitivity`
    /// about the muzzle velocity `reference_velocity` measured at
    /// `reference_temperature`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the reference velocity is
    /// finite and positive, the reference temperature finite and positive
    /// (in kelvin) and the sensitivity finite.
    pub fn linear(
        reference_velocity: Velocity,
        reference_temperature: Temperature,
        sensitivity: TemperatureSensitivity,
    ) -> Result<Self, Error> {
        check_velocity(reference_velocity)?;
        check_temperature(reference_temperature)?;
        if !sensitivity.is_finite() {
            return Err(Error::InvalidParameter {
                parameter: "temperature sensitivity",
                value: sensitivity.meters_per_second_per_kelvin(),
                expected: "a finite value ((m/s)/K)",
            });
        }
        Ok(Self {
            relation: Relation::Linear {
                reference_velocity,
                reference_temperature,
                sensitivity,
            },
        })
    }

    /// A table of `(temperature, muzzle velocity)` points, interpolated
    /// linearly between points. At least two points are needed, with
    /// finite, positive, strictly increasing temperatures and finite,
    /// positive velocities.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the table does not meet these
    /// conditions.
    pub fn table(points: &[(Temperature, Velocity)]) -> Result<Self, Error> {
        if points.len() < 2 {
            return Err(Error::InvalidParameter {
                parameter: "muzzle velocity table",
                value: points.len() as f64,
                expected: "at least two points",
            });
        }
        for &(t, v) in points {
            check_temperature(t)?;
            check_velocity(v)?;
        }
        for pair in points.windows(2) {
            if let [(a, _), (b, _)] = pair {
                if b <= a {
                    return Err(Error::InvalidParameter {
                        parameter: "muzzle velocity table temperature",
                        value: b.kelvin(),
                        expected: "temperatures in strictly increasing order (K)",
                    });
                }
            }
        }
        Ok(Self {
            relation: Relation::Table(points.to_vec()),
        })
    }

    /// The muzzle velocity at propellant temperature `temperature`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the temperature is not finite
    /// and positive or the linear relation gives a speed that is not
    /// positive, and [`Error::TemperatureOutOfRange`] if a table does not
    /// cover the temperature.
    pub fn at(&self, temperature: Temperature) -> Result<Velocity, Error> {
        check_temperature(temperature)?;
        match &self.relation {
            Relation::Linear {
                reference_velocity,
                reference_temperature,
                sensitivity,
            } => {
                let dt = temperature.kelvin() - reference_temperature.kelvin();
                let v = Velocity::from_meters_per_second(
                    reference_velocity.meters_per_second()
                        + sensitivity.meters_per_second_per_kelvin() * dt,
                );
                check_velocity(v)?;
                Ok(v)
            }
            Relation::Table(points) => {
                let (Some(first), Some(last)) = (points.first(), points.last()) else {
                    return Err(Error::InvalidParameter {
                        parameter: "muzzle velocity table",
                        value: 0.0,
                        expected: "at least two points",
                    });
                };
                if temperature < first.0 || temperature > last.0 {
                    return Err(Error::TemperatureOutOfRange {
                        temperature_k: temperature.kelvin(),
                        min_k: first.0.kelvin(),
                        max_k: last.0.kelvin(),
                    });
                }
                let i = points
                    .partition_point(|(t, _)| *t <= temperature)
                    .saturating_sub(1)
                    .min(points.len().saturating_sub(2));
                match (points.get(i), points.get(i + 1)) {
                    (Some(&(t0, v0)), Some(&(t1, v1))) => {
                        let f = (temperature.kelvin() - t0.kelvin()) / (t1.kelvin() - t0.kelvin());
                        Ok(v0 + (v1 - v0) * f)
                    }
                    _ => Err(Error::TemperatureOutOfRange {
                        temperature_k: temperature.kelvin(),
                        min_k: first.0.kelvin(),
                        max_k: last.0.kelvin(),
                    }),
                }
            }
        }
    }
}

fn check_velocity(v: Velocity) -> Result<(), Error> {
    if v.is_finite() && v.meters_per_second() > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter: "muzzle velocity",
            value: v.meters_per_second(),
            expected: "a finite, positive speed (m/s)",
        })
    }
}

fn check_temperature(t: Temperature) -> Result<(), Error> {
    if t.is_finite() && t.kelvin() > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter: "temperature",
            value: t.kelvin(),
            expected: "a finite, positive absolute temperature (K)",
        })
    }
}
