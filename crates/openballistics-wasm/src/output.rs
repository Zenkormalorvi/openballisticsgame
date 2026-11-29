// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Result objects returned to JavaScript, in SI units.

use openballistics::atmosphere::Air;
use openballistics::trajectory::{Lead, TrajectoryPoint, ZeroSolution};
use serde::Serialize;

/// One row of a trajectory table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TrajectoryPointOutput {
    /// Distance along the line of sight, m.
    pub range: f64,
    /// Horizontal distance from the muzzle, m.
    pub horizontal_range: f64,
    /// Time of flight, s.
    pub time: f64,
    /// Height above the muzzle, m.
    pub height: f64,
    /// Height above the line of sight, m.
    pub height_above_line_of_sight: f64,
    /// Horizontal deflection from the line of sight, m (positive right).
    pub windage: f64,
    /// Speed relative to the ground, m/s.
    pub velocity: f64,
    /// Speed relative to the air, m/s.
    pub airspeed: f64,
    /// Mach number.
    pub mach: f64,
    /// Kinetic energy, J, when the mass is known.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub energy: Option<f64>,
}

impl From<&TrajectoryPoint> for TrajectoryPointOutput {
    fn from(p: &TrajectoryPoint) -> Self {
        Self {
            range: p.range.meters(),
            horizontal_range: p.horizontal_range.meters(),
            time: p.time.seconds(),
            height: p.height.meters(),
            height_above_line_of_sight: p.height_above_line_of_sight.meters(),
            windage: p.windage.meters(),
            velocity: p.velocity.meters_per_second(),
            airspeed: p.airspeed.meters_per_second(),
            mach: p.mach,
            energy: p.energy.map(|e| e.joules()),
        }
    }
}

/// Bore angles found by zeroing, rad.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ZeroSolutionOutput {
    /// Elevation of the bore relative to the line of sight, rad.
    pub elevation: f64,
    /// Windage angle of the bore relative to the line of sight, rad.
    pub windage: f64,
}

impl From<ZeroSolution> for ZeroSolutionOutput {
    fn from(z: ZeroSolution) -> Self {
        Self {
            elevation: z.elevation.radians(),
            windage: z.windage.radians(),
        }
    }
}

/// The lead on a moving target.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct LeadOutput {
    /// Windage angle of the bore that hits the moving target, rad.
    pub windage: f64,
    /// Lead angle, rad.
    pub angle: f64,
    /// Linear lead, m.
    pub distance: f64,
    /// Time of flight, s.
    pub time_of_flight: f64,
}

impl From<Lead> for LeadOutput {
    fn from(l: Lead) -> Self {
        Self {
            windage: l.windage.radians(),
            angle: l.angle.radians(),
            distance: l.distance.meters(),
            time_of_flight: l.time_of_flight.seconds(),
        }
    }
}

/// The state of the air at one altitude.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AirOutput {
    /// Density, kg/m³.
    pub density: f64,
    /// Speed of sound, m/s.
    pub speed_of_sound: f64,
    /// Temperature, K.
    pub temperature: f64,
}

impl From<Air> for AirOutput {
    fn from(a: Air) -> Self {
        Self {
            density: a.density.kilograms_per_cubic_meter(),
            speed_of_sound: a.speed_of_sound.meters_per_second(),
            temperature: a.temperature.kelvin(),
        }
    }
}
