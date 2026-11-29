// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Result objects returned to JavaScript, in SI units.

use alloc::vec::Vec;
use openballistics::atmosphere::Air;

use openballistics::effects::AerodynamicJump;
use openballistics::estimation::{DragComponents, DragEstimate, DragEstimateWarning};
use openballistics::stability::{EpicyclicMode, LinearStability};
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
    /// Spin rate, rad/s, when it is integrated.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spin_rate: Option<f64>,
    /// Gyroscopic stability factor, when available.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gyroscopic_stability: Option<f64>,
    /// Dynamic stability factor, when available.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dynamic_stability: Option<f64>,
    /// Yaw of repose (total angle of attack), rad, with the modified
    /// point-mass model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose: Option<f64>,
    /// Vertical component of the yaw of repose, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose_vertical: Option<f64>,
    /// Horizontal component of the yaw of repose, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose_horizontal: Option<f64>,
    /// Total angle of attack, rad, with the six-degree-of-freedom model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack: Option<f64>,
    /// Vertical component of the angle of attack, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack_vertical: Option<f64>,
    /// Horizontal component of the angle of attack, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack_horizontal: Option<f64>,
    /// Unit axis vector (downrange, up, right).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Angular velocity relative to the earth (downrange, up, right), rad/s.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angular_velocity: Option<[f64; 3]>,
    /// Largest |x·x − 1| of the axis vector so far.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis_length_error: Option<f64>,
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
            spin_rate: p.spin_rate.map(|w| w.radians_per_second()),
            gyroscopic_stability: p.gyroscopic_stability,
            dynamic_stability: p.dynamic_stability,
            yaw_of_repose: p.yaw_of_repose.map(|a| a.radians()),
            yaw_of_repose_vertical: p.yaw_of_repose_vertical.map(|a| a.radians()),
            yaw_of_repose_horizontal: p.yaw_of_repose_horizontal.map(|a| a.radians()),
            angle_of_attack: p.angle_of_attack.map(|a| a.radians()),
            angle_of_attack_vertical: p.angle_of_attack_vertical.map(|a| a.radians()),
            angle_of_attack_horizontal: p.angle_of_attack_horizontal.map(|a| a.radians()),
            axis: p.axis,
            angular_velocity: p.angular_velocity.map(|w| {
                [
                    w[0].radians_per_second(),
                    w[1].radians_per_second(),
                    w[2].radians_per_second(),
                ]
            }),
            axis_length_error: p.axis_length_error,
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

/// One epicyclic mode: turning rate (rad per caliber) and damping
/// exponent (per caliber).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct EpicyclicModeOutput {
    /// Turning rate φ′, rad per caliber.
    pub frequency: f64,
    /// Damping exponent λ, per caliber.
    pub damping: f64,
}

impl From<EpicyclicMode> for EpicyclicModeOutput {
    fn from(m: EpicyclicMode) -> Self {
        Self {
            frequency: m.frequency,
            damping: m.damping,
        }
    }
}

/// The linearized pitching and yawing motion at one state.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct LinearStabilityOutput {
    /// P.
    pub spin_term: f64,
    /// M.
    pub overturning_term: f64,
    /// H.
    pub damping_term: f64,
    /// T.
    pub magnus_lift_term: f64,
    /// S_g.
    pub gyroscopic_stability: f64,
    /// S_d.
    pub dynamic_stability: f64,
    /// The exact fast mode.
    pub fast_mode: EpicyclicModeOutput,
    /// The exact slow mode.
    pub slow_mode: EpicyclicModeOutput,
    /// The book's first-order fast mode, when P² > 4M.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub approximate_fast_mode: Option<EpicyclicModeOutput>,
    /// The book's first-order slow mode, when P² > 4M.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub approximate_slow_mode: Option<EpicyclicModeOutput>,
    /// McCoy's dynamic stability criterion.
    pub dynamically_stable: bool,
}

impl From<LinearStability> for LinearStabilityOutput {
    fn from(s: LinearStability) -> Self {
        let approximate = s.approximate_modes().ok();
        Self {
            spin_term: s.spin_term,
            overturning_term: s.overturning_term,
            damping_term: s.damping_term,
            magnus_lift_term: s.magnus_lift_term,
            gyroscopic_stability: s.gyroscopic_stability,
            dynamic_stability: s.dynamic_stability,
            fast_mode: s.fast_mode.into(),
            slow_mode: s.slow_mode.into(),
            approximate_fast_mode: approximate.map(|(f, _)| f.into()),
            approximate_slow_mode: approximate.map(|(_, sl)| sl.into()),
            dynamically_stable: s.is_dynamically_stable(),
        }
    }
}

/// The aerodynamic jump, rad.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AerodynamicJumpOutput {
    /// Vertical deflection, rad (positive up).
    pub vertical: f64,
    /// Horizontal deflection, rad (positive right).
    pub horizontal: f64,
}

impl From<AerodynamicJump> for AerodynamicJumpOutput {
    fn from(j: AerodynamicJump) -> Self {
        Self {
            vertical: j.vertical.radians(),
            horizontal: j.horizontal.radians(),
        }
    }
}

/// The drag estimate at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragComponentsOutput {
    /// Mach number.
    pub mach: f64,
    /// Total zero-yaw drag coefficient.
    pub total: f64,
    /// Head (nose) pressure drag, including the meplat.
    pub head: f64,
    /// Skin-friction drag.
    pub skin_friction: f64,
    /// Rotating-band drag.
    pub rotating_band: f64,
    /// Boattail (or flare) drag.
    pub boattail: f64,
    /// Base drag.
    pub base: f64,
    /// Base pressure over free-stream static pressure.
    pub base_pressure_ratio: f64,
}

impl From<&DragComponents> for DragComponentsOutput {
    fn from(c: &DragComponents) -> Self {
        Self {
            mach: c.mach,
            total: c.total,
            head: c.head,
            skin_friction: c.skin_friction,
            rotating_band: c.rotating_band,
            boattail: c.boattail,
            base: c.base,
            base_pressure_ratio: c.base_pressure_ratio,
        }
    }
}

/// A drag estimate: the components at each Mach number and the warnings.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragEstimateOutput {
    /// The estimate at each requested Mach number.
    pub components: Vec<DragComponentsOutput>,
    /// Warnings: `noseTooShortOrBlunt`, `boattailTooLongOrSteep`, or
    /// `other` for a kind added to the core after this binding.
    pub warnings: Vec<&'static str>,
    /// The open interval of Mach numbers left out, `[min, max]`.
    pub unverified_mach_band: [f64; 2],
}

impl From<&DragEstimate> for DragEstimateOutput {
    fn from(e: &DragEstimate) -> Self {
        Self {
            components: e
                .components()
                .iter()
                .map(DragComponentsOutput::from)
                .collect(),
            warnings: e
                .warnings()
                .iter()
                .map(|w| match w {
                    DragEstimateWarning::NoseTooShortOrBlunt => "noseTooShortOrBlunt",
                    DragEstimateWarning::BoattailTooLongOrSteep => "boattailTooLongOrSteep",
                    _ => "other",
                })
                .collect(),
            unverified_mach_band: {
                let (min, max) = e.unverified_mach_band();
                [min, max]
            },
        }
    }
}

/// A drag table built from a drag estimate, in the shape of the `table`
/// drag model input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragTableOutput {
    /// Always `table`.
    pub kind: &'static str,
    /// The `[mach, dragCoefficient]` points.
    pub points: Vec<(f64, f64)>,
    /// `monotoneCubic` or `linear`.
    pub interpolation: &'static str,
}
