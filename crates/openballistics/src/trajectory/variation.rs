// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! A shot with some of its inputs changed, for the fits of
//! [`crate::truing`] and the analyses of [`crate::uncertainty`]. The changed
//! shot borrows the original's drag, atmosphere and wind models and wraps
//! them, so every model tier and every model type is supported; inputs that
//! are not changed give bit-for-bit the original's trajectory.

use alloc::vec::Vec;

use super::{Projectile, Shot};
use crate::atmosphere::{Air, Atmosphere, SiteAtmosphere, SiteConditions};
use crate::drag::{CorrectedDrag, DragModel};
use crate::error::Error;
use crate::trajectory::{Integrator, Wind, WindModel, WindRate};
use crate::units::{Angle, Length, Velocity};

/// The inputs of a shot that a fit or an analysis may change.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Variation {
    pub(crate) muzzle_velocity: Velocity,
    /// Factor applied to every band of the ballistic coefficient.
    pub(crate) ballistic_coefficient_scale: f64,
    /// `(Mach, δ)` corrections of the drag model; empty for none.
    pub(crate) drag_corrections: Vec<(f64, f64)>,
    /// A uniform wind added to the shot's wind model.
    pub(crate) added_wind: Wind,
    /// Site conditions replacing the shot's atmosphere.
    pub(crate) site: Option<SiteConditions>,
    pub(crate) elevation: Angle,
    pub(crate) windage: Angle,
    pub(crate) cant: Angle,
    /// An integrator replacing the shot's.
    pub(crate) integrator: Option<Integrator>,
}

impl Variation {
    /// The shot's own inputs: varying with this changes nothing.
    pub(crate) fn nominal<D, A, W>(shot: &Shot<D, A, W>) -> Self {
        Self {
            muzzle_velocity: shot.muzzle_velocity,
            ballistic_coefficient_scale: 1.0,
            drag_corrections: Vec::new(),
            added_wind: Wind::default(),
            site: None,
            elevation: shot.elevation,
            windage: shot.windage,
            cant: shot.cant,
            integrator: None,
        }
    }
}

/// The atmosphere of a changed shot: the original or a site atmosphere.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum VariedAtmosphere<'s, A> {
    Original(&'s A),
    Site(SiteAtmosphere),
}

impl<A: Atmosphere> Atmosphere for VariedAtmosphere<'_, A> {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        match self {
            Self::Original(a) => a.air_at(altitude),
            Self::Site(a) => a.air_at(altitude),
        }
    }
}

/// The wind of a changed shot: the original wind plus a uniform wind. The
/// added wind is constant, so it adds nothing to the rate of change of the
/// wind and no discontinuity.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct VariedWind<'s, W> {
    original: &'s W,
    added: Wind,
}

impl<W: WindModel> WindModel for VariedWind<'_, W> {
    fn wind_at(&self, horizontal_range: Length, height: Length) -> Result<Wind, Error> {
        let w = self.original.wind_at(horizontal_range, height)?;
        Ok(Wind::new(
            w.downrange + self.added.downrange,
            w.vertical + self.added.vertical,
            w.crossrange + self.added.crossrange,
        ))
    }

    fn wind_rate(
        &self,
        horizontal_range: Length,
        height: Length,
        horizontal_velocity: Velocity,
        vertical_velocity: Velocity,
    ) -> Result<WindRate, Error> {
        self.original.wind_rate(
            horizontal_range,
            height,
            horizontal_velocity,
            vertical_velocity,
        )
    }

    fn next_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        self.original.next_discontinuity(horizontal_range)
    }

    fn previous_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        self.original.previous_discontinuity(horizontal_range)
    }
}

/// A shot changed by a [`Variation`].
pub(crate) type VariedShot<'s, D, A, W> =
    Shot<CorrectedDrag<&'s D>, VariedAtmosphere<'s, A>, VariedWind<'s, W>>;

impl<D: DragModel, A: Atmosphere, W: WindModel> Shot<D, A, W> {
    /// The shot with the inputs of `variation`.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the scaled ballistic
    /// coefficient or the drag corrections are invalid, and any error of
    /// building the site atmosphere.
    pub(crate) fn varied(&self, variation: &Variation) -> Result<VariedShot<'_, D, A, W>, Error> {
        let drag = if variation.drag_corrections.is_empty() {
            CorrectedDrag::unchanged(&self.projectile.drag)
        } else {
            CorrectedDrag::new(&self.projectile.drag, &variation.drag_corrections)?
        };
        // A factor of exactly 1 leaves every value unchanged (x · 1 = x).
        let ballistic_coefficient = self
            .projectile
            .ballistic_coefficient
            .scaled(variation.ballistic_coefficient_scale)?;
        let atmosphere = match variation.site {
            Some(conditions) => VariedAtmosphere::Site(SiteAtmosphere::new(conditions)?),
            None => VariedAtmosphere::Original(&self.atmosphere),
        };
        Ok(Shot {
            projectile: Projectile {
                drag,
                ballistic_coefficient,
                mass: self.projectile.mass,
                spin: self.projectile.spin.clone(),
            },
            atmosphere,
            muzzle_velocity: variation.muzzle_velocity,
            elevation: variation.elevation,
            windage: variation.windage,
            line_of_sight_angle: self.line_of_sight_angle,
            cant: variation.cant,
            sight_height: self.sight_height,
            lateral_sight_offset: self.lateral_sight_offset,
            muzzle_altitude: self.muzzle_altitude,
            wind: VariedWind {
                original: &self.wind,
                added: variation.added_wind,
            },
            gravity: self.gravity,
            integrator: variation.integrator.unwrap_or(self.integrator),
            max_steps: self.max_steps,
            earth_rotation: self.earth_rotation,
            aerodynamic_jump: self.aerodynamic_jump,
            model: self.model,
            yaw_of_repose_limit: self.yaw_of_repose_limit,
        })
    }
}
