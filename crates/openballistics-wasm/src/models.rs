// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Closed sets of the core's drag, atmosphere and wind models, so that one
//! concrete [`Shot`](openballistics::trajectory::Shot) type serves every
//! input. Each enum forwards every trait method unchanged to the model it
//! holds.

use openballistics::Error;
use openballistics::atmosphere::{
    Air, ArmyStandardMetro, Atmosphere, SiteAtmosphere, StandardAtmosphere, UniformAtmosphere,
};
use openballistics::drag::{
    ConstantDrag, DragModel, DragTable, G1Drag, G2Drag, G5Drag, G6Drag, G7Drag, G8Drag,
    IngallsDrag, SmallSphereDrag,
};
use openballistics::trajectory::{
    HeightProfileWind, RangeSegmentedWind, Wind, WindModel, WindRate,
};
use openballistics::units::{Length, Velocity};

/// One of the core's drag models.
#[derive(Debug, Clone, PartialEq)]
pub enum AnyDrag {
    /// A tabulated drag curve.
    Table(DragTable),
    /// A constant drag coefficient.
    Constant(ConstantDrag),
    /// The G1 standard drag function.
    G1(G1Drag),
    /// The G2 standard drag function.
    G2(G2Drag),
    /// The G5 standard drag function.
    G5(G5Drag),
    /// The G6 standard drag function.
    G6(G6Drag),
    /// The G7 standard drag function.
    G7(G7Drag),
    /// The G8 standard drag function.
    G8(G8Drag),
    /// The Ingalls drag function.
    Ingalls(IngallsDrag),
    /// Miller's small-sphere drag function.
    SmallSphere(SmallSphereDrag),
}

impl DragModel for AnyDrag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        match self {
            Self::Table(m) => m.drag_coefficient(mach),
            Self::Constant(m) => m.drag_coefficient(mach),
            Self::G1(m) => m.drag_coefficient(mach),
            Self::G2(m) => m.drag_coefficient(mach),
            Self::G5(m) => m.drag_coefficient(mach),
            Self::G6(m) => m.drag_coefficient(mach),
            Self::G7(m) => m.drag_coefficient(mach),
            Self::G8(m) => m.drag_coefficient(mach),
            Self::Ingalls(m) => m.drag_coefficient(mach),
            Self::SmallSphere(m) => m.drag_coefficient(mach),
        }
    }

    fn mach_range(&self) -> (f64, f64) {
        match self {
            Self::Table(m) => m.mach_range(),
            Self::Constant(m) => m.mach_range(),
            Self::G1(m) => m.mach_range(),
            Self::G2(m) => m.mach_range(),
            Self::G5(m) => m.mach_range(),
            Self::G6(m) => m.mach_range(),
            Self::G7(m) => m.mach_range(),
            Self::G8(m) => m.mach_range(),
            Self::Ingalls(m) => m.mach_range(),
            Self::SmallSphere(m) => m.mach_range(),
        }
    }
}

/// One of the core's atmosphere models.
#[derive(Debug, Clone, PartialEq)]
pub enum AnyAtmosphere {
    /// U.S. Standard Atmosphere, 1976.
    Standard(StandardAtmosphere),
    /// Site atmosphere from measured conditions.
    Site(SiteAtmosphere),
    /// Army Standard Metro.
    ArmyStandardMetro(ArmyStandardMetro),
    /// Uniform atmosphere.
    Uniform(UniformAtmosphere),
}

impl Atmosphere for AnyAtmosphere {
    fn air_at(&self, altitude: Length) -> Result<Air, Error> {
        match self {
            Self::Standard(a) => a.air_at(altitude),
            Self::Site(a) => a.air_at(altitude),
            Self::ArmyStandardMetro(a) => a.air_at(altitude),
            Self::Uniform(a) => a.air_at(altitude),
        }
    }
}

/// One of the core's wind models.
#[derive(Debug, Clone, PartialEq)]
pub enum AnyWind {
    /// A constant wind.
    Constant(Wind),
    /// A wind that is constant over intervals of range.
    RangeSegmented(RangeSegmentedWind),
    /// A wind that varies linearly with height between points.
    HeightProfile(HeightProfileWind),
}

impl WindModel for AnyWind {
    fn wind_at(&self, horizontal_range: Length, height: Length) -> Result<Wind, Error> {
        match self {
            Self::Constant(w) => w.wind_at(horizontal_range, height),
            Self::RangeSegmented(w) => w.wind_at(horizontal_range, height),
            Self::HeightProfile(w) => w.wind_at(horizontal_range, height),
        }
    }

    fn wind_rate(
        &self,
        horizontal_range: Length,
        height: Length,
        horizontal_velocity: Velocity,
        vertical_velocity: Velocity,
    ) -> Result<WindRate, Error> {
        match self {
            Self::Constant(w) => w.wind_rate(
                horizontal_range,
                height,
                horizontal_velocity,
                vertical_velocity,
            ),
            Self::RangeSegmented(w) => w.wind_rate(
                horizontal_range,
                height,
                horizontal_velocity,
                vertical_velocity,
            ),
            Self::HeightProfile(w) => w.wind_rate(
                horizontal_range,
                height,
                horizontal_velocity,
                vertical_velocity,
            ),
        }
    }

    fn next_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        match self {
            Self::Constant(w) => w.next_discontinuity(horizontal_range),
            Self::RangeSegmented(w) => w.next_discontinuity(horizontal_range),
            Self::HeightProfile(w) => w.next_discontinuity(horizontal_range),
        }
    }

    fn previous_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        match self {
            Self::Constant(w) => w.previous_discontinuity(horizontal_range),
            Self::RangeSegmented(w) => w.previous_discontinuity(horizontal_range),
            Self::HeightProfile(w) => w.previous_discontinuity(horizontal_range),
        }
    }
}
