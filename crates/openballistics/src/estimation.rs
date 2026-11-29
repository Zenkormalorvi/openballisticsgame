// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Estimation of the zero-yaw drag coefficient from projectile geometry.
//!
//! This is a port of R. L. McCoy's MC DRAG method: R. L. McCoy, *"MC DRAG" –
//! A Computer Program for Estimating the Drag Coefficients of Projectiles*,
//! US Army Ballistic Research Laboratory Technical Report ARBRL-TR-02293,
//! February 1981 (approved for public release). The report's FORTRAN listing
//! (Appendix) defines the method; its body explains the correlations
//! (Eqs. 1–20). This module follows the listing statement by statement,
//! with the same constants and branches, evaluated in `f64`.
//!
//! The total zero-yaw drag coefficient is the sum of five components
//! (report, p. 10):
//!
//! C_D0 = C_DH (head) + C_DSF (skin friction) + C_DRB (rotating band)
//! + C_DBT (boattail) + C_DB (base).
//!
//! # Accuracy and validity
//!
//! The method is an empirical correlation, not a flow solution. The report
//! states its standard deviation against range data (1σ) as about 3 % at
//! supersonic speeds, rising to about 11 % near Mach 0.95, and about 6 % at
//! subsonic speeds (ARBRL-TR-02293, pp. 24 and 31). It is stated valid for
//! Mach numbers 0.5 to 5 and reference diameters 4 to 400 mm (p. 10).
//! Estimates outside these ranges are refused.
//!
//! Assumptions that are part of the method itself:
//!
//! - zero yaw (no yaw-induced drag);
//! - the Reynolds number is that of sea-level air at 15 °C,
//!   Re = 23296.3 · M · L_T · d_REF with d_REF in millimetres
//!   (report Eq. 17), whatever the actual conditions;
//! - a ratio of specific heats γ = 1.4 (the listing's constants 1.4286 =
//!   2/γ, 2.4 = γ + 1, 1.1952 = √(2/γ));
//! - a smooth body of revolution: nose, cylinder, conical boattail (or
//!   flare) and an optional rotating band near the aft end of the cylinder.
//!   Booms and sub-calibre tails are not represented (report, p. 26).
//!
//! The listing also prints two warnings, which [`DragEstimate::warnings`]
//! reports: a nose shorter than one calibre or a meplat wider than half a
//! calibre (the head-drag correlation is least reliable there), and a
//! boattail longer than 1.5 calibres or a base narrower than 0.65 calibre
//! (outside the data behind the base-pressure correlation, p. 22).
//!
//! # Excluded Mach band
//!
//! Just above Mach 1 the listing holds the supersonic head-drag similarity
//! variable at its value at a Mach number 1 + c·τ^1.85 (label 200,
//! statement `SSMC`). The third digit of the printed constant c (0.35x) is
//! illegible in the scanned report, and no reading of it reproduces the
//! report's own published output in that band (its 55 mm example at Mach
//! 1.1 and 1.2), so the head drag there cannot be verified. Estimates at
//! Mach numbers strictly between 1 and
//! [`ProjectileGeometry::unverified_mach_band`]'s upper end are therefore
//! refused with [`Error::DragEstimateMachUnverified`]. Every other value of
//! the method reproduces the report's three published outputs to their
//! printed precision.
//!
//! The band is 1 < M < 1 + 0.37·τ^1.85, with τ = (1 − d_M)/L_N the nose
//! thickness ratio. Its width grows quickly with nose bluntness:
//!
//! | Nose | L_N (cal) | d_M (cal) | τ | Band upper end |
//! |---|---|---|---|---|
//! | Long secant ogive (VLD-like) | 3.2 | 0.05 | 0.297 | 1.039 |
//! | BRL-1 (report, p. 26) | 3.0 | 0 | 0.333 | 1.048 |
//! | 0.30-in match bullet | 2.4 | 0.06 | 0.392 | 1.065 |
//! | 7.62 mm ball-like | 1.9 | 0.1 | 0.474 | 1.093 |
//! | Minuteman model (report, p. 28) | 0.967 | 0.2 | 0.827 | 1.261 |
//! | Round-nose pistol bullet | 0.6 | 0.3 | 1.167 | 1.492 |
//! | Hemisphere | 0.5 | 0 | 2 | 2.334 |
//!
//! [`DragEstimate::drag_table`] refuses to build a table whose points lie
//! on both sides of the band, because the table would then interpolate
//! across it; [`DragEstimate::drag_table_interpolating_unverified_band`]
//! does so explicitly.
//!
//! # Range of the published checks
//!
//! The report states the method valid to Mach 5, and estimates up to 5 are
//! given, but its published outputs end at Mach 4 and the supersonic
//! head-drag fit (Eq. 2) was made over Mach 1 to 4 (p. 13). Values between
//! Mach 4 and 5 are inside the stated range but beyond the published
//! checks.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.

use alloc::vec::Vec;

use crate::drag::{DragTable, Interpolation};
use crate::error::Error;
use crate::units::Length;

/// The 24 Mach numbers at which the report's program evaluates the drag
/// coefficient (the `DATA` statement of the listing, ARBRL-TR-02293,
/// Appendix), in increasing order.
///
/// Use them to reproduce the report's printed tables. For a projectile
/// with a blunt nose, some of them may lie in the
/// [unverified band](ProjectileGeometry::unverified_mach_band) and must be
/// left out.
pub const REPORT_MACH_NUMBERS: [f64; 24] = [
    0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8,
    2.0, 2.2, 2.5, 3.0, 3.5, 4.0,
];

/// Largest nose thickness ratio τ = (1 − d_M)/L_N accepted. The head-drag
/// fit (Eq. 2) was made for thickness ratios below 2 (ARBRL-TR-02293,
/// p. 13), and the report allows a hemispherical nose (L_N = 1/2,
/// d_M = 0, τ = 2) to be run, with a warning (p. 26); blunter noses are
/// refused.
pub const MAX_THICKNESS_RATIO: f64 = 2.0;

/// Lowest Mach number of the method's stated validity range
/// (ARBRL-TR-02293, p. 10).
pub const MIN_MACH: f64 = 0.5;
/// Highest Mach number of the method's stated validity range
/// (ARBRL-TR-02293, p. 10).
pub const MAX_MACH: f64 = 5.0;

/// Smallest reference diameter of the method's stated validity range, mm
/// (ARBRL-TR-02293, p. 10).
const MIN_DIAMETER_MM: f64 = 4.0;
/// Largest reference diameter of the method's stated validity range, mm
/// (ARBRL-TR-02293, p. 10).
const MAX_DIAMETER_MM: f64 = 400.0;

/// Coefficient c of the upper end 1 + c·τ^1.85 of the unverified Mach
/// band. The listing prints c = 0.35x with x illegible; the report's
/// published 55 mm output at Mach 1.1 and 1.2 would need c between 0.3671
/// and 0.3685. 0.37 is above every candidate, so the band covers the
/// region where the listing's held similarity variable applies under any
/// reading.
const UNVERIFIED_BAND_COEFFICIENT: f64 = 0.37;

/// The boundary-layer assumption for the skin-friction estimate
/// (ARBRL-TR-02293, p. 20; the input code `BLC`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum BoundaryLayer {
    /// Laminar on the nose, turbulent on the afterbody (the report's code
    /// `L/T`). The report advises it for smooth projectiles under 20 mm in
    /// diameter.
    LaminarTurbulent,
    /// Turbulent over the whole body (the report's code `T/T`). The report
    /// advises it for larger shell.
    TurbulentTurbulent,
}

/// The geometry of a projectile, as the drag estimator describes it
/// (ARBRL-TR-02293, input description, p. 25).
///
/// All lengths except the reference diameter are in calibres (multiples of
/// the reference diameter). The body is a nose (cone, tangent ogive or
/// secant ogive, optionally truncated by a flat meplat), a cylinder, and an
/// optional conical boattail (or flare), with an optional rotating band.
///
/// By default there is no boattail (base diameter 1 calibre), no meplat
/// and no rotating band (band diameter 1 calibre).
///
/// # Example
///
/// The report's 5.56 mm BRL-1 projectile (ARBRL-TR-02293, pp. 26–27):
///
/// ```
/// use openballistics::estimation::{BoundaryLayer, ProjectileGeometry, estimate_drag};
/// use openballistics::units::Length;
///
/// let geometry = ProjectileGeometry::new(
///     Length::from_millimeters(5.69),
///     5.48,
///     3.0,
///     0.5,
///     BoundaryLayer::LaminarTurbulent,
/// )?
/// .with_boattail(1.0, 0.754)?;
/// let estimate = estimate_drag(&geometry, &[2.0])?;
/// let c = estimate.components()[0];
/// // The report prints C_D0 = .242 at Mach 2 (Fig. 26).
/// assert!((c.total - 0.242).abs() <= 0.0005);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "ProjectileGeometryData", into = "ProjectileGeometryData")
)]
pub struct ProjectileGeometry {
    reference_diameter: Length,
    total_length: f64,
    nose_length: f64,
    headshape: f64,
    boattail_length: f64,
    base_diameter: f64,
    meplat_diameter: f64,
    band_diameter: f64,
    boundary_layer: BoundaryLayer,
}

fn invalid(parameter: &'static str, value: f64, expected: &'static str) -> Error {
    Error::InvalidParameter {
        parameter,
        value,
        expected,
    }
}

impl ProjectileGeometry {
    /// A projectile with the given reference diameter, total length, nose
    /// length and headshape parameter, with no boattail, meplat or band.
    ///
    /// - `reference_diameter`: 4 mm to 400 mm (the method's validity range,
    ///   ARBRL-TR-02293, p. 10).
    /// - `total_length` L_T, calibres: finite, at least the nose length.
    /// - `nose_length` L_N, calibres: finite and positive. For a nose with
    ///   a meplat this is the actual (truncated) length.
    ///   [`estimate_drag`] also requires the nose thickness ratio
    ///   (1 − d_M)/L_N to be at most [`MAX_THICKNESS_RATIO`] (2, a
    ///   hemisphere); it is checked there because it also depends on the
    ///   meplat diameter.
    /// - `headshape` R_T/R: the radius of the tangent ogive of the same
    ///   length divided by the actual ogive radius; 0 for a cone, 1 for a
    ///   tangent ogive, between for secant ogives, which is the range the
    ///   report defines (p. 13). R_T = L̂_N² + 1/4 calibres, where L̂_N is
    ///   the nose length extended to a sharp point (Eq. 20).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if a value is outside its range.
    pub fn new(
        reference_diameter: Length,
        total_length: f64,
        nose_length: f64,
        headshape: f64,
        boundary_layer: BoundaryLayer,
    ) -> Result<Self, Error> {
        let mm = reference_diameter.millimeters();
        if !(mm.is_finite() && (MIN_DIAMETER_MM..=MAX_DIAMETER_MM).contains(&mm)) {
            return Err(invalid(
                "reference diameter",
                reference_diameter.meters(),
                "a reference diameter from 0.004 m to 0.4 m (4 mm to 400 mm, the drag estimator's validity range)",
            ));
        }
        if !(nose_length.is_finite() && nose_length > 0.0) {
            return Err(invalid(
                "nose length",
                nose_length,
                "a finite, positive nose length (calibres)",
            ));
        }
        if !(total_length.is_finite() && total_length >= nose_length) {
            return Err(invalid(
                "total length",
                total_length,
                "a finite total length (calibres) at least the nose length",
            ));
        }
        if !(headshape.is_finite() && (0.0..=1.0).contains(&headshape)) {
            return Err(invalid(
                "headshape parameter",
                headshape,
                "a headshape parameter R_T/R from 0 (cone) to 1 (tangent ogive)",
            ));
        }
        Ok(Self {
            reference_diameter,
            total_length,
            nose_length,
            headshape,
            boattail_length: 0.0,
            base_diameter: 1.0,
            meplat_diameter: 0.0,
            band_diameter: 1.0,
            boundary_layer,
        })
    }

    /// Adds a conical boattail (base diameter below 1 calibre) or flare
    /// (base diameter above 1 calibre).
    ///
    /// - `length` L_BT, calibres: positive, and at most the length left
    ///   behind the nose (L_T − L_N).
    /// - `base_diameter` d_B, calibres: finite and positive.
    ///
    /// A length of exactly 0 with a base diameter of exactly 1 means no
    /// boattail and is accepted (it is how a body without one is
    /// described, ARBRL-TR-02293, p. 26); any other zero-length boattail is
    /// refused.
    ///
    /// The base-pressure correlation rests on data with boattails up to
    /// 1.5 calibres and base diameters down to 0.65 calibre (p. 22);
    /// outside that the estimate carries
    /// [`DragEstimateWarning::BoattailTooLongOrSteep`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if a value is outside its range.
    pub fn with_boattail(mut self, length: f64, base_diameter: f64) -> Result<Self, Error> {
        #[allow(clippy::float_cmp)]
        let none = length == 0.0 && base_diameter == 1.0;
        if none {
            self.boattail_length = 0.0;
            self.base_diameter = 1.0;
            return Ok(self);
        }
        if !(length.is_finite() && length > 0.0 && length <= self.total_length - self.nose_length) {
            return Err(invalid(
                "boattail length",
                length,
                "a positive boattail length (calibres) no longer than the total length minus the nose length",
            ));
        }
        if !(base_diameter.is_finite() && base_diameter > 0.0) {
            return Err(invalid(
                "base diameter",
                base_diameter,
                "a finite, positive base diameter (calibres)",
            ));
        }
        self.boattail_length = length;
        self.base_diameter = base_diameter;
        Ok(self)
    }

    /// Sets the meplat (flat nose tip) diameter d_M, in calibres: at least 0
    /// and less than 1.
    ///
    /// A meplat wider than 0.5 calibre gives
    /// [`DragEstimateWarning::NoseTooShortOrBlunt`].
    /// [`estimate_drag`] refuses a nose thickness ratio (1 − d_M)/L_N above
    /// [`MAX_THICKNESS_RATIO`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is outside its range.
    pub fn with_meplat_diameter(mut self, diameter: f64) -> Result<Self, Error> {
        if !(diameter.is_finite() && (0.0..1.0).contains(&diameter)) {
            return Err(invalid(
                "meplat diameter",
                diameter,
                "a meplat diameter of at least 0 and less than 1 calibre",
            ));
        }
        self.meplat_diameter = diameter;
        Ok(self)
    }

    /// Sets the rotating-band diameter d_RB, in calibres: finite and at
    /// least 1 (1 means no band). The band is assumed to sit near the aft
    /// end of the cylinder (p. 18).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the value is outside its range.
    pub fn with_band_diameter(mut self, diameter: f64) -> Result<Self, Error> {
        if !(diameter.is_finite() && diameter >= 1.0) {
            return Err(invalid(
                "band diameter",
                diameter,
                "a finite band diameter of at least 1 calibre",
            ));
        }
        self.band_diameter = diameter;
        Ok(self)
    }

    /// The reference diameter.
    #[must_use]
    pub fn reference_diameter(&self) -> Length {
        self.reference_diameter
    }

    /// The total length L_T, calibres.
    #[must_use]
    pub fn total_length(&self) -> f64 {
        self.total_length
    }

    /// The nose length L_N, calibres.
    #[must_use]
    pub fn nose_length(&self) -> f64 {
        self.nose_length
    }

    /// The headshape parameter R_T/R.
    #[must_use]
    pub fn headshape(&self) -> f64 {
        self.headshape
    }

    /// The boattail length L_BT, calibres (0 without a boattail).
    #[must_use]
    pub fn boattail_length(&self) -> f64 {
        self.boattail_length
    }

    /// The base diameter d_B, calibres (1 without a boattail).
    #[must_use]
    pub fn base_diameter(&self) -> f64 {
        self.base_diameter
    }

    /// The meplat diameter d_M, calibres.
    #[must_use]
    pub fn meplat_diameter(&self) -> f64 {
        self.meplat_diameter
    }

    /// The rotating-band diameter d_RB, calibres.
    #[must_use]
    pub fn band_diameter(&self) -> f64 {
        self.band_diameter
    }

    /// The boundary-layer assumption.
    #[must_use]
    pub fn boundary_layer(&self) -> BoundaryLayer {
        self.boundary_layer
    }

    /// The nose thickness ratio τ = (1 − d_M)/L_N (ARBRL-TR-02293, Eq. 3;
    /// listing statement `TA`).
    fn thickness_ratio(&self) -> f64 {
        (1.0 - self.meplat_diameter) / self.nose_length
    }

    /// The open interval of Mach numbers, (1, 1 + 0.37·τ^1.85), where
    /// [`estimate_drag`] refuses to estimate because the method's
    /// supersonic head drag there could not be verified against the
    /// report (see the [module documentation](self)). τ is the nose
    /// thickness ratio (1 − d_M)/L_N.
    #[must_use]
    pub fn unverified_mach_band(&self) -> (f64, f64) {
        let upper = 1.0 + UNVERIFIED_BAND_COEFFICIENT * libm::pow(self.thickness_ratio(), 1.85);
        (1.0, upper)
    }

    /// The warnings the report's program prints for this geometry
    /// (listing, labels 698 and 699; report p. 26).
    fn warnings(&self) -> Vec<DragEstimateWarning> {
        let mut warnings = Vec::new();
        if self.nose_length < 1.0 || self.meplat_diameter > 0.5 {
            warnings.push(DragEstimateWarning::NoseTooShortOrBlunt);
        }
        if self.boattail_length > 1.5 || self.base_diameter < 0.65 {
            warnings.push(DragEstimateWarning::BoattailTooLongOrSteep);
        }
        warnings
    }
}

/// Serialized form of a [`ProjectileGeometry`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct ProjectileGeometryData {
    reference_diameter: Length,
    total_length: f64,
    nose_length: f64,
    headshape: f64,
    boattail_length: f64,
    base_diameter: f64,
    meplat_diameter: f64,
    band_diameter: f64,
    boundary_layer: BoundaryLayer,
}

#[cfg(feature = "serde")]
impl TryFrom<ProjectileGeometryData> for ProjectileGeometry {
    type Error = Error;
    fn try_from(data: ProjectileGeometryData) -> Result<Self, Error> {
        let mut geometry = Self::new(
            data.reference_diameter,
            data.total_length,
            data.nose_length,
            data.headshape,
            data.boundary_layer,
        )?
        .with_meplat_diameter(data.meplat_diameter)?
        .with_band_diameter(data.band_diameter)?;
        // A boattail length of 0 with base diameter 1 is "no boattail".
        geometry = geometry.with_boattail(data.boattail_length, data.base_diameter)?;
        Ok(geometry)
    }
}

#[cfg(feature = "serde")]
impl From<ProjectileGeometry> for ProjectileGeometryData {
    fn from(g: ProjectileGeometry) -> Self {
        Self {
            reference_diameter: g.reference_diameter,
            total_length: g.total_length,
            nose_length: g.nose_length,
            headshape: g.headshape,
            boattail_length: g.boattail_length,
            base_diameter: g.base_diameter,
            meplat_diameter: g.meplat_diameter,
            band_diameter: g.band_diameter,
            boundary_layer: g.boundary_layer,
        }
    }
}

/// A condition under which the report's program warns that part of the
/// estimate is less reliable (listing, FORMATs 1512 and 1513; report
/// p. 26). The estimate is still computed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum DragEstimateWarning {
    /// The nose is shorter than 1 calibre or the meplat is wider than 0.5
    /// calibre: check the head drag.
    NoseTooShortOrBlunt,
    /// The boattail is longer than 1.5 calibres or the base is narrower
    /// than 0.65 calibre: check the boattail drag.
    BoattailTooLongOrSteep,
}

/// The drag estimate at one Mach number, with its components.
///
/// All coefficients are referred to the area of a circle of the reference
/// diameter. `total` is the sum `head + skin_friction + rotating_band +
/// boattail + base`, added in that order as in the report's listing
/// (label 305).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct DragComponents {
    /// The Mach number.
    pub mach: f64,
    /// Total zero-yaw drag coefficient C_D0 (the report's `CD0`).
    pub total: f64,
    /// Head (nose) pressure drag C_DH, including the meplat (`CDH`).
    pub head: f64,
    /// Skin-friction drag C_DSF (`CDSF`).
    pub skin_friction: f64,
    /// Rotating-band drag C_DRB (`CDBND`).
    pub rotating_band: f64,
    /// Boattail (or flare) pressure drag C_DBT (`CDBT`).
    pub boattail: f64,
    /// Base drag C_DB (`CDB`).
    pub base: f64,
    /// Ratio of base pressure to free-stream static pressure p_B/p_∞
    /// (`PB/P1`). The report notes that it can become negative, which is
    /// physically impossible, for a steep flare at high Mach number (p. 29).
    pub base_pressure_ratio: f64,
}

/// Drag coefficients estimated from geometry by [`estimate_drag`].
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct DragEstimate {
    components: Vec<DragComponents>,
    warnings: Vec<DragEstimateWarning>,
    unverified_mach_band: (f64, f64),
}

impl DragEstimate {
    /// The estimate at each requested Mach number, in the order requested.
    #[must_use]
    pub fn components(&self) -> &[DragComponents] {
        &self.components
    }

    /// The report program's warnings for the geometry, if any.
    #[must_use]
    pub fn warnings(&self) -> &[DragEstimateWarning] {
        &self.warnings
    }

    /// The open interval of Mach numbers, (1, 1 + 0.37·τ^1.85), that the
    /// estimate leaves out (see
    /// [`ProjectileGeometry::unverified_mach_band`]).
    #[must_use]
    pub fn unverified_mach_band(&self) -> (f64, f64) {
        self.unverified_mach_band
    }

    /// The total drag coefficients as a drag table, to drive a trajectory.
    ///
    /// The table holds exactly the estimated points and interpolates
    /// between them with `interpolation`; it covers only the Mach numbers
    /// estimated (use points dense enough to follow the transonic rise).
    /// The estimate's own uncertainty (1σ about 3 % supersonic, up to 11 %
    /// transonic, 6 % subsonic) carries straight into the computed
    /// trajectory.
    ///
    /// The points must all lie on one side of the
    /// [unverified band](Self::unverified_mach_band): at or below Mach 1, or
    /// at or above its upper end. A table with points on both sides would
    /// fill the band by interpolation rather than by the method; use
    /// [`Self::drag_table_interpolating_unverified_band`] to accept that
    /// explicitly.
    ///
    /// # Errors
    ///
    /// - [`Error::DragTableSpansUnverifiedBand`] if the points lie on both
    ///   sides of the unverified band.
    /// - [`Error::InvalidDragTable`] unless the Mach numbers were requested
    ///   in strictly increasing order and there are at least two, or if a
    ///   total drag coefficient is negative.
    pub fn drag_table(&self, interpolation: Interpolation) -> Result<DragTable, Error> {
        let (min, max) = self.unverified_mach_band;
        let below = self.components.iter().any(|c| c.mach <= min);
        let above = self.components.iter().any(|c| c.mach >= max);
        if below && above {
            return Err(Error::DragTableSpansUnverifiedBand { min, max });
        }
        self.drag_table_interpolating_unverified_band(interpolation)
    }

    /// The total drag coefficients as a drag table, interpolating across
    /// the [unverified band](Self::unverified_mach_band) if the points lie
    /// on both sides of it.
    ///
    /// Inside the band the table's values come from interpolation between
    /// the nearest estimated points (at or below Mach 1 and at or above
    /// 1 + 0.37·τ^1.85), not from the method. The band ends near Mach 1.04
    /// for slender pointed noses but reaches 1.26 for a 0.8-calibre-thick
    /// nose and 2.33 for a hemisphere (see the
    /// [module documentation](self)), and the drag there includes the
    /// transonic peak, so the interpolated values can differ from the true
    /// drag by much more than the method's stated uncertainty.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidDragTable`] unless the Mach numbers were
    /// requested in strictly increasing order and there are at least two,
    /// or if a total drag coefficient is negative.
    pub fn drag_table_interpolating_unverified_band(
        &self,
        interpolation: Interpolation,
    ) -> Result<DragTable, Error> {
        let points: Vec<(f64, f64)> = self.components.iter().map(|c| (c.mach, c.total)).collect();
        DragTable::with_interpolation(&points, interpolation)
    }
}

/// Estimates the zero-yaw drag coefficient and its components at each of
/// the given Mach numbers, by McCoy's MC DRAG method (ARBRL-TR-02293).
///
/// The method is evaluated independently at each Mach number (no quantity
/// depends on neighbouring points), so any Mach numbers in its validity
/// range 0.5 to 5 may be requested, in any order. The report's own list is
/// [`REPORT_MACH_NUMBERS`].
///
/// The report's published checks end at Mach 4 and its supersonic
/// head-drag fit covers Mach 1 to 4 (p. 13): estimates between Mach 4 and
/// 5 are inside the stated range but beyond those checks.
///
/// Method: closed-form correlations, evaluated exactly as the report's
/// listing gives them. The floating-point error is of order 1e-15
/// relative, negligible beside the method's stated 1σ uncertainty of about
/// 3 % (supersonic) to 11 % (near Mach 0.95).
///
/// # Errors
///
/// - [`Error::InvalidParameter`] if `mach_numbers` is empty or a Mach
///   number is not finite or outside 0.5 to 5; if the nose thickness ratio
///   (1 − d_M)/L_N exceeds [`MAX_THICKNESS_RATIO`]; or if the Reynolds
///   number of the skin-friction formulas, 23296.3·M·L_T·d_REF (d_REF in
///   mm, Eq. 17), is not above [`MIN_REYNOLDS_NUMBER`] at a requested
///   Mach number.
/// - [`Error::DragEstimateMachUnverified`] for a Mach number inside
///   [`ProjectileGeometry::unverified_mach_band`].
pub fn estimate_drag(
    geometry: &ProjectileGeometry,
    mach_numbers: &[f64],
) -> Result<DragEstimate, Error> {
    if mach_numbers.is_empty() {
        return Err(invalid(
            "Mach numbers",
            0.0,
            "at least one Mach number from 0.5 to 5",
        ));
    }
    let tau = geometry.thickness_ratio();
    if !(tau.is_finite() && tau <= MAX_THICKNESS_RATIO) {
        return Err(invalid(
            "nose thickness ratio (1 − meplat diameter)/nose length",
            tau,
            "a thickness ratio of at most 2 (the head-drag fit covers thickness ratios below 2, ARBRL-TR-02293 p. 13; a hemisphere, 2, is the bluntest nose the report allows)",
        ));
    }
    let (band_low, band_high) = geometry.unverified_mach_band();
    let components = mach_numbers
        .iter()
        .map(|&mach| {
            if !(mach.is_finite() && (MIN_MACH..=MAX_MACH).contains(&mach)) {
                return Err(invalid(
                    "Mach number",
                    mach,
                    "a Mach number from 0.5 to 5 (the drag estimator's validity range)",
                ));
            }
            if mach > band_low && mach < band_high {
                return Err(Error::DragEstimateMachUnverified {
                    mach,
                    min: band_low,
                    max: band_high,
                });
            }
            let reynolds = reynolds_number(geometry, mach);
            if !(reynolds.is_finite() && reynolds > MIN_REYNOLDS_NUMBER) {
                return Err(invalid(
                    "Reynolds number",
                    reynolds,
                    "a Reynolds number 23296.3·M·L_T·d_REF (d_REF in mm, ARBRL-TR-02293 Eq. 17) above 1e4; increase the total length",
                ));
            }
            let c = components_at(geometry, mach);
            let all_finite = [
                c.total,
                c.head,
                c.skin_friction,
                c.rotating_band,
                c.boattail,
                c.base,
                c.base_pressure_ratio,
            ]
            .iter()
            .all(|v| v.is_finite());
            if !all_finite {
                return Err(invalid(
                    "projectile geometry",
                    c.total,
                    "a geometry for which every drag component is finite",
                ));
            }
            Ok(c)
        })
        .collect::<Result<Vec<_>, Error>>()?;
    Ok(DragEstimate {
        components,
        warnings: geometry.warnings(),
        unverified_mach_band: (band_low, band_high),
    })
}

/// Smallest Reynolds number (on total length) accepted by
/// [`estimate_drag`], exclusive.
///
/// The skin-friction formulas divide by (log₁₀ Re)^2.58 (Eq. 13) and by
/// √Re (Eq. 12), so they diverge as Re → 1 and are undefined below it;
/// both are flat-plate boundary-layer correlations meant for developed
/// boundary layers (Schlichting, cited by the report on p. 19). 1e4 is far
/// below any body the method's diameter and length ranges describe (a
/// 4 mm, 1-calibre body at Mach 0.5 has Re ≈ 4.7e4) and well above the
/// singularity; anything smaller means a degenerate geometry.
pub const MIN_REYNOLDS_NUMBER: f64 = 1e4;

/// The Reynolds number on total length (Eq. 17; listing statement `RE`).
fn reynolds_number(g: &ProjectileGeometry, mach: f64) -> f64 {
    23296.3 * mach * g.total_length * g.reference_diameter.millimeters()
}

/// The listing's computation at one Mach number (the body of `DO 300`,
/// then the sum at label 305). Variable names in comments are the
/// listing's.
///
/// The listing's rounded constants (.4343 for 1/ln 10, 1.5708 for π/2,
/// 3.1416 for π, 1.2732 for 4/π, .333 for 1/3, 1.4286 for 2/γ) are kept
/// as printed: they are part of the method's definition, and its published
/// outputs were computed with them. Their rounding changes C_D0 by less
/// than 1e-4 relative, far below the method's stated uncertainty.
#[allow(clippy::approx_constant)]
fn components_at(g: &ProjectileGeometry, mach: f64) -> DragComponents {
    use libm::{exp, log, pow, sqrt};

    let lt = g.total_length;
    let ln = g.nose_length;
    let rtr = g.headshape;
    let lbt = g.boattail_length;
    let db = g.base_diameter;
    let dm = g.meplat_diameter;
    let dbnd = g.band_diameter;

    // TA: nose thickness ratio (Eq. 3).
    let ta = (1.0 - dm) / ln;
    let m2 = mach * mach;

    // Skin friction (Eqs. 11–17).
    // RE: Reynolds number on total length, sea level at 15 °C, d in mm
    // (Eq. 17).
    let re = reynolds_number(g, mach);
    // RET = log10(RE), with the listing's constant .4343 for 1/ln 10.
    let ret = 0.4343 * log(re);
    // CFT: turbulent flat-plate skin friction (Eq. 13).
    let cft = (0.455 / pow(ret, 2.58)) * pow(1.0 + 0.21 * m2, -0.32);
    // SWN: nose wetted area, calibres² (Eq. 14; listing constants .333 for
    // 1/3, .02 for 1/50, 1.5708 for π/2).
    let dum = 1.0 + (0.333 + 0.02 / (ln * ln)) * rtr;
    let swn = 1.5708 * ln * dum * (1.0 + 1.0 / (8.0 * (ln * ln)));
    // SWCYL: afterbody wetted area (Eq. 15; 3.1416 for π).
    let swcyl = 3.1416 * (lt - ln);
    let sw = swn + swcyl;
    // CFL: laminar (Eq. 12) for L/T; turbulent for T/T.
    let cfl = match g.boundary_layer {
        BoundaryLayer::LaminarTurbulent => (1.328 / sqrt(re)) * pow(1.0 + 0.12 * m2, -0.12),
        BoundaryLayer::TurbulentTurbulent => cft,
    };
    // CDSF: Eq. 11 (1.2732 for 4/π) for each layer, weighted by wetted area
    // with the nose laminar and the afterbody turbulent (listing; the body
    // gives no formula for the weighting, p. 20).
    let cdsfl = 1.2732 * sw * cfl;
    let cdsft = 1.2732 * sw * cft;
    let skin_friction = (cdsfl * swn + cdsft * swcyl) / sw;

    // CHI: transonic similarity variable (M² − 1)/((γ + 1) M²), γ = 1.4
    // (Eq. 8).
    let chi = (m2 - 1.0) / (2.4 * m2);
    // PTP: ratio of stagnation to free-stream static pressure, isentropic
    // below Mach 1 and behind a normal shock above (listing).
    let ptp = if mach <= 1.0 {
        pow(1.0 + 0.2 * m2, 3.5)
    } else {
        pow(1.2 * m2, 3.5) * pow(6.0 / (7.0 * m2 - 1.0), 2.5)
    };
    // CMEP: (π/4) d_M² C_ps, with C_ps = (PTP − 1)/(γM²/2) and the listing's
    // 1.122 = (π/4)(2/γ) (Eq. 4).
    let cmep = (1.122 * (ptp - 1.0) * (dm * dm)) / m2;
    // CDHM: meplat drag, K·CMEP with K from the listing (Eq. 4, Fig. 2).
    let cdhm = if mach <= 0.91 {
        0.0
    } else if mach >= 1.41 {
        0.85 * cmep
    } else {
        (0.254 + 2.88 * chi) * cmep
    };

    // Base pressure ratio (Eq. 18 and the Fig. 7 curve, as in the listing):
    // PB2 is the fitted Fig. 7 curve, PB4 the similarity factor of Eq. 18.
    // The listing's exponential uses LN − LT (the whole body behind the
    // nose), not the cylinder alone as printed in Eq. 18; the published
    // outputs confirm the listing.
    let pb2 = if mach < 1.0 {
        1.0 / (1.0 + 0.1875 * m2 + 0.0531 * m2 * m2)
    } else {
        1.0 / (1.0 + 0.2477 * m2 + 0.0345 * m2 * m2)
    };
    let pb4 = (1.0 + 0.09 * m2 * (1.0 - exp(ln - lt))) * (1.0 + 0.25 * m2 * (1.0 - db));
    let base_pressure_ratio = pb2 * pb4;
    // CDB: base drag, 2 d_B² (1 − p_B/p_∞)/(γM²) (Eq. 19; 1.4286 = 2/γ).
    let base = (1.4286 * (1.0 - base_pressure_ratio) * (db * db)) / m2;

    // CDBND: rotating band, the Fig. 6 curve times (d_RB − 1) (listing).
    let rotating_band = if mach < 0.95 {
        pow(mach, 12.5) * (dbnd - 1.0)
    } else {
        (0.21 + 0.28 / m2) * (dbnd - 1.0)
    };

    let (head, boattail) = if mach <= 1.0 {
        // Subsonic and transonic speeds (listing, labels 100–105).
        let boattail = if lbt == 0.0 || mach <= 0.85 {
            0.0
        } else {
            // Transonic boattail: the similarity parameter of Eq. 10 times
            // the listing's Mach-dependent factor 1/(.564 + 1250 CHI²).
            transonic_boattail_parameter(lbt, db) * (1.0 / (0.564 + 1250.0 * chi * chi))
        };
        // XMC: critical Mach number (Eq. 8); transonic head drag above it.
        let xmc = pow(1.0 + 0.552 * pow(ta, 0.8), -0.5);
        let cdht = if mach <= xmc {
            0.0
        } else {
            0.368 * pow(ta, 1.8) + 1.6 * ta * chi
        };
        (cdht + cdhm, boattail)
    } else {
        // Supersonic speeds (listing, labels 200–207).
        let be2 = m2 - 1.0;
        let be = sqrt(be2);
        // ZE: √(M² − 1), held at its value at SSMC below SSMC. Mach numbers
        // where the held value applies are refused by `estimate_drag`
        // (unverified band), so ZE = BE for every Mach number evaluated
        // here; the hold is not reproduced.
        let ze = be;
        // Head drag (Eqs. 2 and 4).
        let c1 = 0.7156 - 0.5313 * rtr + 0.595 * (rtr * rtr);
        let c2 = 0.0796 + 0.0779 * rtr;
        let c3 = 1.587 + 0.049 * rtr;
        let c4 = 0.1122 + 0.1658 * rtr;
        let rz2 = 1.0 / (ze * ze);
        let cdht = (c1 - c2 * (ta * ta)) * rz2 * pow(ta * ze, c3 + c4 * ta);
        let head = cdht + cdhm;

        let boattail = if lbt == 0.0 {
            0.0
        } else if mach <= 1.1 {
            // Label 205: Eq. 10 times the listing's factor (1.774 − 9.3 CHI).
            transonic_boattail_parameter(lbt, db) * (1.774 - 9.3 * chi)
        } else {
            // Label 207: Eq. 9 with A, A_1 and k of p. 17.
            let tb = (1.0 - db) / (2.0 * lbt);
            // BB = k = .85/√(M² − 1).
            let bb = 0.85 / be;
            // AA2, AA1: A_1 = (1 − 3(R_T/R)/(5M)) {5τ/(6√(M²−1)) + (τ/2)²
            // − (.7435/M²)(τM)^1.6}.
            let aa2 = (5.0 * ta) / (6.0 * be) + (0.5 * ta) * (0.5 * ta)
                - (0.7435 / m2) * pow(ta * mach, 1.6);
            let aa1 = (1.0 - (0.6 * rtr) / mach) * aa2;
            // EXL = exp(−√(2/γ) L_CYL / M), 1.1952 = √(2/γ), with the
            // cylinder length L_T − L_N − L_BT.
            let exl = exp((-1.1952 / mach) * (lt - ln - lbt));
            // XXM: [(γ + 1)M⁴ − 4(M² − 1)] tan²β / (2(M² − 1)²).
            let xxm = ((2.4 * m2 * m2 - 4.0 * be2) * (tb * tb)) / (2.0 * be2 * be2);
            // AA = A.
            let aa = aa1 * exl - xxm + (2.0 * tb) / be;
            let rb = 1.0 / bb;
            let exbt = exp(-bb * lbt);
            let aab = 1.0 - exbt + 2.0 * tb * (exbt * (lbt + rb) - rb);
            // C_DBT = [C_DBT] of Eq. 9.
            4.0 * aa * tb * aab * rb
        };
        (head, boattail)
    };

    // Label 305: the listing's order of addition.
    let total = head + skin_friction + rotating_band + boattail + base;
    DragComponents {
        mach,
        total,
        head,
        skin_friction,
        rotating_band,
        boattail,
        base,
        base_pressure_ratio,
    }
}

/// The transonic boattail similarity parameter of Eq. 10,
/// 4 tan²β (1 + ½ tan β) {1 − e^(−2 L_BT) + 2 tan β [e^(−2 L_BT)(L_BT + ½)
/// − ½]}, with tan β = (1 − d_B)/(2 L_BT) (listing, `TB`, `TB23`, `BBT`,
/// and `2.*TB23*BBT`).
fn transonic_boattail_parameter(lbt: f64, db: f64) -> f64 {
    let tb = (1.0 - db) / (2.0 * lbt);
    let tb23 = 2.0 * tb * tb + tb * tb * tb;
    let ebt = libm::exp(-2.0 * lbt);
    let bbt = 1.0 - ebt + 2.0 * tb * ((ebt * (lbt + 0.5)) - 0.5);
    2.0 * tb23 * bbt
}
