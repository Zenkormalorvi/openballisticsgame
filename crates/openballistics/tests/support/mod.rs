// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(dead_code, clippy::unwrap_used, clippy::indexing_slicing)]

//! Data for the .308 in, 168 grain Sierra International bullet used in the
//! worked examples of R. L. McCoy, *Modern Exterior Ballistics*: physical
//! properties from Table 9.2 (p. 194) and the zero-yaw aerodynamic
//! coefficients of the Ch. 9 Appendix A tables (pp. 217–218), each with its
//! own Mach grid. The individual numbers are the book's; they are used here
//! only as test inputs.

use openballistics::drag::{DragTable, Interpolation};
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::units::{Length, Mass, MomentOfInertia};

/// Zero-yaw drag coefficient C_D0 (Appendix A).
pub const DRAG: [(f64, f64); 15] = [
    (0.0, 0.140),
    (0.8, 0.140),
    (0.85, 0.142),
    (0.90, 0.160),
    (0.95, 0.240),
    (1.00, 0.430),
    (1.05, 0.449),
    (1.1, 0.447),
    (1.2, 0.434),
    (1.4, 0.410),
    (1.6, 0.385),
    (1.8, 0.365),
    (2.0, 0.350),
    (2.2, 0.339),
    (2.5, 0.320),
];

/// Spin damping moment coefficient C_lp (Appendix A).
pub const SPIN_DAMPING: [(f64, f64); 16] = [
    (0.0, -0.0150),
    (0.5, -0.0125),
    (0.8, -0.0108),
    (0.85, -0.0107),
    (0.90, -0.0105),
    (0.95, -0.0103),
    (1.00, -0.0100),
    (1.05, -0.0099),
    (1.1, -0.0098),
    (1.2, -0.0095),
    (1.4, -0.0088),
    (1.6, -0.0083),
    (1.8, -0.0080),
    (2.0, -0.0075),
    (2.2, -0.0073),
    (2.5, -0.0068),
];

/// Lift force coefficient C_Lα (Appendix A).
pub const LIFT_FORCE: [(f64, f64); 16] = [
    (0.0, 1.75),
    (0.5, 1.63),
    (0.8, 1.45),
    (0.85, 1.40),
    (0.90, 1.35),
    (0.95, 1.30),
    (1.0, 1.35),
    (1.05, 1.55),
    (1.1, 1.70),
    (1.2, 1.90),
    (1.4, 2.15),
    (1.6, 2.32),
    (1.8, 2.45),
    (2.0, 2.58),
    (2.2, 2.68),
    (2.5, 2.85),
];

/// Zero-yaw overturning moment coefficient C_Mα0 (Appendix A).
pub const OVERTURNING_MOMENT: [(f64, f64); 16] = [
    (0.0, 3.05),
    (0.5, 3.26),
    (0.8, 3.38),
    (0.85, 3.40),
    (0.90, 3.43),
    (0.95, 3.45),
    (1.0, 3.24),
    (1.05, 3.17),
    (1.1, 3.15),
    (1.2, 3.12),
    (1.4, 3.06),
    (1.6, 2.98),
    (1.8, 2.88),
    (2.0, 2.79),
    (2.2, 2.69),
    (2.5, 2.56),
];

/// Pitch damping moment coefficient sum C_Mq + C_Mα̇ (Appendix A; the
/// header prints the sum without the dot over α; it is the α̇ term).
pub const PITCH_DAMPING: [(f64, f64); 7] = [
    (0.0, 1.2),
    (1.05, 1.2),
    (1.1, 0.5),
    (1.2, -3.6),
    (1.4, -7.3),
    (1.6, -8.2),
    (2.5, -8.2),
];

/// Zero-yaw Magnus moment coefficient C_Mpα (the α_t² = 0 rows of
/// Appendix A).
pub const MAGNUS_MOMENT: [(f64, f64); 6] = [
    (0.0, -2.6),
    (0.90, -2.6),
    (1.1, -1.35),
    (1.4, -0.51),
    (1.7, -0.33),
    (2.5, -0.33),
];

/// Reference diameter, 0.308 in (Table 9.2).
pub fn diameter() -> Length {
    Length::from_inches(0.308)
}

/// Mass as printed in Tables 9.2 and 12.2: 0.024008 lb (168 gr is exactly
/// 0.024000 lb; the printed value is used to reproduce printed numbers).
pub fn printed_mass() -> Mass {
    Mass::from_pounds(0.024_008)
}

/// Axial moment of inertia, 0.000247 lb·in² (Table 9.2).
pub fn axial_inertia() -> MomentOfInertia {
    MomentOfInertia::from_pound_square_inches(0.000_247)
}

/// Transverse moment of inertia, 0.001838 lb·in² (Table 9.2).
pub fn transverse_inertia() -> MomentOfInertia {
    MomentOfInertia::from_pound_square_inches(0.001_838)
}

/// One turn in 12 in, right hand (the book's examples, p. 231).
pub fn twist() -> Twist {
    Twist::right_hand(Length::from_inches(12.0)).unwrap()
}

fn table(points: &[(f64, f64)]) -> CoefficientTable {
    CoefficientTable::with_interpolation(points, Interpolation::Linear).unwrap()
}

/// The bullet with every Appendix A coefficient table, linearly
/// interpolated (the book gives breakpoints only).
pub fn spin_properties(mass: Mass, twist: Twist) -> SpinProperties {
    SpinProperties::new(
        mass,
        diameter(),
        axial_inertia(),
        transverse_inertia(),
        twist,
    )
    .unwrap()
    .with_spin_damping(table(&SPIN_DAMPING))
    .with_lift_force(table(&LIFT_FORCE))
    .with_overturning_moment(table(&OVERTURNING_MOMENT))
    .with_pitch_damping(table(&PITCH_DAMPING))
    .with_magnus_moment(table(&MAGNUS_MOMENT))
}

/// The Appendix A zero-yaw drag curve as a drag model, linearly
/// interpolated. Used with a form factor of 1 (it is the bullet's own
/// curve).
pub fn drag_table() -> DragTable {
    DragTable::with_interpolation(&DRAG, Interpolation::Linear).unwrap()
}
