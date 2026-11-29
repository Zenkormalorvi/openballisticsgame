// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Physical quantities with explicit units.
//!
//! Every quantity is a newtype over `f64` that stores its value in SI units.
//! Values enter and leave through named constructors and accessors such as
//! [`Length::from_yards`] and [`Length::inches`], so no public signature in
//! this crate carries a bare `f64` with an implied unit.
//!
//! Conversion factors are exact where an exact definition exists. Sources:
//!
//! - NIST Special Publication 811 (2008 edition), *Guide for the Use of the
//!   International System of Units*, Appendix B.8. Inch, foot, yard, mile,
//!   foot per second, mile per hour, grain and the Fahrenheit and Rankine
//!   temperature relations are listed there as exact. The avoirdupois pound is
//!   exactly 0.453 592 37 kg (footnote 22). The pound-force is the pound mass
//!   times standard gravity g_n = 9.806 65 m/s², both exact (footnote 23).
//! - The conventional inch and millimetre of mercury are the rounded factors
//!   tabulated in SP 811 Appendix B.8 (3.386 389 E+03 Pa and
//!   1.333 224 E+02 Pa). They are not exact; their relative rounding is below
//!   2e-7, far smaller than the accuracy of any barometer.
//! - Degree and minute of arc are defined as π/180 rad and π/10 800 rad
//!   (BIPM, *The International System of Units*, 9th edition, Table 8).
//!
//! Constructors accept any `f64`. Functions that consume a quantity validate
//! it (for example a mass must be finite and positive) and return an error
//! when it is out of range.

use core::f64::consts::PI;
use core::ops::{Add, Div, Mul, Neg, Sub};

/// Metres in one international inch (exact).
pub(crate) const METERS_PER_INCH: f64 = 0.0254;
/// Metres in one international foot (exact).
pub(crate) const METERS_PER_FOOT: f64 = 0.3048;
/// Metres in one international yard (exact).
pub(crate) const METERS_PER_YARD: f64 = 0.9144;
/// Metres in one international (statute) mile (exact).
pub(crate) const METERS_PER_MILE: f64 = 1609.344;
/// Kilograms in one avoirdupois pound (exact).
pub(crate) const KILOGRAMS_PER_POUND: f64 = 0.453_592_37;
/// Kilograms in one grain (exact; 6.479 891 E-05 kg).
pub(crate) const KILOGRAMS_PER_GRAIN: f64 = 6.479_891e-5;
/// Metres per second in one mile per hour (exact).
pub(crate) const METERS_PER_SECOND_PER_MPH: f64 = 0.447_04;
/// Pascals in one conventional inch of mercury (SP 811 tabulated, rounded).
pub(crate) const PASCALS_PER_INCH_OF_MERCURY: f64 = 3386.389;
/// Pascals in one conventional millimetre of mercury (SP 811 tabulated, rounded).
pub(crate) const PASCALS_PER_MILLIMETER_OF_MERCURY: f64 = 133.3224;
/// Standard acceleration of gravity g_n in m/s² (exact by definition).
pub const STANDARD_GRAVITY_M_PER_S2: f64 = 9.806_65;
/// Kelvin offset of the Celsius scale (exact).
const KELVIN_AT_ZERO_CELSIUS: f64 = 273.15;
/// Rankine offset of the Fahrenheit scale (exact).
const RANKINE_AT_ZERO_FAHRENHEIT: f64 = 459.67;
/// Rankine (or Fahrenheit) degrees per kelvin (exact).
const RANKINE_PER_KELVIN: f64 = 1.8;

macro_rules! quantity {
    (
        $(#[$meta:meta])*
        $name:ident, $si_ctor:ident, $si_get:ident, $si_unit:literal
    ) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
        #[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
        pub struct $name(f64);

        impl $name {
            #[doc = concat!("Creates the quantity from a value in ", $si_unit, ".")]
            #[must_use]
            pub const fn $si_ctor(value: f64) -> Self {
                Self(value)
            }

            #[doc = concat!("Returns the value in ", $si_unit, ".")]
            #[must_use]
            pub const fn $si_get(self) -> f64 {
                self.0
            }

            /// Returns `true` if the value is finite (not NaN or infinite).
            #[must_use]
            pub fn is_finite(self) -> bool {
                self.0.is_finite()
            }

            /// Returns the absolute value.
            #[must_use]
            pub fn abs(self) -> Self {
                Self(libm::fabs(self.0))
            }
        }

        impl Add for $name {
            type Output = Self;
            fn add(self, rhs: Self) -> Self {
                Self(self.0 + rhs.0)
            }
        }

        impl Sub for $name {
            type Output = Self;
            fn sub(self, rhs: Self) -> Self {
                Self(self.0 - rhs.0)
            }
        }

        impl Neg for $name {
            type Output = Self;
            fn neg(self) -> Self {
                Self(-self.0)
            }
        }

        impl Mul<f64> for $name {
            type Output = Self;
            fn mul(self, rhs: f64) -> Self {
                Self(self.0 * rhs)
            }
        }

        impl Mul<$name> for f64 {
            type Output = $name;
            fn mul(self, rhs: $name) -> $name {
                $name(self * rhs.0)
            }
        }

        impl Div<f64> for $name {
            type Output = Self;
            fn div(self, rhs: f64) -> Self {
                Self(self.0 / rhs)
            }
        }

        /// Ratio of two quantities of the same kind (dimensionless).
        impl Div for $name {
            type Output = f64;
            fn div(self, rhs: Self) -> f64 {
                self.0 / rhs.0
            }
        }
    };
}

quantity!(
    /// A length or distance. Stored in metres.
    Length,
    from_meters,
    meters,
    "metres"
);

impl Length {
    /// Creates a length from kilometres.
    #[must_use]
    pub fn from_kilometers(value: f64) -> Self {
        Self(value * 1000.0)
    }
    /// Returns the length in kilometres.
    #[must_use]
    pub fn kilometers(self) -> f64 {
        self.0 / 1000.0
    }
    /// Creates a length from centimetres.
    #[must_use]
    pub fn from_centimeters(value: f64) -> Self {
        Self(value / 100.0)
    }
    /// Returns the length in centimetres.
    #[must_use]
    pub fn centimeters(self) -> f64 {
        self.0 * 100.0
    }
    /// Creates a length from millimetres.
    #[must_use]
    pub fn from_millimeters(value: f64) -> Self {
        Self(value / 1000.0)
    }
    /// Returns the length in millimetres.
    #[must_use]
    pub fn millimeters(self) -> f64 {
        self.0 * 1000.0
    }
    /// Creates a length from international inches (1 in = 0.0254 m exactly).
    #[must_use]
    pub fn from_inches(value: f64) -> Self {
        Self(value * METERS_PER_INCH)
    }
    /// Returns the length in international inches.
    #[must_use]
    pub fn inches(self) -> f64 {
        self.0 / METERS_PER_INCH
    }
    /// Creates a length from international feet (1 ft = 0.3048 m exactly).
    #[must_use]
    pub fn from_feet(value: f64) -> Self {
        Self(value * METERS_PER_FOOT)
    }
    /// Returns the length in international feet.
    #[must_use]
    pub fn feet(self) -> f64 {
        self.0 / METERS_PER_FOOT
    }
    /// Creates a length from international yards (1 yd = 0.9144 m exactly).
    #[must_use]
    pub fn from_yards(value: f64) -> Self {
        Self(value * METERS_PER_YARD)
    }
    /// Returns the length in international yards.
    #[must_use]
    pub fn yards(self) -> f64 {
        self.0 / METERS_PER_YARD
    }
    /// Creates a length from international miles (1 mi = 1609.344 m exactly).
    #[must_use]
    pub fn from_miles(value: f64) -> Self {
        Self(value * METERS_PER_MILE)
    }
    /// Returns the length in international miles.
    #[must_use]
    pub fn miles(self) -> f64 {
        self.0 / METERS_PER_MILE
    }
}

quantity!(
    /// A speed or velocity component. Stored in metres per second.
    Velocity,
    from_meters_per_second,
    meters_per_second,
    "metres per second"
);

impl Velocity {
    /// Creates a velocity from feet per second (1 ft/s = 0.3048 m/s exactly).
    #[must_use]
    pub fn from_feet_per_second(value: f64) -> Self {
        Self(value * METERS_PER_FOOT)
    }
    /// Returns the velocity in feet per second.
    #[must_use]
    pub fn feet_per_second(self) -> f64 {
        self.0 / METERS_PER_FOOT
    }
    /// Creates a velocity from kilometres per hour.
    #[must_use]
    pub fn from_kilometers_per_hour(value: f64) -> Self {
        Self(value / 3.6)
    }
    /// Returns the velocity in kilometres per hour.
    #[must_use]
    pub fn kilometers_per_hour(self) -> f64 {
        self.0 * 3.6
    }
    /// Creates a velocity from miles per hour (1 mph = 0.447 04 m/s exactly).
    #[must_use]
    pub fn from_miles_per_hour(value: f64) -> Self {
        Self(value * METERS_PER_SECOND_PER_MPH)
    }
    /// Returns the velocity in miles per hour.
    #[must_use]
    pub fn miles_per_hour(self) -> f64 {
        self.0 / METERS_PER_SECOND_PER_MPH
    }
}

quantity!(
    /// A mass. Stored in kilograms.
    Mass,
    from_kilograms,
    kilograms,
    "kilograms"
);

impl Mass {
    /// Creates a mass from grams.
    #[must_use]
    pub fn from_grams(value: f64) -> Self {
        Self(value / 1000.0)
    }
    /// Returns the mass in grams.
    #[must_use]
    pub fn grams(self) -> f64 {
        self.0 * 1000.0
    }
    /// Creates a mass from grains (1 gr = 64.798 91 mg exactly).
    #[must_use]
    pub fn from_grains(value: f64) -> Self {
        Self(value * KILOGRAMS_PER_GRAIN)
    }
    /// Returns the mass in grains.
    #[must_use]
    pub fn grains(self) -> f64 {
        self.0 / KILOGRAMS_PER_GRAIN
    }
    /// Creates a mass from avoirdupois pounds (1 lb = 0.453 592 37 kg exactly).
    #[must_use]
    pub fn from_pounds(value: f64) -> Self {
        Self(value * KILOGRAMS_PER_POUND)
    }
    /// Returns the mass in avoirdupois pounds.
    #[must_use]
    pub fn pounds(self) -> f64 {
        self.0 / KILOGRAMS_PER_POUND
    }
}

quantity!(
    /// A duration. Stored in seconds.
    Time,
    from_seconds,
    seconds,
    "seconds"
);

impl Time {
    /// Creates a duration from milliseconds.
    #[must_use]
    pub fn from_milliseconds(value: f64) -> Self {
        Self(value / 1000.0)
    }
    /// Returns the duration in milliseconds.
    #[must_use]
    pub fn milliseconds(self) -> f64 {
        self.0 * 1000.0
    }
}

quantity!(
    /// A plane angle. Stored in radians.
    ///
    /// Angular units used by shooters are available: minutes of arc
    /// ([`Angle::from_moa`]), milliradians ([`Angle::from_milliradians`]) and
    /// NATO mils of 2π/6400 rad ([`Angle::from_nato_mils`]).
    Angle,
    from_radians,
    radians,
    "radians"
);

impl Angle {
    /// Creates an angle from degrees (π/180 rad each).
    #[must_use]
    pub fn from_degrees(value: f64) -> Self {
        Self(value * (PI / 180.0))
    }
    /// Returns the angle in degrees.
    #[must_use]
    pub fn degrees(self) -> f64 {
        self.0 * (180.0 / PI)
    }
    /// Creates an angle from minutes of arc (MOA; π/10 800 rad each).
    #[must_use]
    pub fn from_moa(value: f64) -> Self {
        Self(value * (PI / 10_800.0))
    }
    /// Returns the angle in minutes of arc (MOA).
    #[must_use]
    pub fn moa(self) -> f64 {
        self.0 * (10_800.0 / PI)
    }
    /// Creates an angle from milliradians (1 mrad = 0.001 rad).
    #[must_use]
    pub fn from_milliradians(value: f64) -> Self {
        Self(value / 1000.0)
    }
    /// Returns the angle in milliradians.
    #[must_use]
    pub fn milliradians(self) -> f64 {
        self.0 * 1000.0
    }
    /// Creates an angle from NATO mils (6400 mils per full circle).
    #[must_use]
    pub fn from_nato_mils(value: f64) -> Self {
        Self(value * (2.0 * PI / 6400.0))
    }
    /// Returns the angle in NATO mils (6400 mils per full circle).
    #[must_use]
    pub fn nato_mils(self) -> f64 {
        self.0 * (6400.0 / (2.0 * PI))
    }
    /// Sine of the angle.
    #[must_use]
    pub fn sin(self) -> f64 {
        libm::sin(self.0)
    }
    /// Cosine of the angle.
    #[must_use]
    pub fn cos(self) -> f64 {
        libm::cos(self.0)
    }
    /// Tangent of the angle.
    #[must_use]
    pub fn tan(self) -> f64 {
        libm::tan(self.0)
    }
}

quantity!(
    /// A thermodynamic (absolute) temperature. Stored in kelvin.
    ///
    /// This type represents a temperature, not a temperature difference.
    Temperature,
    from_kelvin,
    kelvin,
    "kelvin"
);

impl Temperature {
    /// Creates a temperature from degrees Celsius (T/K = t/°C + 273.15).
    #[must_use]
    pub fn from_celsius(value: f64) -> Self {
        Self(value + KELVIN_AT_ZERO_CELSIUS)
    }
    /// Returns the temperature in degrees Celsius.
    #[must_use]
    pub fn celsius(self) -> f64 {
        self.0 - KELVIN_AT_ZERO_CELSIUS
    }
    /// Creates a temperature from degrees Fahrenheit
    /// (T/K = (t/°F + 459.67)/1.8, exact).
    #[must_use]
    pub fn from_fahrenheit(value: f64) -> Self {
        Self((value + RANKINE_AT_ZERO_FAHRENHEIT) / RANKINE_PER_KELVIN)
    }
    /// Returns the temperature in degrees Fahrenheit.
    #[must_use]
    pub fn fahrenheit(self) -> f64 {
        self.0 * RANKINE_PER_KELVIN - RANKINE_AT_ZERO_FAHRENHEIT
    }
    /// Creates a temperature from degrees Rankine (T/K = (T/°R)/1.8, exact).
    #[must_use]
    pub fn from_rankine(value: f64) -> Self {
        Self(value / RANKINE_PER_KELVIN)
    }
    /// Returns the temperature in degrees Rankine.
    #[must_use]
    pub fn rankine(self) -> f64 {
        self.0 * RANKINE_PER_KELVIN
    }
}

quantity!(
    /// A pressure. Stored in pascals.
    Pressure,
    from_pascals,
    pascals,
    "pascals"
);

impl Pressure {
    /// Creates a pressure from hectopascals (millibars).
    #[must_use]
    pub fn from_hectopascals(value: f64) -> Self {
        Self(value * 100.0)
    }
    /// Returns the pressure in hectopascals (millibars).
    #[must_use]
    pub fn hectopascals(self) -> f64 {
        self.0 / 100.0
    }
    /// Creates a pressure from kilopascals.
    #[must_use]
    pub fn from_kilopascals(value: f64) -> Self {
        Self(value * 1000.0)
    }
    /// Returns the pressure in kilopascals.
    #[must_use]
    pub fn kilopascals(self) -> f64 {
        self.0 / 1000.0
    }
    /// Creates a pressure from conventional inches of mercury
    /// (3386.389 Pa each; rounded factor from NIST SP 811).
    #[must_use]
    pub fn from_inches_of_mercury(value: f64) -> Self {
        Self(value * PASCALS_PER_INCH_OF_MERCURY)
    }
    /// Returns the pressure in conventional inches of mercury.
    #[must_use]
    pub fn inches_of_mercury(self) -> f64 {
        self.0 / PASCALS_PER_INCH_OF_MERCURY
    }
    /// Creates a pressure from conventional millimetres of mercury
    /// (133.3224 Pa each; rounded factor from NIST SP 811).
    #[must_use]
    pub fn from_millimeters_of_mercury(value: f64) -> Self {
        Self(value * PASCALS_PER_MILLIMETER_OF_MERCURY)
    }
    /// Returns the pressure in conventional millimetres of mercury.
    #[must_use]
    pub fn millimeters_of_mercury(self) -> f64 {
        self.0 / PASCALS_PER_MILLIMETER_OF_MERCURY
    }
    /// Creates a pressure from pounds-force per square inch
    /// (exact: 0.453 592 37 kg × 9.806 65 m/s² / (0.0254 m)²).
    #[must_use]
    pub fn from_psi(value: f64) -> Self {
        Self(value * pascals_per_psi())
    }
    /// Returns the pressure in pounds-force per square inch.
    #[must_use]
    pub fn psi(self) -> f64 {
        self.0 / pascals_per_psi()
    }
}

fn pascals_per_psi() -> f64 {
    KILOGRAMS_PER_POUND * STANDARD_GRAVITY_M_PER_S2 / (METERS_PER_INCH * METERS_PER_INCH)
}

quantity!(
    /// A mass density. Stored in kilograms per cubic metre.
    Density,
    from_kilograms_per_cubic_meter,
    kilograms_per_cubic_meter,
    "kilograms per cubic metre"
);

impl Density {
    /// Creates a density from pounds per cubic foot
    /// (exact: 0.453 592 37 kg / (0.3048 m)³).
    #[must_use]
    pub fn from_pounds_per_cubic_foot(value: f64) -> Self {
        Self(value * kilograms_per_cubic_meter_per_pound_per_cubic_foot())
    }
    /// Returns the density in pounds per cubic foot.
    #[must_use]
    pub fn pounds_per_cubic_foot(self) -> f64 {
        self.0 / kilograms_per_cubic_meter_per_pound_per_cubic_foot()
    }
}

fn kilograms_per_cubic_meter_per_pound_per_cubic_foot() -> f64 {
    KILOGRAMS_PER_POUND / (METERS_PER_FOOT * METERS_PER_FOOT * METERS_PER_FOOT)
}

quantity!(
    /// An acceleration. Stored in metres per second squared.
    Acceleration,
    from_meters_per_second_squared,
    meters_per_second_squared,
    "metres per second squared"
);

impl Acceleration {
    /// Standard acceleration of gravity, g_n = 9.806 65 m/s² (exact by
    /// definition; NIST SP 811, Appendix B.8).
    pub const STANDARD_GRAVITY: Self = Self(STANDARD_GRAVITY_M_PER_S2);

    /// Creates an acceleration from feet per second squared.
    #[must_use]
    pub fn from_feet_per_second_squared(value: f64) -> Self {
        Self(value * METERS_PER_FOOT)
    }
    /// Returns the acceleration in feet per second squared.
    #[must_use]
    pub fn feet_per_second_squared(self) -> f64 {
        self.0 / METERS_PER_FOOT
    }
}

quantity!(
    /// An areal density: mass per unit area. Stored in kilograms per square
    /// metre.
    ///
    /// Ballistic coefficients and sectional densities have this dimension.
    /// The customary unit is pounds per square inch (mass, not force), in
    /// which a ballistic coefficient of 0.5 means 0.5 lb/in².
    ArealDensity,
    from_kilograms_per_square_meter,
    kilograms_per_square_meter,
    "kilograms per square metre"
);

impl ArealDensity {
    /// Creates an areal density from pounds (mass) per square inch
    /// (exact: 0.453 592 37 kg / (0.0254 m)²).
    #[must_use]
    pub fn from_pounds_per_square_inch(value: f64) -> Self {
        Self(value * kilograms_per_square_meter_per_pound_per_square_inch())
    }
    /// Returns the areal density in pounds (mass) per square inch.
    #[must_use]
    pub fn pounds_per_square_inch(self) -> f64 {
        self.0 / kilograms_per_square_meter_per_pound_per_square_inch()
    }
}

fn kilograms_per_square_meter_per_pound_per_square_inch() -> f64 {
    KILOGRAMS_PER_POUND / (METERS_PER_INCH * METERS_PER_INCH)
}

quantity!(
    /// An area. Stored in square metres.
    ///
    /// Also the unit of the variance of a length (for example the variance
    /// of the point of impact in [`crate::uncertainty`]).
    Area,
    from_square_meters,
    square_meters,
    "square metres"
);

impl Area {
    /// Creates an area from square centimetres (1 cm² = 10⁻⁴ m² exactly).
    #[must_use]
    pub fn from_square_centimeters(value: f64) -> Self {
        Self(value * 1e-4)
    }
    /// Returns the area in square centimetres.
    #[must_use]
    pub fn square_centimeters(self) -> f64 {
        self.0 / 1e-4
    }
    /// Creates an area from square inches (exact: (0.0254 m)²).
    #[must_use]
    pub fn from_square_inches(value: f64) -> Self {
        Self(value * (METERS_PER_INCH * METERS_PER_INCH))
    }
    /// Returns the area in square inches.
    #[must_use]
    pub fn square_inches(self) -> f64 {
        self.0 / (METERS_PER_INCH * METERS_PER_INCH)
    }
}

quantity!(
    /// An energy. Stored in joules.
    Energy,
    from_joules,
    joules,
    "joules"
);

impl Energy {
    /// Creates an energy from foot-pounds (foot pound-force; exact:
    /// 0.3048 m × 0.453 592 37 kg × 9.806 65 m/s²).
    #[must_use]
    pub fn from_foot_pounds(value: f64) -> Self {
        Self(value * joules_per_foot_pound())
    }
    /// Returns the energy in foot-pounds (foot pound-force).
    #[must_use]
    pub fn foot_pounds(self) -> f64 {
        self.0 / joules_per_foot_pound()
    }
}

fn joules_per_foot_pound() -> f64 {
    METERS_PER_FOOT * KILOGRAMS_PER_POUND * STANDARD_GRAVITY_M_PER_S2
}

quantity!(
    /// A change of speed per unit change of temperature, such as the
    /// temperature sensitivity of a propellant. Stored in metres per second
    /// per kelvin.
    ///
    /// A temperature difference of one kelvin equals one degree Celsius and
    /// 1.8 degrees Fahrenheit (exact).
    TemperatureSensitivity,
    from_meters_per_second_per_kelvin,
    meters_per_second_per_kelvin,
    "metres per second per kelvin"
);

impl TemperatureSensitivity {
    /// Creates a sensitivity from feet per second per degree Fahrenheit
    /// (exact: 0.3048 m/s × 1.8 per kelvin).
    #[must_use]
    pub fn from_feet_per_second_per_fahrenheit(value: f64) -> Self {
        Self(value * METERS_PER_FOOT * RANKINE_PER_KELVIN)
    }
    /// Returns the sensitivity in feet per second per degree Fahrenheit.
    #[must_use]
    pub fn feet_per_second_per_fahrenheit(self) -> f64 {
        self.0 / (METERS_PER_FOOT * RANKINE_PER_KELVIN)
    }
}

quantity!(
    /// A moment of inertia (mass times the square of a length). Stored in
    /// kilogram square metres.
    ///
    /// Projectile data are often given in pound square inches (lb·in²),
    /// meaning pound mass times square inches.
    MomentOfInertia,
    from_kilogram_square_meters,
    kilogram_square_meters,
    "kilogram square metres"
);

impl MomentOfInertia {
    /// Creates a moment of inertia from pound (mass) square inches
    /// (exact: 0.453 592 37 kg × (0.0254 m)²).
    #[must_use]
    pub fn from_pound_square_inches(value: f64) -> Self {
        Self(value * (KILOGRAMS_PER_POUND * METERS_PER_INCH * METERS_PER_INCH))
    }
    /// Returns the moment of inertia in pound (mass) square inches.
    #[must_use]
    pub fn pound_square_inches(self) -> f64 {
        self.0 / (KILOGRAMS_PER_POUND * METERS_PER_INCH * METERS_PER_INCH)
    }
    /// Creates a moment of inertia from pound (mass) square feet
    /// (exact: 0.453 592 37 kg × (0.3048 m)²).
    #[must_use]
    pub fn from_pound_square_feet(value: f64) -> Self {
        Self(value * (KILOGRAMS_PER_POUND * METERS_PER_FOOT * METERS_PER_FOOT))
    }
    /// Returns the moment of inertia in pound (mass) square feet.
    #[must_use]
    pub fn pound_square_feet(self) -> f64 {
        self.0 / (KILOGRAMS_PER_POUND * METERS_PER_FOOT * METERS_PER_FOOT)
    }
}

quantity!(
    /// An angular velocity, such as the spin rate of a projectile. Stored
    /// in radians per second. Positive spin is clockwise seen from behind
    /// (a right-hand twist).
    AngularVelocity,
    from_radians_per_second,
    radians_per_second,
    "radians per second"
);

impl AngularVelocity {
    /// Creates an angular velocity from revolutions per minute
    /// (exact by definition: 1 rev/min = 2π/60 rad/s).
    #[must_use]
    pub fn from_revolutions_per_minute(value: f64) -> Self {
        Self(value * (2.0 * PI / 60.0))
    }
    /// Returns the angular velocity in revolutions per minute.
    #[must_use]
    pub fn revolutions_per_minute(self) -> f64 {
        self.0 / (2.0 * PI / 60.0)
    }
    /// Creates an angular velocity from revolutions per second
    /// (exact by definition: 1 rev/s = 2π rad/s).
    #[must_use]
    pub fn from_revolutions_per_second(value: f64) -> Self {
        Self(value * (2.0 * PI))
    }
    /// Returns the angular velocity in revolutions per second.
    #[must_use]
    pub fn revolutions_per_second(self) -> f64 {
        self.0 / (2.0 * PI)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rel(a: f64, b: f64) -> f64 {
        ((a - b) / b).abs()
    }

    #[test]
    fn length_definitions() {
        // 1 yd = 3 ft = 36 in; 1 mi = 1760 yd (international yard definitions).
        assert!(rel(Length::from_yards(1.0).feet(), 3.0) < 1e-15);
        assert!(rel(Length::from_yards(1.0).inches(), 36.0) < 1e-15);
        assert!(rel(Length::from_miles(1.0).yards(), 1760.0) < 1e-15);
        assert!(rel(Length::from_inches(1.0).millimeters(), 25.4) < 1e-15);
    }

    #[test]
    fn area_definitions() {
        // 1 in² = 6.4516 cm² (25.4 mm squared); 1 m² = 10⁴ cm².
        assert!(rel(Area::from_square_inches(1.0).square_centimeters(), 6.4516) < 1e-15);
        assert!(rel(Area::from_square_meters(1.0).square_centimeters(), 1e4) < 1e-15);
        assert!(rel(Area::from_square_centimeters(6.4516).square_inches(), 1.0) < 1e-15);
    }

    #[test]
    fn mass_definitions() {
        // 7000 grains = 1 lb: 7000 × 64.798 91 mg = 453.592 37 g.
        assert!(rel(Mass::from_grains(7000.0).pounds(), 1.0) < 1e-15);
        assert!(rel(Mass::from_pounds(1.0).grams(), 453.592_37) < 1e-15);
    }

    #[test]
    fn velocity_definitions() {
        // 1 mph = 5280 ft / 3600 s.
        assert!(
            rel(
                Velocity::from_miles_per_hour(1.0).feet_per_second(),
                5280.0 / 3600.0
            ) < 1e-15
        );
        assert!(
            rel(
                Velocity::from_kilometers_per_hour(36.0).meters_per_second(),
                10.0
            ) < 1e-15
        );
    }

    #[test]
    fn temperature_definitions() {
        assert!(rel(Temperature::from_fahrenheit(32.0).celsius() + 1.0, 1.0) < 1e-12);
        assert!(rel(Temperature::from_fahrenheit(212.0).celsius(), 100.0) < 1e-13);
        assert!(rel(Temperature::from_celsius(15.0).fahrenheit(), 59.0) < 1e-13);
        assert!(rel(Temperature::from_rankine(518.67).fahrenheit(), 59.0) < 1e-13);
    }

    #[test]
    fn angle_definitions() {
        assert!(rel(Angle::from_degrees(1.0).moa(), 60.0) < 1e-14);
        assert!(rel(Angle::from_degrees(360.0).nato_mils(), 6400.0) < 1e-14);
        assert!(rel(Angle::from_radians(1.0).milliradians(), 1000.0) < 1e-15);
    }

    #[test]
    fn pressure_definitions() {
        // SP 811: psi 6.894 757 E+03 Pa (rounded); exact derivation must agree.
        assert!(rel(Pressure::from_psi(1.0).pascals(), 6894.757) < 1e-7);
        // Conventional: 1 inHg = 25.4 mmHg (both conventional units are
        // defined from the same mercury density); SP 811's rounded factors
        // agree to their stated precision.
        assert!(
            rel(
                Pressure::from_inches_of_mercury(1.0).millimeters_of_mercury(),
                25.4
            ) < 2e-7
        );
    }

    #[test]
    fn density_and_areal_density() {
        // SP 811: lb/ft³ → kg/m³ 1.601 846 E+01 (rounded).
        assert!(
            rel(
                Density::from_pounds_per_cubic_foot(1.0).kilograms_per_cubic_meter(),
                16.01846
            ) < 1e-6
        );
        // 1 lb/in² = 0.453 592 37 / 0.000 645 16 kg/m² = 703.069 579 6... kg/m².
        let expected = 0.453_592_37 / 0.000_645_16;
        assert!(
            rel(
                ArealDensity::from_pounds_per_square_inch(1.0).kilograms_per_square_meter(),
                expected
            ) < 1e-15
        );
    }

    #[test]
    fn temperature_sensitivity_definition() {
        // 1 (ft/s)/°F = 0.3048 m/s per (1/1.8) K = 0.548 64 (m/s)/K, exact.
        assert!(
            rel(
                TemperatureSensitivity::from_feet_per_second_per_fahrenheit(1.0)
                    .meters_per_second_per_kelvin(),
                0.548_64
            ) < 1e-15
        );
    }

    #[test]
    fn energy_definition() {
        // SP 811 (App. B.8): foot pound-force = 1.355 818 E+00 J (rounded).
        assert!(rel(Energy::from_foot_pounds(1.0).joules(), 1.355818) < 1e-6);
    }

    #[test]
    fn round_trips() {
        let x = 123.456_789;
        assert!(rel(Length::from_yards(x).yards(), x) < 1e-15);
        assert!(rel(Velocity::from_feet_per_second(x).feet_per_second(), x) < 1e-15);
        assert!(rel(Mass::from_grains(x).grains(), x) < 1e-15);
        assert!(rel(Angle::from_moa(x).moa(), x) < 1e-15);
        assert!(rel(Pressure::from_inches_of_mercury(x).inches_of_mercury(), x) < 1e-15);
        assert!(rel(Temperature::from_fahrenheit(x).fahrenheit(), x) < 1e-14);
    }
}
