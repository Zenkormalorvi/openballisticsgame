// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Statistical functions used by [`crate::truing`] and
//! [`crate::uncertainty`]: the normal and Student-t distributions, the
//! regularized incomplete beta function, binomial confidence intervals and
//! normal random deviates.
//!
//! This module is **experimental**: its functions may change in a minor
//! release.
//!
//! # Sources and derivations
//!
//! Special functions follow the NIST *Digital Library of Mathematical
//! Functions* (DLMF). Elementary functions (`erfc`, `lgamma`, `exp`, `log`,
//! `sqrt`, `sin`, `cos`) come from `libm`, so the results are the same on
//! every target.
//!
//! ## Normal distribution
//!
//! Φ(x) = ½ erfc(−x/√2), from the definition of the standard normal
//! distribution, Φ(x) = (2π)^(−½) ∫_{−∞}^x e^(−t²/2) dt, and DLMF 7.2.1,
//! 7.2.2 (erfc z = (2/√π) ∫_z^∞ e^(−t²) dt) with t = −s/√2. The quantile
//! Φ⁻¹(p) is found by safeguarded Newton iteration on Φ(x) = p (Newton steps
//! with the density φ(x) = e^(−x²/2)/√(2π), replaced by bisection whenever a
//! step would leave the current bracket or not shrink it fast enough),
//! stopped when a step is at most four units in the last place. For
//! p > ½ it uses Φ⁻¹(p) = −Φ⁻¹(1 − p), where 1 − p is exact.
//!
//! ## Regularized incomplete beta function
//!
//! I_x(a, b) = B_x(a, b)/B(a, b), with B_x(a, b) = ∫_0^x t^(a−1)(1−t)^(b−1) dt
//! and B(a, b) = Γ(a)Γ(b)/Γ(a+b) (DLMF 8.17.1–8.17.3), is evaluated from the
//! continued fraction of DLMF 8.17.22,
//!
//! I_x(a, b) = x^a (1−x)^b / (a B(a, b)) · 1/(1 + d₁/(1 + d₂/(1 + …))),
//!
//! with d_{2m} = m(b−m)x / ((a+2m−1)(a+2m)) and
//! d_{2m+1} = −(a+m)(a+b+m)x / ((a+2m)(a+2m+1)) (DLMF 8.17.23). It converges
//! rapidly for x < (a+1)/(a+b+2); otherwise the symmetry
//! I_x(a, b) = 1 − I_{1−x}(b, a) (DLMF 8.17.4) is used. The prefactor
//! x^a (1−x)^b / B(a, b) is formed in logarithms. For small parameters
//! ln B(a, b) = ln Γ(a) + ln Γ(b) − ln Γ(a+b) from `libm::lgamma`; for a
//! parameter of 16 or more the large ln Γ values would cancel, so they are
//! replaced by Stirling's series with its remainder (DLMF 5.11.1, §5.11(ii))
//! arranged so that no large terms cancel (derivations at the private
//! functions `ln_beta` and `ln_power_ratio`).
//!
//! The continued fraction is evaluated forward by the modified Lentz method.
//! For f = b₀ + a₁/(b₁ + a₂/(b₂ + …)) with convergents f_m = A_m/B_m, the
//! numerators and denominators obey A_m = b_m A_{m−1} + a_m A_{m−2} and the
//! same for B_m. Writing C_m = A_m/A_{m−1} and D_m = B_{m−1}/B_m gives
//! C_m = b_m + a_m/C_{m−1}, D_m = 1/(b_m + a_m D_{m−1}) and
//! f_m = f_{m−1} C_m D_m, starting from f₀ = C₀ = b₀ and D₀ = 0; a C or
//! 1/D that becomes zero is replaced by 10⁻³⁰⁰. Here b₀ = b_m = 1 and
//! a_m = d_m. The iteration stops when |C_m D_m − 1| ≤ 10⁻¹⁵ for two
//! successive terms (one even, one odd: their convergents approach the
//! value at very different rates), and fails with
//! [`Error::SpecialFunctionNotConverged`] after 10⁴ terms. The relative
//! error of the result is about ε (10 + L), where L is the magnitude of the
//! logarithm of the prefactor (or, when only one parameter is 16 or more,
//! of b ln(a + b) with b the smaller parameter, if that is larger), plus
//! the conditioning of the problem itself: a relative change η in x
//! changes I_x by about η x I′_x/I_x, which no algorithm can avoid for an
//! x that is itself rounded.
//!
//! ## Student-t distribution
//!
//! The density of T with ν degrees of freedom is
//! f(s) = c (1 + s²/ν)^(−(ν+1)/2). Substitute x = ν/(ν + s²) for s > 0:
//! s = √ν (1−x)^(½) x^(−½), so
//! ds = (√ν/2)[−(1−x)^(−½) x^(−½) − (1−x)^(½) x^(−3/2)] dx
//!    = −(√ν/2) x^(−3/2) (1−x)^(−½) dx,
//! and 1 + s²/ν = 1/x, so (1 + s²/ν)^(−(ν+1)/2) = x^((ν+1)/2). As s runs from
//! t to ∞, x runs from x₀ = ν/(ν + t²) down to 0, hence
//!
//! P(|T| > t) = 2 ∫_t^∞ f(s) ds = c √ν ∫_0^{x₀} x^(ν/2−1) (1−x)^(½−1) dx
//!            = c √ν B_{x₀}(ν/2, ½).
//!
//! Normalization (t = 0, x₀ = 1, probability 1) gives c √ν B(ν/2, ½) = 1, so
//! P(|T| > t) = I_{ν/(ν+t²)}(ν/2, ½), and by symmetry the distribution
//! function is F(t) = 1 − ½ I_{ν/(ν+t²)}(ν/2, ½) for t ≥ 0 and
//! F(t) = ½ I_{ν/(ν+t²)}(ν/2, ½) for t < 0. Both x₀ and 1 − x₀ =
//! t²/(ν + t²) are formed directly, so no precision is lost for small t.
//! The quantile is found like the normal quantile, with the density
//! f(t) = (1 + t²/ν)^(−(ν+1)/2) / (√ν B(ν/2, ½)).
//!
//! ## Binomial confidence intervals
//!
//! For k successes in n trials and confidence level 1 − α:
//!
//! - Clopper–Pearson (exact). For X ~ Bin(n, p) and k ≥ 1,
//!   P(X ≥ k) = I_p(k, n−k+1): differentiating Σ_{j≥k} C(n,j) p^j (1−p)^(n−j)
//!   with respect to p telescopes to n C(n−1, k−1) p^(k−1) (1−p)^(n−k)
//!   = p^(k−1)(1−p)^(n−k)/B(k, n−k+1), which vanishes at p = 0 and integrates
//!   to I_p(k, n−k+1). The lower limit p_L solves P(X ≥ k | p_L) = α/2, that
//!   is I_{p_L}(k, n−k+1) = α/2 (p_L = 0 when k = 0); the upper limit p_U
//!   solves P(X ≤ k | p_U) = α/2, that is I_{p_U}(k+1, n−k) = 1 − α/2
//!   (p_U = 1 when k = n). The interval covers the true p with probability at
//!   least 1 − α for every p.
//! - Wilson score. Inverting the normal approximation |p̂ − p| ≤
//!   z √(p(1−p)/n), with p̂ = k/n and z = Φ⁻¹(1 − α/2), squares to the
//!   quadratic (1 + z²/n) p² − (2p̂ + z²/n) p + p̂² = 0, whose roots are
//!   p = [p̂ + z²/(2n) ± z √(p̂(1−p̂)/n + z²/(4n²))] / (1 + z²/n).
//!
//! ## Normal deviates
//!
//! A [`RandomSource`] supplies uniformly distributed 64-bit integers. A
//! uniform deviate on [0, 1) is the top 53 bits times 2⁻⁵³, which is exact.
//! A standard normal deviate comes from the Box–Muller transform: for
//! independent standard normal X, Y the joint density
//! (2π)⁻¹ e^(−(x²+y²)/2) dx dy becomes (2π)⁻¹ e^(−r²/2) r dr dθ in polar
//! coordinates, so the angle Θ is uniform on [0, 2π) and independent of the
//! radius R, with P(R > r) = e^(−r²/2). If U₁ is uniform on (0, 1],
//! R = √(−2 ln U₁) has P(R > r) = P(U₁ < e^(−r²/2)) = e^(−r²/2). Hence
//! X = √(−2 ln U₁) cos(2π U₂) is standard normal. Each deviate uses two
//! integers from the source (U₁ = 1 − u with u the first uniform, so that
//! U₁ > 0; U₂ the second) and only the cosine branch. With 53-bit uniforms
//! the largest deviate is √(106 ln 2) ≈ 8.57.

use alloc::vec;
use alloc::vec::Vec;
use core::f64::consts::PI;

use crate::error::Error;

/// Relative convergence criterion of the incomplete beta continued
/// fraction.
const CONTINUED_FRACTION_TOLERANCE: f64 = 1e-15;
/// Largest number of continued-fraction terms.
const CONTINUED_FRACTION_TERMS: usize = 10_000;
/// Replacement for a zero denominator in the modified Lentz method.
const LENTZ_TINY: f64 = 1e-300;
/// Largest number of iterations of the safeguarded Newton solver.
const ROOT_ITERATIONS: usize = 2_000;

/// A source of uniformly distributed random 64-bit integers.
///
/// Every value from 0 to 2⁶⁴ − 1 should be equally likely and successive
/// values independent. The library ships no generator: bring your own. Any
/// closure `FnMut() -> u64` is a source, so a generator from the `rand`
/// ecosystem is used as `&mut || rng.next_u64()`.
///
/// This trait is **experimental**.
pub trait RandomSource {
    /// The next random 64-bit integer.
    fn next_u64(&mut self) -> u64;
}

impl<F: FnMut() -> u64> RandomSource for F {
    fn next_u64(&mut self) -> u64 {
        self()
    }
}

/// A uniform deviate on [0, 1): the top 53 bits of one integer from the
/// source times 2⁻⁵³ (exact).
pub fn uniform_deviate<R: RandomSource + ?Sized>(source: &mut R) -> f64 {
    // 2⁻⁵³, exact.
    const SCALE: f64 = 1.0 / 9_007_199_254_740_992.0;
    (source.next_u64() >> 11) as f64 * SCALE
}

/// A standard normal deviate by the Box–Muller transform (see the module
/// documentation). Uses two integers from the source.
pub fn normal_deviate<R: RandomSource + ?Sized>(source: &mut R) -> f64 {
    let u1 = 1.0 - uniform_deviate(source);
    let u2 = uniform_deviate(source);
    libm::sqrt(-2.0 * libm::log(u1)) * libm::cos(2.0 * PI * u2)
}

/// The standard normal distribution function Φ(x) = ½ erfc(−x/√2).
///
/// The argument z = −x/√2 is carried as an unevaluated sum z_h + z_l of
/// two doubles (the rounding error of x · (1/√2) recovered exactly with a
/// fused multiply-add, and that of 1/√2 itself), and
/// erfc(z_h + z_l) = erfc(z_h) − z_l (2/√π) e^(−z_h²) + O(z_l²) by Taylor's
/// theorem (erfc′(z) = −(2/√π) e^(−z²), DLMF 7.2.2 and 7.2.1). Without this
/// the rounding of z alone would give a relative error of about 2z²ε in
/// the lower tail (about 440 units in the last place at x = −37). The
/// neglected second-order term is of relative size 2 z_l² z² ≤ 2ε²z⁴,
/// negligible, so the result is as accurate as `libm::erfc` (a few units
/// in the last place), including far in the lower tail
/// (Φ(−37) ≈ 6 × 10⁻³⁰⁰). Returns NaN only for a NaN argument.
#[must_use]
pub fn normal_cdf(x: f64) -> f64 {
    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_2_SQRT_PI};
    if !x.is_finite() {
        return 0.5 * libm::erfc(-x * FRAC_1_SQRT_2);
    }
    // 1/√2 = c_h + c_l: (c_h + c_l)² = ½ gives c_l = (½ − c_h²)/(2c_h) to
    // relative order c_l/c_h ≈ ε, with ½ − c_h² formed exactly by fma.
    let c_hi = FRAC_1_SQRT_2;
    let c_lo = libm::fma(-c_hi, c_hi, 0.5) / (2.0 * c_hi);
    // x c_h = p + e exactly.
    let p = x * c_hi;
    let e = libm::fma(x, c_hi, -p);
    let z = -p;
    let z_lo = -(e + x * c_lo);
    0.5 * (libm::erfc(z) - z_lo * FRAC_2_SQRT_PI * libm::exp(-z * z))
}

/// The standard normal density φ(x) = e^(−x²/2)/√(2π).
fn normal_density(x: f64) -> f64 {
    libm::exp(-0.5 * x * x) / libm::sqrt(2.0 * PI)
}

/// The standard normal quantile Φ⁻¹(p): the x with Φ(x) = p.
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 < p < 1, and
/// [`Error::SpecialFunctionNotConverged`] if the iteration fails (not
/// expected).
pub fn normal_quantile(p: f64) -> Result<f64, Error> {
    if !(p > 0.0 && p < 1.0) {
        return Err(Error::InvalidParameter {
            parameter: "probability",
            value: p,
            expected: "a probability strictly between 0 and 1",
        });
    }
    if p > 0.25 && p < 0.75 {
        return central_normal_quantile(p);
    }
    if p > 0.5 {
        return Ok(-lower_normal_quantile(1.0 - p)?);
    }
    lower_normal_quantile(p)
}

/// Φ⁻¹(p) for ¼ < p < ¾, where Φ(x) − p loses the relative precision of a
/// small root: there Φ(x) − ½ = ½ erf(x/√2) (DLMF 7.2.1, 7.2.2) and
/// δ = p − ½ is exact (Sterbenz), so ½ erf(x/√2) = δ is solved instead, to
/// full relative precision of x. The root lies in (−0.675, 0.675).
fn central_normal_quantile(p: f64) -> Result<f64, Error> {
    let delta = p - 0.5;
    if delta == 0.0 {
        return Ok(0.0);
    }
    solve_increasing(
        |x| Ok(0.5 * libm::erf(x * core::f64::consts::FRAC_1_SQRT_2) - delta),
        normal_density,
        -1.0,
        1.0,
        delta * libm::sqrt(2.0 * PI),
        "normal quantile",
    )
}

/// Φ⁻¹(p) for 0 < p ≤ ½.
fn lower_normal_quantile(p: f64) -> Result<f64, Error> {
    // The median is exact; the comparison is deliberately exact.
    #[allow(clippy::float_cmp)]
    if p == 0.5 {
        return Ok(0.0);
    }
    // Φ(−39) underflows to zero, below every positive p.
    solve_increasing(
        |x| Ok(normal_cdf(x) - p),
        normal_density,
        -39.0,
        0.0,
        -1.0,
        "normal quantile",
    )
}

/// The regularized incomplete beta function I_x(a, b) (DLMF 8.17.2).
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 ≤ x ≤ 1 and a, b are finite
/// and positive, and [`Error::SpecialFunctionNotConverged`] if the
/// continued fraction does not converge within 10⁴ terms.
pub fn regularized_incomplete_beta(x: f64, a: f64, b: f64) -> Result<f64, Error> {
    check_shape(a, b)?;
    if !(0.0..=1.0).contains(&x) {
        return Err(Error::InvalidParameter {
            parameter: "incomplete beta argument",
            value: x,
            expected: "a number from 0 to 1",
        });
    }
    incomplete_beta(x, 1.0 - x, a, b)
}

fn check_shape(a: f64, b: f64) -> Result<(), Error> {
    for v in [a, b] {
        if !(v.is_finite() && v > 0.0) {
            return Err(Error::InvalidParameter {
                parameter: "beta distribution parameter",
                value: v,
                expected: "a finite, positive number",
            });
        }
    }
    Ok(())
}

/// I_x(a, b) given both x and y = 1 − x, each to full relative precision.
fn incomplete_beta(x: f64, y: f64, a: f64, b: f64) -> Result<f64, Error> {
    if x <= 0.0 {
        return Ok(0.0);
    }
    if y <= 0.0 {
        return Ok(1.0);
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        // DLMF 8.17.4.
        Ok(1.0 - incomplete_beta_fraction(y, x, b, a)?)
    } else {
        incomplete_beta_fraction(x, y, a, b)
    }
}

/// Smallest argument for which the Stirling series is used.
const STIRLING_MIN: f64 = 16.0;

/// The remainder ω(z) = ln Γ(z) − [(z − ½) ln z − z + ½ ln 2π] of
/// Stirling's formula for z ≥ 16, from the series of DLMF 5.11.1,
/// ω(z) ~ Σ_k B_{2k} / (2k(2k − 1) z^(2k−1)), with the Bernoulli numbers
/// B₂ = 1/6, B₄ = −1/30, B₆ = 1/42, B₈ = −1/30, B₁₀ = 5/66,
/// B₁₂ = −691/2730 (DLMF Table 24.2.1), truncated after k = 6. For real
/// positive z the remainder is bounded by the first neglected term and has
/// its sign (DLMF §5.11(ii)): |B₁₄|/(14 · 13 z¹³) = (7/6)/(182 z¹³)
/// < 1.5 × 10⁻¹⁸ for z ≥ 16.
fn stirling_remainder(z: f64) -> f64 {
    // B_{2k}/(2k(2k−1)), k = 1, …, 6.
    const COEFFICIENTS: [f64; 6] = [
        1.0 / 12.0,
        -1.0 / 360.0,
        1.0 / 1260.0,
        -1.0 / 1680.0,
        1.0 / 1188.0,
        -691.0 / 360_360.0,
    ];
    let w = 1.0 / (z * z);
    let mut sum = 0.0;
    for c in COEFFICIENTS.iter().rev() {
        sum = sum * w + c;
    }
    sum / z
}

/// ln(1 + t) − t for t > −1 without cancellation. With u = t/(2 + t),
/// ln(1 + t) = 2 artanh u = 2(u + u³/3 + u⁵/5 + …) and 2u − t = −t²/(2 + t)
/// exactly, so ln(1 + t) − t = −t²/(2 + t) + 2 Σ_{k≥1} u^(2k+1)/(2k + 1);
/// for −½ ≤ t ≤ 1, |u| ≤ ⅓ and the terms fall by u² ≤ 1/9, and the sum is
/// at most |t|/6 of the leading term. Outside that interval ln(1 + t) − t is
/// formed directly: for t > 1 the difference is more than 0.3 t, and for
/// t < −½, |ln(1 + t)| > |t| with both negative, so neither cancels badly.
fn log1p_minus(t: f64) -> f64 {
    if !(-0.5..=1.0).contains(&t) {
        return libm::log1p(t) - t;
    }
    let u = t / (2.0 + t);
    let u2 = u * u;
    let mut term = u * u2;
    let mut sum = 0.0;
    let mut k = 3.0;
    while libm::fabs(term) > f64::EPSILON * 1e-3 * libm::fabs(sum) && k < 200.0 {
        sum += term / k;
        term *= u2;
        k += 2.0;
    }
    -t * t / (2.0 + t) + 2.0 * sum
}

/// ln Γ(a + b) − ln Γ(a) for a ≥ 16 and b > 0, from DLMF 5.11.1 at a and at
/// a + b: (a − ½) ln(1 + b/a) + b ln(a + b) − b + ω(a + b) − ω(a). No term
/// is much larger than the result plus b ln(a + b), so there is no
/// cancellation of the large ln Γ values.
fn ln_gamma_ratio(a: f64, b: f64) -> f64 {
    (a - 0.5) * libm::log1p(b / a) + b * libm::log(a + b) - b + stirling_remainder(a + b)
        - stirling_remainder(a)
}

/// ln B(a, b) (DLMF 8.17.3). With both arguments below 16 it is
/// ln Γ(a) + ln Γ(b) − ln Γ(a + b) from `libm::lgamma` (all small). With
/// only the larger argument a ≥ 16 it is ln Γ(b) − [ln Γ(a + b) − ln Γ(a)]
/// (see `ln_gamma_ratio`). With both at least 16, substituting
/// DLMF 5.11.1 for each ln Γ and writing x₀ = a/(a + b), y₀ = b/(a + b)
/// gives ln B = (a − ½) ln x₀ + (b − ½) ln y₀ − ½ ln(a + b) + ½ ln 2π +
/// ω(a) + ω(b) − ω(a + b), with ln x₀ = −ln(1 + b/a), ln y₀ = −ln(1 + a/b).
/// The absolute error is a few ε times |ln B| in the last case and a few ε
/// times max(1, b ln(a + b)) otherwise.
fn ln_beta(a: f64, b: f64) -> f64 {
    let (big, small) = if a >= b { (a, b) } else { (b, a) };
    if big < STIRLING_MIN {
        libm::lgamma(a) + libm::lgamma(b) - libm::lgamma(a + b)
    } else if small < STIRLING_MIN {
        libm::lgamma(small) - ln_gamma_ratio(big, small)
    } else {
        -(a - 0.5) * libm::log1p(b / a) - (b - 0.5) * libm::log1p(a / b) - 0.5 * libm::log(a + b)
            + 0.5 * libm::log(2.0 * PI)
            + stirling_remainder(a)
            + stirling_remainder(b)
            - stirling_remainder(a + b)
    }
}

/// ln(x^a y^b / B(a, b)) with y = 1 − x, both given to full precision.
///
/// When a and b are both at least 16, a ln x + b ln y and ln B are each
/// large and nearly cancel near the mode. Then, with x₀ = a/(a + b),
/// y₀ = b/(a + b) and δ = x − x₀ = y₀ − y (formed from the smaller of x
/// and y), ln(x/x₀) = ln(1 + δ/x₀) and ln(y/y₀) = ln(1 − δ/y₀); since
/// a/x₀ = b/y₀ = a + b the terms linear in δ cancel exactly, and with the
/// expansion of `ln_beta`
/// ln(x^a y^b/B) = a φ(δ/x₀) + b φ(−δ/y₀) + ½ ln(a b/(a + b)) − ½ ln 2π
///               − [ω(a) + ω(b) − ω(a + b)],
/// φ(t) = ln(1 + t) − t (`log1p_minus`); both φ terms are negative, so
/// nothing cancels. Otherwise a ln x + b ln y − ln B is formed directly,
/// with ln x = ln(1 − y) by `log1p` when y < ½ and likewise for ln y.
fn ln_power_ratio(x: f64, y: f64, a: f64, b: f64) -> f64 {
    if a >= STIRLING_MIN && b >= STIRLING_MIN {
        let x0 = a / (a + b);
        let y0 = b / (a + b);
        let delta = if x <= y { x - x0 } else { y0 - y };
        a * log1p_minus(delta / x0) + b * log1p_minus(-delta / y0) + 0.5 * libm::log(a * y0)
            - 0.5 * libm::log(2.0 * PI)
            - (stirling_remainder(a) + stirling_remainder(b) - stirling_remainder(a + b))
    } else {
        let ln_x = if y < 0.5 {
            libm::log1p(-y)
        } else {
            libm::log(x)
        };
        let ln_y = if x < 0.5 {
            libm::log1p(-x)
        } else {
            libm::log(y)
        };
        a * ln_x + b * ln_y - ln_beta(a, b)
    }
}

/// A double-double number hi + lo with |lo| ≤ ½ ulp(hi), carrying about
/// 106 bits. The operations are the error-free transformations of
/// T. J. Dekker, "A floating-point technique for extending the available
/// precision", *Numer. Math.* 18 (1971) 224–242, and D. E. Knuth, *The Art
/// of Computer Programming*, vol. 2, §4.2.2: `two_sum` gives s + e = a + b
/// exactly, `two_product` gives p + e = a b exactly (with a fused
/// multiply-add), and sums, products and quotients of pairs are formed from
/// them with a relative error of a few times 2⁻¹⁰⁴.
#[derive(Debug, Clone, Copy)]
struct DoubleDouble {
    hi: f64,
    lo: f64,
}

/// s + e = a + b exactly (Knuth's TwoSum).
fn two_sum(a: f64, b: f64) -> DoubleDouble {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    DoubleDouble { hi: s, lo: e }
}

/// s + e = a + b exactly when |a| ≥ |b| (Dekker's FastTwoSum).
fn quick_two_sum(a: f64, b: f64) -> DoubleDouble {
    let s = a + b;
    DoubleDouble {
        hi: s,
        lo: b - (s - a),
    }
}

impl DoubleDouble {
    fn from(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    fn add(self, other: Self) -> Self {
        let s = two_sum(self.hi, other.hi);
        quick_two_sum(s.hi, s.lo + self.lo + other.lo)
    }

    fn mul(self, other: Self) -> Self {
        let p = self.hi * other.hi;
        let e = libm::fma(self.hi, other.hi, -p);
        quick_two_sum(p, e + self.hi * other.lo + self.lo * other.hi)
    }

    /// Long division: three quotient digits, each from the remainder.
    fn div(self, other: Self) -> Self {
        let q1 = self.hi / other.hi;
        let r = self.add(other.mul(Self::from(-q1)));
        let q2 = r.hi / other.hi;
        let r = r.add(other.mul(Self::from(-q2)));
        let q3 = r.hi / other.hi;
        quick_two_sum(q1, q2).add(Self::from(q3))
    }

    fn value(self) -> f64 {
        self.hi + self.lo
    }
}

/// DLMF 8.17.22–8.17.23 by the modified Lentz method, for
/// 0 < x ≤ (a+1)/(a+b+2), y = 1 − x.
///
/// When one parameter is large and x is close to 1 (the bulk of the
/// distribution when a ≫ b), the continued fraction's value is of order
/// (1 − x) while its terms are of order 1: the convergents cancel and in
/// double precision the result would carry an absolute error of about ε,
/// that is a relative error of about ε/(1 − x), as if 1 − x were known only
/// to ε. The recurrence is therefore carried out in double-double
/// arithmetic, with the argument formed exactly as 1 − y from the given y
/// when x > ½ (and as x itself otherwise), and with every coefficient d_m
/// formed in double-double from a, b and m. Losing even log₁₀(a) of the
/// 32 digits leaves the double result correctly rounded to within a few
/// ulp.
fn incomplete_beta_fraction(x: f64, y: f64, a: f64, b: f64) -> Result<f64, Error> {
    let ln_prefactor = ln_power_ratio(x, y, a, b) - libm::log(a);
    let arg = if x > 0.5 {
        two_sum(1.0, -y)
    } else {
        DoubleDouble::from(x)
    };
    let one = DoubleDouble::from(1.0);
    let tiny = DoubleDouble::from(LENTZ_TINY);
    let mut f = one;
    let mut c = one;
    let mut d = DoubleDouble::from(0.0);
    let mut previous_small = false;
    for m in 1..=CONTINUED_FRACTION_TERMS {
        let k = (m / 2) as f64;
        let coefficient = if m % 2 == 0 {
            // d_{2k} = k(b−k)x / ((a+2k−1)(a+2k)).
            DoubleDouble::from(k)
                .mul(two_sum(b, -k))
                .mul(arg)
                .div(two_sum(a, 2.0 * k - 1.0).mul(two_sum(a, 2.0 * k)))
        } else {
            // d_{2k+1} = −(a+k)(a+b+k)x / ((a+2k)(a+2k+1)).
            let a_plus_b = two_sum(a, b);
            two_sum(a, k)
                .mul(a_plus_b.add(DoubleDouble::from(k)))
                .mul(arg)
                .div(two_sum(a, 2.0 * k).mul(two_sum(a, 2.0 * k + 1.0)))
                .mul(DoubleDouble::from(-1.0))
        };
        d = one.add(coefficient.mul(d));
        if libm::fabs(d.hi) < LENTZ_TINY {
            d = tiny;
        }
        c = one.add(coefficient.div(c));
        if libm::fabs(c.hi) < LENTZ_TINY {
            c = tiny;
        }
        d = one.div(d);
        let delta = c.mul(d);
        f = f.mul(delta);
        // The even and odd convergents approach the value at very
        // different rates (an even step can change f by 10⁻¹⁷ while the odd
        // steps still change it by 10⁻⁹), so convergence needs two
        // successive small changes.
        let small =
            libm::fabs(delta.add(DoubleDouble::from(-1.0)).value()) <= CONTINUED_FRACTION_TOLERANCE;
        if small && previous_small {
            return Ok(libm::exp(ln_prefactor) / f.value());
        }
        previous_small = small;
    }
    Err(Error::SpecialFunctionNotConverged {
        function: "incomplete beta function",
    })
}

/// The quantile of the beta distribution: the x in [0, 1] with
/// I_x(a, b) = q.
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 < q < 1 and a, b are finite
/// and positive, and any error of [`regularized_incomplete_beta`].
pub fn beta_quantile(q: f64, a: f64, b: f64) -> Result<f64, Error> {
    check_shape(a, b)?;
    if !(q > 0.0 && q < 1.0) {
        return Err(Error::InvalidParameter {
            parameter: "probability",
            value: q,
            expected: "a probability strictly between 0 and 1",
        });
    }
    solve_increasing(
        |x| Ok(incomplete_beta(x, 1.0 - x, a, b)? - q),
        |x| {
            if x <= 0.0 || x >= 1.0 {
                0.0
            } else {
                // The density x^(a−1) y^(b−1)/B(a, b).
                let y = 1.0 - x;
                libm::exp(ln_power_ratio(x, y, a, b)) / (x * y)
            }
        },
        0.0,
        1.0,
        a / (a + b),
        "beta quantile",
    )
}

/// The distribution function F(t) of Student's t with ν degrees of freedom.
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless t is not NaN and ν is finite
/// and positive, and any error of the incomplete beta function.
pub fn student_t_cdf(t: f64, degrees_of_freedom: f64) -> Result<f64, Error> {
    check_degrees_of_freedom(degrees_of_freedom)?;
    if t.is_nan() {
        return Err(Error::InvalidParameter {
            parameter: "t",
            value: t,
            expected: "a number",
        });
    }
    let tail = student_t_lower_tail(-libm::fabs(t), degrees_of_freedom)?;
    Ok(if t >= 0.0 { 1.0 - tail } else { tail })
}

fn check_degrees_of_freedom(nu: f64) -> Result<(), Error> {
    if nu.is_finite() && nu > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter: "degrees of freedom",
            value: nu,
            expected: "a finite, positive number",
        })
    }
}

/// ½ I_{ν/(ν+t²)}(ν/2, ½) = F(−|t|).
fn student_t_lower_tail(t: f64, nu: f64) -> Result<f64, Error> {
    if t.is_infinite() {
        return Ok(0.0);
    }
    let t2 = t * t;
    let (x, y) = if t2 > nu {
        // Avoid overflow of t² + ν for huge t.
        let r = nu / t2;
        (r / (1.0 + r), 1.0 / (1.0 + r))
    } else {
        (nu / (nu + t2), t2 / (nu + t2))
    };
    Ok(0.5 * incomplete_beta(x, y, 0.5 * nu, 0.5)?)
}

/// The quantile of Student's t with ν degrees of freedom: the t with
/// F(t) = p.
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 < p < 1 and ν is finite and
/// positive, and [`Error::SpecialFunctionNotConverged`] if the iteration
/// fails.
pub fn student_t_quantile(p: f64, degrees_of_freedom: f64) -> Result<f64, Error> {
    check_degrees_of_freedom(degrees_of_freedom)?;
    if !(p > 0.0 && p < 1.0) {
        return Err(Error::InvalidParameter {
            parameter: "probability",
            value: p,
            expected: "a probability strictly between 0 and 1",
        });
    }
    if p > 0.5 {
        return Ok(-lower_student_t_quantile(1.0 - p, degrees_of_freedom)?);
    }
    lower_student_t_quantile(p, degrees_of_freedom)
}

fn lower_student_t_quantile(p: f64, nu: f64) -> Result<f64, Error> {
    // The median is exact; the comparison is deliberately exact.
    #[allow(clippy::float_cmp)]
    if p == 0.5 {
        return Ok(0.0);
    }
    let mut lo = -1.0;
    while student_t_lower_tail(lo, nu)? > p {
        lo *= 2.0;
        if lo < -1e300 {
            return Err(Error::SpecialFunctionNotConverged {
                function: "Student-t quantile",
            });
        }
    }
    let ln_norm = 0.5 * libm::log(nu) + ln_beta(0.5 * nu, 0.5);
    solve_increasing(
        |t| Ok(student_t_lower_tail(t, nu)? - p),
        |t| libm::exp(-0.5 * (nu + 1.0) * libm::log1p(t * t / nu) - ln_norm),
        lo,
        0.0,
        0.5 * lo,
        "Student-t quantile",
    )
}

/// The confidence level's two-sided normal quantile z = Φ⁻¹(1 − α/2).
fn two_sided_z(level: f64) -> Result<f64, Error> {
    check_level(level)?;
    normal_quantile(0.5 + 0.5 * level)
}

pub(crate) fn check_level(level: f64) -> Result<(), Error> {
    if level > 0.0 && level < 1.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter: "confidence level",
            value: level,
            expected: "a probability strictly between 0 and 1",
        })
    }
}

fn check_counts(successes: u64, trials: u64) -> Result<(), Error> {
    if trials == 0 || successes > trials {
        Err(Error::InvalidParameter {
            parameter: "number of successes",
            value: successes as f64,
            expected: "at most the number of trials, which must be positive",
        })
    } else {
        Ok(())
    }
}

/// The Clopper–Pearson (exact) two-sided confidence interval for a
/// binomial proportion from `successes` in `trials` at confidence `level`
/// (see the module documentation).
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 < level < 1 and
/// successes ≤ trials with trials > 0, and any error of [`beta_quantile`].
pub fn clopper_pearson_interval(
    successes: u64,
    trials: u64,
    level: f64,
) -> Result<(f64, f64), Error> {
    check_level(level)?;
    check_counts(successes, trials)?;
    let alpha = 1.0 - level;
    let (k, n) = (successes as f64, trials as f64);
    let lower = if successes == 0 {
        0.0
    } else {
        beta_quantile(0.5 * alpha, k, n - k + 1.0)?
    };
    // p_U solves I_p(k+1, n−k) = 1 − α/2, or by DLMF 8.17.4
    // I_{1−p}(n−k, k+1) = α/2. The form whose unknown is the smaller of p
    // and 1 − p (judged by the mean (k+1)/(n+1)) is solved, so that the
    // root, found to a few ulp, keeps its relative precision.
    let upper = if successes == trials {
        1.0
    } else if (k + 1.0) / (n + 1.0) < 0.5 {
        beta_quantile(1.0 - 0.5 * alpha, k + 1.0, n - k)?
    } else {
        1.0 - beta_quantile(0.5 * alpha, n - k, k + 1.0)?
    };
    Ok((lower, upper))
}

/// The Wilson score two-sided confidence interval for a binomial
/// proportion from `successes` in `trials` at confidence `level` (see the
/// module documentation).
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] unless 0 < level < 1 and
/// successes ≤ trials with trials > 0.
pub fn wilson_interval(successes: u64, trials: u64, level: f64) -> Result<(f64, f64), Error> {
    check_counts(successes, trials)?;
    let z = two_sided_z(level)?;
    let n = trials as f64;
    let p = successes as f64 / n;
    let z2n = z * z / n;
    let center = (p + 0.5 * z2n) / (1.0 + z2n);
    let half = z / (1.0 + z2n) * libm::sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n));
    // For k = 0 (k = n) the lower (upper) root is exactly 0 (1); rounding
    // would otherwise leave a few ulp.
    let lower = if successes == 0 {
        0.0
    } else {
        (center - half).max(0.0)
    };
    let upper = if successes == trials {
        1.0
    } else {
        (center + half).min(1.0)
    };
    Ok((lower, upper))
}

/// Solves g(x) = 0 for an increasing g on [lo, hi] with g(lo) ≤ 0 ≤ g(hi)
/// by safeguarded Newton iteration with derivative `dg`: a Newton step is
/// taken from the current point when it stays inside the bracket and the
/// previous step shrank the residual fast enough, otherwise the bracket is
/// bisected. Stops when a step, or the bracket, is at most four units in
/// the last place.
fn solve_increasing(
    g: impl Fn(f64) -> Result<f64, Error>,
    dg: impl Fn(f64) -> f64,
    mut lo: f64,
    mut hi: f64,
    start: f64,
    function: &'static str,
) -> Result<f64, Error> {
    let mut x = if start > lo && start < hi {
        start
    } else {
        0.5 * (lo + hi)
    };
    let mut previous_step = hi - lo;
    for _ in 0..ROOT_ITERATIONS {
        let gx = g(x)?;
        if gx == 0.0 {
            return Ok(x);
        }
        if gx < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let slope = dg(x);
        let newton = x - gx / slope;
        let next = if slope > 0.0
            && newton.is_finite()
            && newton > lo
            && newton < hi
            && libm::fabs(2.0 * gx) <= libm::fabs(previous_step * slope)
        {
            newton
        } else {
            lo + 0.5 * (hi - lo)
        };
        let step = next - x;
        previous_step = step;
        x = next;
        let ulp4 = 4.0 * f64::EPSILON * libm::fmax(libm::fabs(lo), libm::fabs(hi));
        if libm::fabs(step) <= 4.0 * f64::EPSILON * libm::fabs(x) || hi - lo <= ulp4 {
            return Ok(x);
        }
    }
    Err(Error::SpecialFunctionNotConverged { function })
}

/// The singular value decomposition of a small dense matrix by the one-sided
/// Jacobi method (M. R. Hestenes, "Inversion of matrices by
/// biorthogonalization and related results", *J. SIAM* 6 (1958) 51–90;
/// J. Demmel and K. Veselić, "Jacobi's method is more accurate than QR",
/// *SIAM J. Matrix Anal. Appl.* 13 (1992) 1204–1245).
///
/// The matrix A (n × p) is given by its p columns. Plane rotations are
/// applied to pairs of columns (i, j) until every pair is orthogonal: with
/// α = |a_i|², β = |a_j|², γ = a_i · a_j, the rotation a_i ← c a_i − s a_j,
/// a_j ← s a_i + c a_j makes the new inner product
/// cs(α − β) + γ(c² − s²) vanish when t = s/c solves t² + 2ζt − 1 = 0 with
/// ζ = (β − α)/(2γ); the root of smaller magnitude,
/// t = sign(ζ)/(|ζ| + √(1 + ζ²)), is taken (the rotation of the classical
/// Jacobi eigenvalue method applied to the Gram matrix AᵀA without forming
/// it). The same rotations accumulated from the identity give V. At
/// convergence (|γ| ≤ nε √(αβ) for every pair, n the number of rows) the columns of AV are
/// σ_k u_k: the singular values are their norms. Working on A instead of
/// AᵀA keeps small singular values accurate relative to the column norms.
#[derive(Debug, Clone)]
pub(crate) struct SingularValueDecomposition {
    /// σ_k u_k: the columns of A V.
    pub(crate) scaled_left: Vec<Vec<f64>>,
    /// The singular values σ_k.
    pub(crate) values: Vec<f64>,
    /// V, by columns: `right[k]` is the right singular vector v_k.
    pub(crate) right: Vec<Vec<f64>>,
}

/// Largest number of sweeps of the one-sided Jacobi method.
const JACOBI_SWEEPS: usize = 100;

impl SingularValueDecomposition {
    pub(crate) fn new(columns: Vec<Vec<f64>>) -> Result<Self, Error> {
        let p = columns.len();
        let rows = columns.first().map_or(1, Vec::len).max(1);
        // Rounding in an inner product of n terms is up to about n ε of the
        // product of the norms, so orthogonality is tested at that level.
        let tolerance = f64::EPSILON * rows as f64;
        let mut a = columns;
        let mut v: Vec<Vec<f64>> = (0..p)
            .map(|k| {
                let mut e = vec![0.0; p];
                if let Some(x) = e.get_mut(k) {
                    *x = 1.0;
                }
                e
            })
            .collect();
        let mut converged = false;
        for _ in 0..JACOBI_SWEEPS {
            let mut rotated = false;
            for i in 0..p {
                for j in (i + 1)..p {
                    let (Some(ai), Some(aj)) = (a.get(i), a.get(j)) else {
                        continue;
                    };
                    let alpha = dot(ai, ai);
                    let beta = dot(aj, aj);
                    let gamma = dot(ai, aj);
                    if gamma == 0.0
                        || libm::fabs(gamma) <= tolerance * libm::sqrt(alpha) * libm::sqrt(beta)
                    {
                        continue;
                    }
                    let zeta = (beta - alpha) / (2.0 * gamma);
                    let t = if zeta >= 0.0 {
                        1.0 / (zeta + libm::hypot(1.0, zeta))
                    } else {
                        -1.0 / (-zeta + libm::hypot(1.0, zeta))
                    };
                    let c = 1.0 / libm::hypot(1.0, t);
                    let s = c * t;
                    // A rotation that rounds to the identity cannot improve
                    // the pair (this happens when one column has shrunk to
                    // the underflow level, as for exactly dependent
                    // columns): the pair is as orthogonal as can be
                    // represented.
                    if s == 0.0 || !s.is_finite() {
                        continue;
                    }
                    rotated = true;
                    rotate(&mut a, i, j, c, s);
                    rotate(&mut v, i, j, c, s);
                }
            }
            if !rotated {
                converged = true;
                break;
            }
        }
        if !converged {
            return Err(Error::SpecialFunctionNotConverged {
                function: "singular value decomposition",
            });
        }
        let values = a.iter().map(|col| libm::sqrt(dot(col, col))).collect();
        Ok(Self {
            scaled_left: a,
            values,
            right: v,
        })
    }

    /// The ratio of the largest to the smallest singular value (infinite if
    /// the smallest is zero).
    pub(crate) fn condition_number(&self) -> f64 {
        let max = self.values.iter().copied().fold(0.0, f64::max);
        let min = self.values.iter().copied().fold(f64::INFINITY, f64::min);
        if min > 0.0 { max / min } else { f64::INFINITY }
    }

    /// Index of the smallest singular value.
    pub(crate) fn smallest(&self) -> usize {
        let mut best = 0;
        let mut value = f64::INFINITY;
        for (k, &s) in self.values.iter().enumerate() {
            if s < value {
                value = s;
                best = k;
            }
        }
        best
    }
}

fn rotate(columns: &mut [Vec<f64>], i: usize, j: usize, c: f64, s: f64) {
    let (left, right) = columns.split_at_mut(j);
    let (Some(ci), Some(cj)) = (left.get_mut(i), right.first_mut()) else {
        return;
    };
    for (x, y) in ci.iter_mut().zip(cj.iter_mut()) {
        let (xi, yj) = (*x, *y);
        *x = c * xi - s * yj;
        *y = s * xi + c * yj;
    }
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn svd_reproduces_a_known_matrix() {
        // A = [[3, 0], [4, 5]] (rows), AᵀA = [[25, 20], [20, 25]] with
        // eigenvalues 45 and 5: singular values √45 and √5.
        let svd = SingularValueDecomposition::new(vec![vec![3.0, 4.0], vec![0.0, 5.0]]).unwrap();
        let mut values = svd.values.clone();
        values.sort_by(f64::total_cmp);
        assert!((values[0] - 5f64.sqrt()).abs() < 1e-14);
        assert!((values[1] - 45f64.sqrt()).abs() < 1e-14);
        assert!((svd.condition_number() - 3.0).abs() < 1e-14);
        // A V = U Σ: check A v_k = scaled_left_k.
        for k in 0..2 {
            let v = &svd.right[k];
            let av = [3.0 * v[0], 4.0 * v[0] + 5.0 * v[1]];
            for i in 0..2 {
                assert!((av[i] - svd.scaled_left[k][i]).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn svd_of_normalized_equal_columns_is_singular() {
        let a = 0.123_456_789_f64;
        let b = -3.987_654_321_f64;
        let na = (3.0 * a * a).sqrt();
        let nb = (3.0 * b * b).sqrt();
        let svd = SingularValueDecomposition::new(vec![vec![a / na; 3], vec![b / nb; 3]]);
        let svd = svd.unwrap();
        assert!(svd.condition_number() > 1e14, "{:?}", svd.values);
    }

    #[test]
    fn svd_of_proportional_columns_is_singular() {
        let svd =
            SingularValueDecomposition::new(vec![vec![1.0, 2.0, 3.0], vec![-2.0, -4.0, -6.0]])
                .unwrap();
        assert!(svd.condition_number() > 1e14);
    }
}
