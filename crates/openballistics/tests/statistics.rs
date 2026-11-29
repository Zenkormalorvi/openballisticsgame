// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the statistical functions. Expected values come from closed
//! forms (the incomplete beta function for integer parameters from its
//! definition, DLMF 8.17.1; the Cauchy and ν = 2 Student-t distributions;
//! the Clopper–Pearson limits for k = 0 and k = n), from symmetry relations
//! (DLMF 8.17.4), and from numerical quadrature of the densities in this
//! file, never from the functions' own output.

use std::f64::consts::PI;

use openballistics::statistics::{
    RandomSource, beta_quantile, clopper_pearson_interval, normal_cdf, normal_deviate,
    normal_quantile, regularized_incomplete_beta, student_t_cdf, student_t_quantile,
    uniform_deviate, wilson_interval,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// Adaptive Simpson quadrature of `f` on [a, b] to absolute tolerance
/// `tolerance` (Richardson-corrected, recursion depth at most 60).
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tolerance: f64) -> f64 {
    #[allow(clippy::too_many_arguments)]
    fn step(
        f: &dyn Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        tolerance: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
        let delta = left + right - whole;
        if depth >= 60 || delta.abs() <= 15.0 * tolerance {
            return left + right + delta / 15.0;
        }
        step(f, a, m, fa, flm, fm, left, 0.5 * tolerance, depth + 1)
            + step(f, m, b, fm, frm, fb, right, 0.5 * tolerance, depth + 1)
    }
    let (fa, fb, fm) = (f(a), f(b), f(0.5 * (a + b)));
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    step(f, a, b, fa, fm, fb, whole, tolerance, 0)
}

/// Γ(x) for x a positive multiple of ½, from Γ(½) = √π, Γ(1) = 1 and
/// Γ(x + 1) = x Γ(x).
fn gamma_half_integer(x: f64) -> f64 {
    let mut g = if (x * 2.0) as u64 % 2 == 1 {
        PI.sqrt()
    } else {
        1.0
    };
    let mut y = if (x * 2.0) as u64 % 2 == 1 { 0.5 } else { 1.0 };
    while y < x - 0.25 {
        g *= y;
        y += 1.0;
    }
    g
}

#[test]
fn normal_cdf_exact_values_and_symmetry() {
    assert_eq!(normal_cdf(0.0), 0.5);
    for &x in &[0.1, 0.5, 1.0, 1.959_963_984_540_054, 3.0, 6.0] {
        let sum = normal_cdf(x) + normal_cdf(-x);
        assert!((sum - 1.0).abs() <= 2e-16, "Φ({x}) + Φ(−{x}) = {sum}");
    }
}

#[test]
fn normal_cdf_matches_quadrature_of_the_density() {
    let density = |t: f64| (-0.5 * t * t).exp() / (2.0 * PI).sqrt();
    for &x in &[0.3, 1.0, 2.5, 4.0] {
        let expected = 0.5 + simpson(&density, 0.0, x, 1e-15);
        let got = normal_cdf(x);
        assert!(
            (got - expected).abs() <= 1e-14,
            "Φ({x}) = {got}, quadrature {expected}"
        );
    }
}

#[test]
fn normal_quantile_round_trips() {
    for &p in &[
        1e-300, 1e-100, 1e-20, 1e-6, 0.001, 0.025, 0.2, 0.5, 0.7, 0.975, 0.999, 0.999_999,
    ] {
        let x = normal_quantile(p).unwrap();
        let back = normal_cdf(x);
        // The quantile is found to a few units in the last place of x; an
        // error δx changes Φ by the relative amount (φ/Φ) δx, which for
        // large |x| is about |x| δx. The bound allows 8 ulp of x, plus
        // 10⁻¹⁴ for the rounding of Φ itself. Lower tail: Φ is accurate
        // relatively; upper tail: compare 1 − p.
        let tolerance = 1e-14 + 8.0 * f64::EPSILON * (1.0 + x * x);
        if p <= 0.5 {
            assert!(
                (back - p).abs() <= tolerance * p,
                "p = {p}: Φ(Φ⁻¹(p)) = {back}"
            );
        } else {
            let q = normal_cdf(-x);
            assert!(
                (q - (1.0 - p)).abs() <= tolerance * (1.0 - p),
                "p = {p}: 1 − Φ(Φ⁻¹(p)) = {q}"
            );
        }
    }
    assert_eq!(normal_quantile(0.5).unwrap(), 0.0);
    for &x in &[-5.0, -1.0, 0.25, 2.0] {
        assert!((normal_quantile(normal_cdf(x)).unwrap() - x).abs() <= 1e-13 * x.abs().max(1.0));
    }
    assert!(normal_quantile(0.0).is_err());
    assert!(normal_quantile(1.0).is_err());
}

#[test]
fn incomplete_beta_closed_forms() {
    for &x in &[0.0, 0.01, 0.2, 0.5, 0.77, 0.99, 1.0] {
        // DLMF 8.17.1 with a = b = 1: B_x = x, B = 1.
        let got = regularized_incomplete_beta(x, 1.0, 1.0).unwrap();
        assert!((got - x).abs() <= 1e-15, "I_{x}(1,1) = {got}");
        for &a in &[0.5, 2.0, 7.5] {
            // b = 1: B_x = x^a/a, B = 1/a.
            let got = regularized_incomplete_beta(x, a, 1.0).unwrap();
            let expected = x.powf(a);
            assert!(
                (got - expected).abs() <= 1e-14 * expected.max(1e-300) + 1e-300,
                "I_{x}({a},1) = {got}, expected {expected}"
            );
            // a = 1: B_x = (1 − (1−x)^b)/b, B = 1/b.
            let b = a;
            let got = regularized_incomplete_beta(x, 1.0, b).unwrap();
            let expected = 1.0 - (1.0 - x).powf(b);
            assert!(
                (got - expected).abs() <= 1e-14,
                "I_{x}(1,{b}) = {got}, expected {expected}"
            );
        }
    }
}

#[test]
fn incomplete_beta_symmetry_and_quadrature() {
    for &(a, b) in &[(2.5, 3.5), (10.0, 4.0), (3.0, 30.0), (40.0, 41.0)] {
        // The integrand scaled to 1 at its mode, so that the absolute
        // quadrature tolerance is meaningful.
        let mode: f64 = (a - 1.0) / (a + b - 2.0);
        let peak = mode.powf(a - 1.0) * (1.0 - mode).powf(b - 1.0);
        let integrand = move |t: f64| t.powf(a - 1.0) * (1.0 - t).powf(b - 1.0) / peak;
        let norm = simpson(&integrand, 0.0, 1.0, 1e-14);
        for &x in &[0.05, 0.3, 0.5, 0.62, 0.9] {
            let i = regularized_incomplete_beta(x, a, b).unwrap();
            let j = regularized_incomplete_beta(1.0 - x, b, a).unwrap();
            assert!((i + j - 1.0).abs() <= 1e-14, "8.17.4 at x = {x}");
            let quadrature = simpson(&integrand, 0.0, x, 1e-14) / norm;
            assert!(
                (i - quadrature).abs() <= 1e-12,
                "I_{x}({a},{b}) = {i}, quadrature {quadrature}"
            );
        }
    }
}

#[test]
fn beta_quantile_inverts_the_closed_form() {
    for &(q, a) in &[(0.001, 2.0), (0.3, 0.5), (0.9, 9.0)] {
        // I_x(a, 1) = x^a, so the quantile is q^(1/a).
        let x = beta_quantile(q, a, 1.0).unwrap();
        let expected = q.powf(1.0 / a);
        assert!((x - expected).abs() <= 1e-14 * expected);
    }
}

#[test]
fn student_t_cdf_matches_quadrature_of_the_density() {
    for &nu in &[1.0, 2.0, 3.0, 5.0, 10.0, 30.0] {
        let c = gamma_half_integer(0.5 * (nu + 1.0))
            / ((nu * PI).sqrt() * gamma_half_integer(0.5 * nu));
        let density = move |s: f64| c * (1.0 + s * s / nu).powf(-0.5 * (nu + 1.0));
        for &t in &[0.1, 0.7, 1.5, 3.0, 8.0] {
            let expected = 0.5 + simpson(&density, 0.0, t, 1e-15);
            let got = student_t_cdf(t, nu).unwrap();
            assert!(
                (got - expected).abs() <= 1e-13,
                "ν = {nu}, F({t}) = {got}, quadrature {expected}"
            );
            let lower = student_t_cdf(-t, nu).unwrap();
            assert!((lower - (1.0 - expected)).abs() <= 1e-13);
        }
    }
}

#[test]
fn student_t_closed_forms() {
    for &t in &[-30.0_f64, -2.0, -0.3, 0.0, 0.4, 1.0, 12.0, 1e6] {
        // ν = 1: the Cauchy distribution, F(t) = ½ + atan(t)/π.
        let cauchy = 0.5 + t.atan() / PI;
        assert!((student_t_cdf(t, 1.0).unwrap() - cauchy).abs() <= 1e-15);
        // ν = 2: F(t) = ½ + t / (2√(2 + t²)).
        let two = 0.5 + t / (2.0 * (2.0 + t * t).sqrt());
        assert!((student_t_cdf(t, 2.0).unwrap() - two).abs() <= 1e-15);
    }
    for &p in &[0.001, 0.05, 0.3, 0.5, 0.9, 0.975] {
        // Inverses of the closed forms.
        let cauchy = (PI * (p - 0.5)).tan();
        let got = student_t_quantile(p, 1.0).unwrap();
        assert!((got - cauchy).abs() <= 1e-13 * cauchy.abs().max(1.0));
        let two = (2.0 * p - 1.0) / (2.0 * p * (1.0 - p)).sqrt();
        let got = student_t_quantile(p, 2.0).unwrap();
        assert!((got - two).abs() <= 1e-13 * two.abs().max(1.0));
    }
}

#[test]
fn student_t_approaches_the_normal_distribution() {
    // F_ν(t) − Φ(t) = −φ(t)(t³ + t)/(4ν) + O(ν⁻²); |φ(t)(t³ + t)/4| < 0.2, so
    // at ν = 10⁷ the difference is below 2 × 10⁻⁸.
    for &t in &[-3.0, -1.0, 0.5, 2.0] {
        let f = student_t_cdf(t, 1e7).unwrap();
        assert!((f - normal_cdf(t)).abs() <= 2e-8);
    }
    let q = student_t_quantile(0.975, 1e7).unwrap();
    assert!((q - normal_quantile(0.975).unwrap()).abs() <= 1e-6);
}

#[test]
fn student_t_quantile_round_trips() {
    for &nu in &[1.5, 4.0, 17.0, 200.0] {
        for &p in &[1e-10, 0.01, 0.2, 0.6, 0.99] {
            let t = student_t_quantile(p, nu).unwrap();
            let back = student_t_cdf(t, nu).unwrap();
            let tail = if p <= 0.5 { p } else { 1.0 - p };
            assert!((back - p).abs() <= 1e-13 * tail, "ν = {nu}, p = {p}");
        }
    }
}

#[test]
fn clopper_pearson_limits_at_the_extremes() {
    // k = 0: I_p(1, n) = 1 − (1 − p)ⁿ = 1 − α/2 gives p_U = 1 − (α/2)^(1/n);
    // k = n: I_p(n, 1) = pⁿ = α/2 gives p_L = (α/2)^(1/n).
    let (n, level) = (50_u64, 0.95);
    let alpha2: f64 = 0.025;
    let (lo, hi) = clopper_pearson_interval(0, n, level).unwrap();
    assert_eq!(lo, 0.0);
    assert!((hi - (1.0 - alpha2.powf(1.0 / 50.0))).abs() <= 1e-14);
    let (lo, hi) = clopper_pearson_interval(n, n, level).unwrap();
    assert_eq!(hi, 1.0);
    assert!((lo - alpha2.powf(1.0 / 50.0)).abs() <= 1e-14);
}

/// Binomial tail sums by direct summation of the probability mass
/// function, in logarithms.
fn binomial_cdf(k: u64, n: u64, p: f64) -> f64 {
    let mut total = 0.0;
    let mut ln_choose = 0.0_f64;
    for j in 0..=k {
        if j > 0 {
            ln_choose += ((n - j + 1) as f64).ln() - (j as f64).ln();
        }
        total += (ln_choose + j as f64 * p.ln() + (n - j) as f64 * (1.0 - p).ln()).exp();
    }
    total
}

#[test]
fn clopper_pearson_limits_solve_the_binomial_tail_equations() {
    // P(X ≥ k | p_L) = α/2 and P(X ≤ k | p_U) = α/2, by direct summation.
    for &(k, n) in &[(1_u64, 10_u64), (7, 40), (380, 400), (512, 1000)] {
        let (lo, hi) = clopper_pearson_interval(k, n, 0.9).unwrap();
        let upper_tail = 1.0 - binomial_cdf(k - 1, n, lo);
        assert!(
            (upper_tail - 0.05).abs() <= 1e-12,
            "k={k} n={n}: {upper_tail}"
        );
        let lower_tail = binomial_cdf(k, n, hi);
        assert!(
            (lower_tail - 0.05).abs() <= 1e-12,
            "k={k} n={n}: {lower_tail}"
        );
    }
}

#[test]
fn wilson_interval_solves_the_score_equation() {
    // Each limit p satisfies (p̂ − p)² = z² p(1 − p)/n.
    let z = normal_quantile(0.975).unwrap();
    for &(k, n) in &[(3_u64, 20_u64), (50, 100), (99, 100)] {
        let (lo, hi) = wilson_interval(k, n, 0.95).unwrap();
        let phat = k as f64 / n as f64;
        for p in [lo, hi] {
            let lhs = (phat - p).powi(2);
            let rhs = z * z * p * (1.0 - p) / n as f64;
            assert!((lhs - rhs).abs() <= 1e-15, "k={k} n={n} p={p}");
        }
    }
}

struct Fixed(Vec<u64>);

impl RandomSource for Fixed {
    fn next_u64(&mut self) -> u64 {
        self.0.remove(0)
    }
}

#[test]
fn deviates_follow_their_definitions() {
    assert_eq!(uniform_deviate(&mut Fixed(vec![0])), 0.0);
    assert_eq!(
        uniform_deviate(&mut Fixed(vec![u64::MAX])),
        1.0 - 2f64.powi(-53)
    );
    assert_eq!(uniform_deviate(&mut Fixed(vec![1 << 63])), 0.5);
    // u = ¼ and ⅛: U₁ = 1 − ¼, U₂ = ⅛.
    let x = normal_deviate(&mut Fixed(vec![1 << 62, 1 << 61]));
    let expected = (-2.0 * 0.75_f64.ln()).sqrt() * (2.0 * PI * 0.125).cos();
    assert!((x - expected).abs() <= 1e-15);
}

#[test]
fn normal_deviates_have_unit_variance() {
    // 10⁵ deviates: the sample mean has standard error 1/√N ≈ 0.0032 and the
    // sample variance √(2/N) ≈ 0.0045 (fourth moment 3). Bounds at 4σ.
    let mut rng = ChaCha20Rng::seed_from_u64(20_261_129);
    let n = 100_000;
    let xs: Vec<f64> = (0..n)
        .map(|_| normal_deviate(&mut || rng.next_u64()))
        .collect();
    let mean = xs.iter().sum::<f64>() / n as f64;
    let var = xs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64;
    assert!(mean.abs() <= 4.0 / (n as f64).sqrt(), "mean {mean}");
    assert!(
        (var - 1.0).abs() <= 4.0 * (2.0 / n as f64).sqrt(),
        "variance {var}"
    );
}

#[test]
fn normal_cdf_is_accurate_far_in_the_lower_tail() {
    // Φ(−x) = φ(x)/x · Σ_{k=0}^{K} (−1)^k (2k−1)!!/x^(2k) + R: repeated
    // integration by parts of ∫_x^∞ φ(s) ds (φ′(s) = −s φ(s)) gives an
    // alternating asymptotic series whose remainder is bounded by the first
    // neglected term. The terms shrink while 2k + 1 < x²; summing until a
    // term is below 10⁻²⁰ of the sum (reached for x ≥ 10.5 well before the
    // smallest term, about e^(−x²/2)) leaves a negligible remainder. The x
    // are chosen so that x²/2 is exact; exp and √(2π) contribute about
    // 2 ulp, so the bound is 8 ulp.
    for &x in &[10.5_f64, 20.0, 30.0, 37.0] {
        let phi = (-0.5 * x * x).exp() / (2.0 * PI).sqrt();
        let mut sum = 0.0;
        let mut term = 1.0_f64;
        let mut k = 0.0;
        while term.abs() > 1e-20 {
            sum += term;
            term *= -(2.0 * k + 1.0) / (x * x);
            k += 1.0;
        }
        let expected = phi / x * sum;
        let got = normal_cdf(-x);
        assert!(
            (got - expected).abs() <= 8.0 * f64::EPSILON * expected,
            "Φ(−{x}) = {got:e}, expected {expected:e} ({} ulp)",
            (got - expected).abs() / (f64::EPSILON * expected)
        );
    }
}

#[test]
fn incomplete_beta_closed_forms_at_large_parameters() {
    // DLMF 8.17.1 with b = 1 or a = 1 (as above) at a, b = 10⁶, where the
    // ln Γ values reach 1.3 × 10⁷. x near 1 is given through 1 − x exactly.
    let big = 1e6;
    for &d in &[1e-7_f64, 1e-6, 3e-6] {
        let x = 1.0 - d;
        let expected = (big * (x - 1.0).ln_1p()).exp();
        let got = regularized_incomplete_beta(x, big, 1.0).unwrap();
        assert!(
            (got - expected).abs() <= 1e-13 * expected,
            "x^a: {got} vs {expected}"
        );
        let x = d;
        let expected = -(big * (-x).ln_1p()).exp_m1();
        let got = regularized_incomplete_beta(x, 1.0, big).unwrap();
        assert!(
            (got - expected).abs() <= 1e-13 * expected,
            "1 − (1−x)^b: {got} vs {expected}"
        );
    }
    let q = 0.3;
    let x = beta_quantile(q, big, 1.0).unwrap();
    let expected = (q.ln() / big).exp();
    assert!((x - expected).abs() <= 4.0 * f64::EPSILON);
}

#[test]
fn incomplete_beta_matches_the_binomial_sum_at_large_parameters() {
    // For integer k ≥ 1 and m: I_p(k, m) = P(X ≥ k) for X ~ Bin(k + m − 1, p)
    // (module documentation of the statistics functions), so
    // I_p(6, 10⁶) = 1 − Σ_{j<6} C(n, j) pʲ (1 − p)^(n−j), n = 10⁶ + 5, here
    // by direct summation in logarithms. Both parameters large: I_x(a, a)
    // = ½ at x = ½ by the symmetry DLMF 8.17.4.
    let (k, m) = (6.0_f64, 1e6_f64);
    let n = k + m - 1.0;
    for &p in &[2e-6_f64, 6e-6, 1.2e-5] {
        let mut ln_choose = 0.0_f64;
        let mut below = 0.0;
        for j in 0..6 {
            let jf = f64::from(j);
            if j > 0 {
                ln_choose += (n - jf + 1.0).ln() - jf.ln();
            }
            below += (ln_choose + jf * p.ln() + (n - jf) * (-p).ln_1p()).exp();
        }
        let expected = 1.0 - below;
        let got = regularized_incomplete_beta(p, k, m).unwrap();
        assert!(
            (got - expected).abs() <= 1e-13 * expected.min(1.0 - expected),
            "I_{p}(6, 1e6) = {got}, binomial {expected}"
        );
        // And the quantile inverts it.
        let x = beta_quantile(got, k, m).unwrap();
        assert!((x - p).abs() <= 1e-13 * p, "quantile {x} vs {p}");
    }
    for &a in &[50.0, 1e4, 1e6, 1e7, 1e8] {
        let half = regularized_incomplete_beta(0.5, a, a).unwrap();
        assert!((half - 0.5).abs() <= 1e-14, "I_½({a},{a}) = {half}");
    }
}

#[test]
fn student_t_at_large_degrees_of_freedom_follows_its_expansion() {
    // With c_ν = Γ((ν+1)/2)/(√(νπ) Γ(ν/2)) = (2π)^(−½)(1 − 1/(4ν) + O(ν⁻²))
    // and −((ν+1)/2) ln(1 + t²/ν) = −t²/2 − t²/(2ν) + t⁴/(4ν) + O(ν⁻²), the
    // density is φ(t)[1 + (t⁴ − 2t² − 1)/(4ν)] + O(ν⁻²); with
    // ∫φ s² = Φ − tφ and ∫φ s⁴ = 3Φ − (t³ + 3t)φ this integrates to
    // F_ν(t) = Φ(t) − φ(t)(t³ + t)/(4ν) + O(ν⁻²). The O(ν⁻²) term is of the
    // order of (t⁸/32) φ(t)/ν², below 10⁻¹⁸ at ν = 10⁹ for |t| ≤ 3.
    let nu = 1e9;
    for &t in &[-3.0_f64, -1.0, -0.25, 0.4, 2.0] {
        let phi = (-0.5 * t * t).exp() / (2.0 * PI).sqrt();
        let expected = normal_cdf(t) - phi * (t.powi(3) + t) / (4.0 * nu);
        let got = student_t_cdf(t, nu).unwrap();
        assert!(
            (got - expected).abs() <= 1e-14 * expected.min(1.0 - expected).max(1e-3),
            "F({t}) = {got}, expansion {expected}"
        );
    }
    // The quantile at ν = 10⁶ round-trips to 10⁻¹⁴.
    for &p in &[0.4, 0.025, 0.9] {
        let t = student_t_quantile(p, 1e6).unwrap();
        let back = student_t_cdf(t, 1e6).unwrap();
        assert!(
            (back - p).abs() <= 1e-14 * p.min(1.0 - p) + 1e-16,
            "p = {p}: {back}"
        );
    }
}

#[test]
fn binomial_intervals_at_the_extremes() {
    // Clopper–Pearson, k = 1: I_p(1, n) = 1 − (1 − p)ⁿ = α/2 gives
    // p_L = 1 − (1 − α/2)^(1/n); k = n − 1 upper: I_{1−p}(1, n) = α/2
    // (DLMF 8.17.4) gives p_U = (1 − α/2)^(1/n).
    let n = 400_u64;
    let a2: f64 = 0.025;
    let (lo, _) = clopper_pearson_interval(1, n, 0.95).unwrap();
    let expected = -((-a2).ln_1p() / n as f64).exp_m1();
    assert!(
        (lo - expected).abs() <= 1e-14 * expected,
        "{lo} vs {expected}"
    );
    let (_, hi) = clopper_pearson_interval(n - 1, n, 0.95).unwrap();
    let expected = ((-a2).ln_1p() / n as f64).exp();
    assert!((hi - expected).abs() <= 1e-15, "{hi} vs {expected}");
    // Wilson: the roots for k = 0 and k = n are exactly 0 and 1.
    assert_eq!(wilson_interval(0, 30, 0.95).unwrap().0, 0.0);
    assert_eq!(wilson_interval(30, 30, 0.95).unwrap().1, 1.0);
}

#[test]
fn clopper_pearson_upper_limit_for_no_successes_in_many_trials() {
    // k = 0: I_p(1, n) = 1 − (1 − p)ⁿ = 1 − α/2, so p_U = 1 − (α/2)^(1/n),
    // formed without cancellation as −expm1(ln(α/2)/n).
    let n = 1_000_000_u64;
    let (lo, hi) = clopper_pearson_interval(0, n, 0.95).unwrap();
    assert_eq!(lo, 0.0);
    let expected = -(0.025_f64.ln() / n as f64).exp_m1();
    assert!(
        (hi - expected).abs() <= 1e-14 * expected,
        "{hi} vs {expected}"
    );
}

#[test]
fn normal_quantile_is_relatively_accurate_near_the_median() {
    // Φ(x) = ½ + x/√(2π) − x³/(6√(2π)) + …, so Φ⁻¹(½ + δ) = √(2π) δ (1 + O(δ²));
    // at |δ| ≤ 10⁻⁸ the cubic term is below 10⁻¹⁵ relative. δ = p − ½ is
    // exact for these p.
    for &p in &[0.5 + 1e-10, 0.5 - 1e-12, 0.5 + 3e-9] {
        let delta = p - 0.5;
        let expected = (2.0 * PI).sqrt() * delta;
        let got = normal_quantile(p).unwrap();
        assert!(
            (got - expected).abs() <= 1e-14 * expected.abs(),
            "Φ⁻¹({p}) = {got:e}, expected {expected:e}"
        );
    }
}
