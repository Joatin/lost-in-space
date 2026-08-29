//! Optical distortion, as a polynomial correction to pixel coordinates.
//!
//! A gnomonic projection describes an ideal lens. A real one bends the field:
//! a star near the corner lands a little off where a pure TAN model says it
//! should, by an amount that grows with distance from the optical axis. On the
//! frames this was built against that residual is about a pixel -- small, but
//! systematic, and it does not average away with more stars.
//!
//! The correction is the same one the FITS SIP convention uses: two
//! polynomials giving the pixel offset between where a star was measured and
//! where the linear model expects it.
//!
//! ```text
//! corrected_x = x + sum over p,q of  a[p][q] * u^p * v^q
//! corrected_y = y + sum over p,q of  b[p][q] * u^p * v^q
//! ```
//!
//! where `u`, `v` are offsets from a reference pixel. Only terms with
//! `2 <= p + q <= order` appear: a constant offset is the reference pixel's job
//! and a linear one is the `CD` matrix's, so including either would make the
//! fit degenerate.
//!
//! # Using it afterwards
//!
//! The model is kept alongside the solution rather than baked into it, so it
//! can be applied to anything measured on the same optics later --
//! [`Distortion::correct`] takes a measured pixel to its undistorted position,
//! and [`Distortion::distort`] goes the other way.

use crate::primitives::linear_system::solve_symmetric;

/// Highest polynomial order supported.
///
/// Fourth order already has twelve free parameters per axis. Beyond that a fit
/// starts describing the particular stars it was given rather than the lens.
pub const MAX_ORDER: usize = 4;

/// Number of terms with `2 <= p + q <= MAX_ORDER`.
pub const MAX_TERMS: usize = 12;

/// Every `(p, q)` exponent pair up to [`MAX_ORDER`], lowest degree first.
///
/// A lower order is a prefix of this, which is what lets [`basis`] hand back a
/// slice of it rather than building a list. That matters more than it looks:
/// `offset` is called for every catalogue star of every hypothesis, and again
/// for each step of the inverse iteration, so allocating there ran into
/// millions of allocations per solve.
const EXPONENTS: [(u32, u32); MAX_TERMS] = [
    (2, 0),
    (1, 1),
    (0, 2),
    (3, 0),
    (2, 1),
    (1, 2),
    (0, 3),
    (4, 0),
    (3, 1),
    (2, 2),
    (1, 3),
    (0, 4),
];

/// The `(p, q)` exponent pairs for a given order, lowest degree first.
fn basis(order: usize) -> &'static [(u32, u32)] {
    let terms = match order.min(MAX_ORDER) {
        0 | 1 => 0,
        2 => 3,
        3 => 7,
        _ => MAX_TERMS,
    };
    &EXPONENTS[..terms]
}

/// A polynomial distortion model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Distortion {
    order: u8,
    terms: u8,
    /// Pixel the polynomial is centred on, normally the image centre.
    reference: [f64; 2],
    /// Divisor bringing `u`, `v` into roughly `-1..1`.
    ///
    /// Without it a fourth-order term reaches `3500^4`, and the normal
    /// equations lose all their significant digits.
    scale: f64,
    x: [f64; MAX_TERMS],
    y: [f64; MAX_TERMS],
}

impl Distortion {
    /// A model that does nothing.
    pub fn none(reference: [f64; 2], scale: f64) -> Self {
        Self {
            order: 0,
            terms: 0,
            reference,
            scale: if scale > 0.0 { scale } else { 1.0 },
            x: [0.0; MAX_TERMS],
            y: [0.0; MAX_TERMS],
        }
    }

    /// The polynomial order this model was fitted at.
    pub fn order(&self) -> usize {
        usize::from(self.order)
    }

    /// Whether this model corrects nothing.
    pub fn is_identity(&self) -> bool {
        self.terms == 0
    }

    /// The polynomial coefficients for each axis, paired with their exponents.
    ///
    /// Exposed so the model can be written out or applied elsewhere; the
    /// exponents refer to `(x - reference_x) / scale` and likewise for `y`.
    pub fn coefficients(&self) -> Vec<((u32, u32), f64, f64)> {
        basis(self.order())
            .iter()
            .enumerate()
            .map(|(index, exponents)| (*exponents, self.x[index], self.y[index]))
            .collect()
    }

    /// The pixel the polynomial is centred on, where it corrects nothing.
    pub fn reference(&self) -> [f64; 2] {
        self.reference
    }

    /// The divisor bringing pixel offsets into roughly `-1..1` for the fit.
    pub fn scale(&self) -> f64 {
        self.scale
    }

    /// Fits a model taking measured pixels to where the linear model wants them.
    ///
    ///
    /// Each sample is `(measured_x, measured_y, target_x, target_y)`. Needs
    /// comfortably more samples than the polynomial has free parameters, or it
    /// will fit the noise; the caller is expected to have hundreds.
    pub fn fit(
        samples: &[(f64, f64, f64, f64)],
        order: usize,
        reference: [f64; 2],
        scale: f64,
    ) -> Option<Self> {
        Self::fit_weighted(samples, &vec![1.0; samples.len()], order, reference, scale)
    }

    /// [`Distortion::fit`], with each sample weighted by its inverse variance.
    pub fn fit_weighted(
        samples: &[(f64, f64, f64, f64)],
        weights: &[f64],
        order: usize,
        reference: [f64; 2],
        scale: f64,
    ) -> Option<Self> {
        if weights.len() != samples.len() {
            return None;
        }
        let exponents = basis(order);
        let terms = exponents.len();
        if terms == 0 || samples.len() < terms * 3 {
            return None;
        }
        let scale = if scale > 0.0 { scale } else { 1.0 };

        let mut normal = vec![vec![0.0f64; terms]; terms];
        let mut rhs_x = vec![0.0f64; terms];
        let mut rhs_y = vec![0.0f64; terms];
        let mut row = vec![0.0f64; terms];

        for ((x, y, target_x, target_y), weight) in samples.iter().zip(weights) {
            let u = (x - reference[0]) / scale;
            let v = (y - reference[1]) / scale;
            for (slot, (p, q)) in exponents.iter().enumerate() {
                row[slot] = u.powi(*p as i32) * v.powi(*q as i32);
            }

            let offset_x = target_x - x;
            let offset_y = target_y - y;
            for i in 0..terms {
                for j in 0..terms {
                    normal[i][j] += weight * row[i] * row[j];
                }
                rhs_x[i] += weight * row[i] * offset_x;
                rhs_y[i] += weight * row[i] * offset_y;
            }
        }

        let solved_x = solve_symmetric(&normal, &rhs_x)?;
        let solved_y = solve_symmetric(&normal, &rhs_y)?;

        let mut model = Self::none(reference, scale);
        model.order = order.min(MAX_ORDER) as u8;
        model.terms = terms as u8;
        model.x[..terms].copy_from_slice(&solved_x);
        model.y[..terms].copy_from_slice(&solved_y);
        Some(model)
    }

    /// The offset this model adds at a pixel.
    pub fn offset(&self, x: f64, y: f64) -> (f64, f64) {
        if self.is_identity() {
            return (0.0, 0.0);
        }
        let u = (x - self.reference[0]) / self.scale;
        let v = (y - self.reference[1]) / self.scale;

        let mut offset_x = 0.0;
        let mut offset_y = 0.0;
        for (slot, (p, q)) in basis(self.order()).iter().enumerate() {
            let term = u.powi(*p as i32) * v.powi(*q as i32);
            offset_x += self.x[slot] * term;
            offset_y += self.y[slot] * term;
        }
        (offset_x, offset_y)
    }

    /// Takes a measured pixel to its undistorted position.
    pub fn correct(&self, x: f64, y: f64) -> (f64, f64) {
        let (offset_x, offset_y) = self.offset(x, y);
        (x + offset_x, y + offset_y)
    }

    /// Takes an undistorted position back to where it would be measured.
    ///
    /// The polynomial has no closed-form inverse, but the correction is small
    /// compared with the field, so subtracting it at the current estimate
    /// converges in a handful of passes.
    pub fn distort(&self, x: f64, y: f64) -> (f64, f64) {
        if self.is_identity() {
            return (x, y);
        }
        let (mut guess_x, mut guess_y) = (x, y);
        for _ in 0..24 {
            let (offset_x, offset_y) = self.offset(guess_x, guess_y);
            // Stop on how far correcting the guess lands from the target, not
            // on how far the guess moved: near the corners the polynomial's
            // gradient is steep enough that a small step still leaves a larger
            // error behind.
            let error = (guess_x + offset_x - x).hypot(guess_y + offset_y - y);
            if error < 1e-10 {
                break;
            }
            guess_x = x - offset_x;
            guess_y = y - offset_y;
        }
        (guess_x, guess_y)
    }

    /// The largest correction anywhere in an image of this size, in pixels.
    ///
    /// Distortion is worst at the corners, and this is the number worth
    /// reporting: it says whether modelling it was worth the parameters.
    pub fn peak_correction(&self, width: f64, height: f64) -> f64 {
        let mut worst = 0.0f64;
        for step in 0..=20 {
            let fraction = f64::from(step) / 20.0;
            for (x, y) in [
                (fraction * width, 0.0),
                (fraction * width, height),
                (0.0, fraction * height),
                (width, fraction * height),
            ] {
                let (offset_x, offset_y) = self.offset(x, y);
                worst = worst.max(offset_x.hypot(offset_y));
            }
        }
        worst
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng, rngs::StdRng};

    const WIDTH: f64 = 4000.0;
    const HEIGHT: f64 = 3000.0;
    const REFERENCE: [f64; 2] = [2000.0, 1500.0];
    const SCALE: f64 = 2500.0;

    /// A barrel-like distortion: radial, growing with the square of the radius.
    fn truth(x: f64, y: f64, strength: f64) -> (f64, f64) {
        let u = (x - REFERENCE[0]) / SCALE;
        let v = (y - REFERENCE[1]) / SCALE;
        let r2 = u * u + v * v;
        (
            x + strength * u * r2 * SCALE / 10.0,
            y + strength * v * r2 * SCALE / 10.0,
        )
    }

    fn samples(strength: f64, seed: u64, count: usize) -> Vec<(f64, f64, f64, f64)> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let x: f64 = rng.random_range(0.0..WIDTH);
                let y: f64 = rng.random_range(0.0..HEIGHT);
                let (target_x, target_y) = truth(x, y, strength);
                (x, y, target_x, target_y)
            })
            .collect()
    }

    #[test]
    fn basis_has_the_expected_terms() {
        assert_eq!(basis(1).len(), 0, "linear terms belong to the CD matrix");
        assert_eq!(basis(2).len(), 3);
        assert_eq!(basis(3).len(), 7);
        assert_eq!(basis(4).len(), MAX_TERMS);
    }

    #[test]
    fn identity_model_changes_nothing() {
        let model = Distortion::none(REFERENCE, SCALE);
        assert!(model.is_identity());
        assert_eq!(model.correct(123.0, 456.0), (123.0, 456.0));
        assert_eq!(model.distort(123.0, 456.0), (123.0, 456.0));
        assert_eq!(model.peak_correction(WIDTH, HEIGHT), 0.0);
    }

    /// A third-order fit must reproduce a cubic distortion essentially exactly.
    #[test]
    fn recovers_a_known_distortion() {
        let data = samples(1.0, 1, 500);
        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).expect("fit succeeds");

        let mut worst = 0.0f64;
        for (x, y, target_x, target_y) in &data {
            let (corrected_x, corrected_y) = model.correct(*x, *y);
            worst = worst.max((corrected_x - target_x).hypot(corrected_y - target_y));
        }
        assert!(worst < 1e-6, "worst residual {worst} px");
    }

    /// The fit must reduce a real residual, not merely absorb noise.
    #[test]
    fn fitting_reduces_the_residual() {
        let data = samples(1.0, 2, 400);
        let before = data
            .iter()
            .map(|(x, y, tx, ty)| (tx - x).hypot(ty - y))
            .fold(0.0, f64::max);
        assert!(before > 1.0, "test distortion is too small to matter");

        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).unwrap();
        let after = data
            .iter()
            .map(|(x, y, tx, ty)| {
                let (cx, cy) = model.correct(*x, *y);
                (cx - tx).hypot(cy - ty)
            })
            .fold(0.0, f64::max);

        assert!(after < before / 1000.0, "{before} px became {after} px");
    }

    #[test]
    fn correct_and_distort_are_inverses() {
        let data = samples(1.0, 3, 400);
        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).unwrap();

        for (x, y, _, _) in data.iter().take(50) {
            let (cx, cy) = model.correct(*x, *y);
            let (bx, by) = model.distort(cx, cy);
            assert!(
                (bx - x).hypot(by - y) < 1e-7,
                "round trip moved ({x}, {y}) to ({bx}, {by})"
            );
        }
    }

    #[test]
    fn peak_correction_reports_the_corner() {
        let data = samples(1.0, 4, 400);
        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).unwrap();

        let peak = model.peak_correction(WIDTH, HEIGHT);
        let (corner_x, corner_y) = model.offset(0.0, 0.0);
        assert!(peak >= corner_x.hypot(corner_y) - 1e-9);
        assert!(peak > 1.0, "peak {peak} px is implausibly small");

        // And the centre must barely move.
        let (centre_x, centre_y) = model.offset(REFERENCE[0], REFERENCE[1]);
        assert!(centre_x.hypot(centre_y) < 1e-9);
    }

    #[test]
    fn too_few_samples_are_refused() {
        let data = samples(1.0, 5, 8);
        assert!(Distortion::fit(&data, 4, REFERENCE, SCALE).is_none());
    }

    /// Fitting an undistorted field must produce a model that does nothing
    /// measurable, rather than chasing noise.
    #[test]
    fn an_undistorted_field_fits_to_almost_nothing() {
        let data = samples(0.0, 6, 400);
        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).unwrap();
        assert!(
            model.peak_correction(WIDTH, HEIGHT) < 1e-6,
            "invented a correction where there is none"
        );
    }

    /// Coefficients must be reportable in a form someone else can apply.
    #[test]
    fn coefficients_reproduce_the_offsets() {
        let data = samples(1.0, 7, 400);
        let model = Distortion::fit(&data, 3, REFERENCE, SCALE).unwrap();

        for (x, y, _, _) in data.iter().take(20) {
            let u = (x - model.reference()[0]) / model.scale();
            let v = (y - model.reference()[1]) / model.scale();
            let (mut offset_x, mut offset_y) = (0.0, 0.0);
            for ((p, q), a, b) in model.coefficients() {
                let term = u.powi(p as i32) * v.powi(q as i32);
                offset_x += a * term;
                offset_y += b * term;
            }
            let (expected_x, expected_y) = model.offset(*x, *y);
            assert!((offset_x - expected_x).abs() < 1e-9);
            assert!((offset_y - expected_y).abs() < 1e-9);
        }
    }
}
