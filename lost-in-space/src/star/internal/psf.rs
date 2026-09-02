//! Fitting a point spread function to a star.
//!
//! A flux-weighted first moment -- the centre of mass of the pixels in a box --
//! is the cheap way to locate a star, and it is what this replaces. It has two
//! weaknesses that matter for astrometry:
//!
//! * every pixel counts in proportion to its value, so the faint outer pixels,
//!   which are almost all noise, drag the answer around;
//! * it needs the background subtracted exactly, and any error in it pulls the
//!   centroid toward the middle of the aperture.
//!
//! Fitting the profile instead uses the shape of the star as information rather
//! than treating each pixel independently, and it solves for the background as
//! it goes, so an imperfect background estimate is absorbed rather than turned
//! into a position error.
//!
//! It also recovers the brightness of stars whose cores have clipped. A
//! saturated star's peak pixels carry no information and have to be discarded,
//! which leaves an aperture sum far below the truth -- and since the brightest
//! stars in a frame are the ones that saturate, that inverts the brightness
//! order exactly where quads are chosen from. The fitted amplitude and width
//! come from the unsaturated wings, so the integrated flux is recovered whether
//! the core clipped or not.

use crate::primitives::linear_system::solve_fixed;
use crate::star::internal::is_green::CHANNELS;

/// One pixel's contribution: position and value.
pub struct Sample {
    pub x: f64,
    pub y: f64,
    /// The measured value, or -- when `censored` -- a lower bound on it.
    pub value: f64,
    /// Whether the sensor clipped here, so `value` is only a lower bound.
    ///
    /// Discarding such a pixel throws away real information: the sensor did not
    /// fail to measure it, it measured "at least this much". Keeping it as a
    /// one-sided constraint pins where the star's core must be, which is what a
    /// wings-only fit has no way to know.
    pub censored: bool,
}

/// What a sample contributes to the fit, or `None` if it constrains nothing.
///
/// An ordinary sample always contributes the gap between what was measured and
/// what the model predicts. A censored one contributes only when the model
/// falls *below* the bound: a model whose core rises above the clipping level
/// is fully consistent with a pixel that clipped, and penalising it would be
/// fitting the clipping rather than the star.
#[inline]
fn residual_of(value: f64, censored: bool, model: f64) -> Option<f64> {
    if censored && model >= value {
        return None;
    }
    Some(value - model)
}

/// A fitted circular Gaussian.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaussianFit {
    pub x: f64,
    pub y: f64,
    /// Peak height above the background.
    pub amplitude: f64,
    /// Standard deviation, in pixels.
    pub sigma: f64,
    pub background: f64,
}

impl GaussianFit {
    /// Integrated flux, `amplitude * 2 * pi * sigma^2`.
    ///
    /// Only the tests read this: a measured star reports its aperture sum,
    /// not the profile's integral, for the reasons `bayer_centroid` gives.
    #[cfg(test)]
    pub fn flux(&self) -> f64 {
        self.amplitude * std::f64::consts::TAU * self.sigma * self.sigma
    }

    pub fn fwhm(&self) -> f64 {
        // 2 * sqrt(2 ln 2)
        2.354_820_045 * self.sigma
    }
}

/// Fits a circular Gaussian to `samples`, starting from `seed`.
///
/// Uses Levenberg-Marquardt: Gauss-Newton steps, damped when a step would make
/// things worse. The damping is what makes it safe to run on thousands of
/// detections unattended -- a plain Gauss-Newton step can diverge on a marginal
/// star, and a diverged fit that still returns a number is worse than no fit.
///
/// Returns `None` if the fit fails to converge to something physical, leaving
/// the caller to fall back on the seed.
pub fn fit_gaussian(samples: &[Sample], seed: GaussianFit) -> Option<GaussianFit> {
    const PARAMETERS: usize = 5;

    // Five free parameters, and a fit with barely more samples than parameters
    // describes the noise rather than the star.
    if samples.len() < PARAMETERS * 3 {
        return None;
    }

    let mut current = seed;
    if current.sigma <= 0.0 || !current.sigma.is_finite() {
        return None;
    }

    let cost = |fit: &GaussianFit| -> f64 {
        samples
            .iter()
            .map(|sample| {
                let predicted = model(fit, sample.x, sample.y);
                residual_of(sample.value, sample.censored, predicted)
                    .map_or(0.0, |residual| residual * residual)
            })
            .sum::<f64>()
    };

    let mut best_cost = cost(&current);
    let mut damping = 1e-3;

    for _ in 0..30 {
        let mut normal = [[0.0f64; PARAMETERS]; PARAMETERS];
        let mut gradient = [0.0f64; PARAMETERS];

        for sample in samples {
            let (value, jacobian) = model_and_jacobian(&current, sample.x, sample.y);
            let Some(residual) = residual_of(sample.value, sample.censored, value) else {
                continue;
            };
            for i in 0..PARAMETERS {
                for j in 0..PARAMETERS {
                    normal[i][j] += jacobian[i] * jacobian[j];
                }
                gradient[i] += jacobian[i] * residual;
            }
        }

        // Levenberg's damping: scaling the diagonal interpolates between a
        // Gauss-Newton step (fast near the solution) and a gradient step (safe
        // far from it).
        let mut improved = false;
        for _ in 0..8 {
            let mut damped = normal;
            for (index, row) in damped.iter_mut().enumerate() {
                row[index] *= 1.0 + damping;
            }

            let Some(step) = solve_fixed(&damped, &gradient) else {
                damping *= 10.0;
                continue;
            };

            let candidate = GaussianFit {
                background: current.background + step[0],
                amplitude: current.amplitude + step[1],
                x: current.x + step[2],
                y: current.y + step[3],
                sigma: current.sigma + step[4],
            };

            if !plausible(&candidate, &seed) {
                damping *= 10.0;
                continue;
            }

            let candidate_cost = cost(&candidate);
            if candidate_cost < best_cost {
                let converged = (best_cost - candidate_cost) < best_cost * 1e-8;
                current = candidate;
                best_cost = candidate_cost;
                damping = (damping * 0.3).max(1e-9);
                improved = true;
                if converged {
                    return plausible(&current, &seed).then_some(current);
                }
                break;
            }
            damping *= 10.0;
        }

        if !improved {
            break;
        }
    }

    plausible(&current, &seed).then_some(current)
}

/// Whether a fit describes a star rather than a numerical accident.
fn plausible(fit: &GaussianFit, seed: &GaussianFit) -> bool {
    if !fit.x.is_finite() || !fit.y.is_finite() || !fit.sigma.is_finite() {
        return false;
    }
    if fit.amplitude <= 0.0 || fit.sigma <= 0.3 || fit.sigma > 20.0 {
        return false;
    }
    // A fit that has walked away from the detection is fitting a neighbour.
    (fit.x - seed.x).hypot(fit.y - seed.y) < 4.0
}

fn model(fit: &GaussianFit, x: f64, y: f64) -> f64 {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let exponent = -(dx * dx + dy * dy) / (2.0 * fit.sigma * fit.sigma);
    fit.background + fit.amplitude * exponent.exp()
}

/// The model's value and its derivatives with respect to each parameter.
fn model_and_jacobian(fit: &GaussianFit, x: f64, y: f64) -> (f64, [f64; 5]) {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let variance = fit.sigma * fit.sigma;
    let exponent = -(dx * dx + dy * dy) / (2.0 * variance);
    let shape = exponent.exp();
    let peak = fit.amplitude * shape;

    (
        fit.background + peak,
        [
            1.0,                                                 // background
            shape,                                               // amplitude
            peak * dx / variance,                                // x
            peak * dy / variance,                                // y
            peak * (dx * dx + dy * dy) / (variance * fit.sigma), // sigma
        ],
    )
}

/// A fitted elliptical Gaussian.
///
/// The shape is carried as the quadratic form
/// `Q = a*dx^2 + 2b*dx*dy + c*dy^2` rather than as widths and an angle. That is
/// deliberate: an angle is undefined for a round star and wraps at pi, so an
/// optimiser given `(sigma_x, sigma_y, theta)` thrashes near circularity --
/// exactly where most stars are. `a`, `b`, `c` stay smooth and well defined
/// there, with `b` simply passing through zero, and the widths and angle are
/// recovered afterwards.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EllipticalFit {
    pub x: f64,
    pub y: f64,
    pub amplitude: f64,
    pub background: f64,
    pub a: f64,
    pub b: f64,
    pub c: f64,
}

impl EllipticalFit {
    /// The round fit, widened into an elliptical one.
    pub fn from_circular(fit: &GaussianFit) -> Self {
        let inverse_variance = 1.0 / (fit.sigma * fit.sigma);
        Self {
            x: fit.x,
            y: fit.y,
            amplitude: fit.amplitude,
            background: fit.background,
            a: inverse_variance,
            b: 0.0,
            c: inverse_variance,
        }
    }

    /// Determinant of the quadratic form; positive for a real ellipse.
    pub fn determinant(&self) -> f64 {
        self.a * self.c - self.b * self.b
    }

    /// Integrated flux.
    ///
    /// Only the tests read this: a measured star reports its aperture sum,
    /// not the profile's integral, for the reasons `bayer_centroid` gives.
    #[cfg(test)]
    pub fn flux(&self) -> f64 {
        let determinant = self.determinant();
        if determinant <= 0.0 {
            return 0.0;
        }
        self.amplitude * std::f64::consts::TAU / determinant.sqrt()
    }

    /// Standard deviations along the major and minor axes, in pixels.
    pub fn sigmas(&self) -> (f64, f64) {
        let mean = 0.5 * (self.a + self.c);
        let spread = (0.25 * (self.a - self.c).powi(2) + self.b * self.b).sqrt();
        let (smaller, larger) = (mean - spread, mean + spread);
        if smaller <= 0.0 {
            return (f64::INFINITY, f64::INFINITY);
        }
        // The form is an *inverse* covariance, so the smaller eigenvalue is the
        // wider axis.
        (1.0 / smaller.sqrt(), 1.0 / larger.sqrt())
    }

    /// Ratio of the major to the minor axis; 1 for a round star.
    pub fn elongation(&self) -> f64 {
        let (major, minor) = self.sigmas();
        if minor > 0.0 {
            major / minor
        } else {
            f64::INFINITY
        }
    }

    /// Direction of the major axis, in radians within `0..pi`.
    pub fn position_angle(&self) -> f64 {
        let mean = 0.5 * (self.a + self.c);
        let spread = (0.25 * (self.a - self.c).powi(2) + self.b * self.b).sqrt();
        let smallest = mean - spread;

        // Either column of `M - lambda*I` is an eigenvector; take whichever is
        // better conditioned, since one of them vanishes when the axes line up
        // with the pixel grid.
        let first = (self.b, smallest - self.a);
        let second = (smallest - self.c, self.b);
        let (x, y) = if first.0.hypot(first.1) >= second.0.hypot(second.1) {
            first
        } else {
            second
        };

        let angle = y.atan2(x);
        angle.rem_euclid(std::f64::consts::PI)
    }

    /// A single width for the star: the geometric mean of the two axes.
    pub fn fwhm(&self) -> f64 {
        let (major, minor) = self.sigmas();
        2.354_820_045 * (major * minor).sqrt()
    }
}

/// Fits an elliptical Gaussian, starting from `seed`.
///
/// Worth the two extra parameters when guiding is imperfect: a stretched star
/// fitted with a round profile has its width inflated, and -- because the Bayer
/// green pixels form a checkerboard rather than a full grid -- the sampling is
/// not symmetric about the star, so the mismatch between a round model and a
/// stretched star biases the *position* as well, not merely the width.
pub fn fit_elliptical_gaussian(samples: &[Sample], seed: EllipticalFit) -> Option<EllipticalFit> {
    const PARAMETERS: usize = 7;

    if samples.len() < PARAMETERS * 3 {
        return None;
    }
    if !elliptical_plausible(&seed, &seed) {
        return None;
    }

    let mut current = seed;

    let cost = |fit: &EllipticalFit| -> f64 {
        samples
            .iter()
            .map(|sample| {
                let predicted = elliptical_model(fit, sample.x, sample.y);
                residual_of(sample.value, sample.censored, predicted)
                    .map_or(0.0, |residual| residual * residual)
            })
            .sum::<f64>()
    };

    let mut best_cost = cost(&current);
    let mut damping = 1e-3;

    for _ in 0..40 {
        let mut normal = [[0.0f64; PARAMETERS]; PARAMETERS];
        let mut gradient = [0.0f64; PARAMETERS];

        for sample in samples {
            let (value, jacobian) = elliptical_model_and_jacobian(&current, sample.x, sample.y);
            let Some(residual) = residual_of(sample.value, sample.censored, value) else {
                continue;
            };
            for i in 0..PARAMETERS {
                for j in 0..PARAMETERS {
                    normal[i][j] += jacobian[i] * jacobian[j];
                }
                gradient[i] += jacobian[i] * residual;
            }
        }

        let mut improved = false;
        for _ in 0..8 {
            let mut damped = normal;
            for (index, row) in damped.iter_mut().enumerate() {
                row[index] *= 1.0 + damping;
            }

            let Some(step) = solve_fixed(&damped, &gradient) else {
                damping *= 10.0;
                continue;
            };

            let candidate = EllipticalFit {
                background: current.background + step[0],
                amplitude: current.amplitude + step[1],
                x: current.x + step[2],
                y: current.y + step[3],
                a: current.a + step[4],
                b: current.b + step[5],
                c: current.c + step[6],
            };

            if !elliptical_plausible(&candidate, &seed) {
                damping *= 10.0;
                continue;
            }

            let candidate_cost = cost(&candidate);
            if candidate_cost < best_cost {
                let converged = (best_cost - candidate_cost) < best_cost * 1e-8;
                current = candidate;
                best_cost = candidate_cost;
                damping = (damping * 0.3).max(1e-9);
                improved = true;
                if converged {
                    // Done: stop the whole fit, not just this damping attempt.
                    return elliptical_plausible(&current, &seed).then_some(current);
                }
                break;
            }
            damping *= 10.0;
        }

        if !improved {
            break;
        }
    }

    elliptical_plausible(&current, &seed).then_some(current)
}

/// Whether an elliptical fit describes a star.
fn elliptical_plausible(fit: &EllipticalFit, seed: &EllipticalFit) -> bool {
    if ![fit.x, fit.y, fit.a, fit.b, fit.c, fit.amplitude]
        .iter()
        .all(|value| value.is_finite())
    {
        return false;
    }
    // A quadratic form that is not positive definite is a saddle or a ridge,
    // not a star.
    if fit.a <= 0.0 || fit.c <= 0.0 || fit.determinant() <= 0.0 {
        return false;
    }
    if fit.amplitude <= 0.0 {
        return false;
    }

    let (major, minor) = fit.sigmas();
    if !(0.3..=20.0).contains(&minor) || !(0.3..=20.0).contains(&major) {
        return false;
    }
    // Beyond this a "star" is a satellite trail, a diffraction spike, or two
    // stars being fitted as one.
    if major / minor > 5.0 {
        return false;
    }

    (fit.x - seed.x).hypot(fit.y - seed.y) < 4.0
}

fn elliptical_model(fit: &EllipticalFit, x: f64, y: f64) -> f64 {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    fit.background + fit.amplitude * (-0.5 * quadratic).exp()
}

fn elliptical_model_and_jacobian(fit: &EllipticalFit, x: f64, y: f64) -> (f64, [f64; 7]) {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    let shape = (-0.5 * quadratic).exp();
    let peak = fit.amplitude * shape;

    (
        fit.background + peak,
        [
            1.0,                              // background
            shape,                            // amplitude
            peak * (fit.a * dx + fit.b * dy), // x
            peak * (fit.b * dx + fit.c * dy), // y
            -0.5 * peak * dx * dx,            // a
            -peak * dx * dy,                  // b
            -0.5 * peak * dy * dy,            // c
        ],
    )
}

/// A fitted elliptical Moffat profile.
///
/// `value = background + amplitude * (1 + Q) ^ -beta`, with the same quadratic
/// form `Q = a*dx^2 + 2b*dx*dy + c*dy^2` the elliptical Gaussian uses.
///
/// A Gaussian falls off as `exp(-r^2)`, which is far steeper than a real star.
/// Atmospheric seeing and a lens's aberrations both put more light in the wings
/// than that, so a Gaussian fitted to a real star has to compromise: it splits
/// the difference between a core that is too broad and wings that are too
/// faint, and the compromise shifts with brightness -- which turns into a
/// systematic, brightness-dependent position error rather than mere noise.
///
/// Moffat's profile has a free wing exponent, `beta`, and reduces to a Gaussian
/// as `beta` grows. Fitting it lets the star say how broad its own wings are.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MoffatFit {
    pub x: f64,
    pub y: f64,
    pub amplitude: f64,
    pub background: f64,
    pub a: f64,
    pub b: f64,
    pub c: f64,
    /// Wing exponent. Small means broad wings; large approaches a Gaussian.
    pub beta: f64,
}

impl MoffatFit {
    /// Seeds a Moffat from an elliptical Gaussian of the same star.
    ///
    /// Matching the two profiles' curvature at the centre -- a Gaussian is
    /// `1 - Q/2` there, a Moffat `1 - beta*Q` -- gives the scaling between
    /// their quadratic forms, so the seed starts with the right core width
    /// rather than having to find it.
    pub fn from_gaussian(fit: &EllipticalFit, beta: f64) -> Self {
        let scale = 1.0 / (2.0 * beta);
        Self {
            x: fit.x,
            y: fit.y,
            amplitude: fit.amplitude,
            background: fit.background,
            a: fit.a * scale,
            b: fit.b * scale,
            c: fit.c * scale,
            beta,
        }
    }

    pub fn determinant(&self) -> f64 {
        self.a * self.c - self.b * self.b
    }

    /// Integrated flux.
    ///
    /// Not used by the centroid, which reports flux on the Gaussian's scale so
    /// that every star is measured on one footing, but it is the correct figure
    /// for this profile and belongs with the rest of its accessors.
    ///
    /// Finite only for `beta > 1`: with shallower wings the profile's integral
    /// diverges, which is why the fit refuses to go there.
    #[allow(dead_code)]
    pub fn flux(&self) -> f64 {
        let determinant = self.determinant();
        if determinant <= 0.0 || self.beta <= 1.0 {
            return 0.0;
        }
        self.amplitude * std::f64::consts::PI / ((self.beta - 1.0) * determinant.sqrt())
    }

    /// Scale radii along the major and minor axes, in pixels.
    pub fn radii(&self) -> (f64, f64) {
        let mean = 0.5 * (self.a + self.c);
        let spread = (0.25 * (self.a - self.c).powi(2) + self.b * self.b).sqrt();
        let (smaller, larger) = (mean - spread, mean + spread);
        if smaller <= 0.0 {
            return (f64::INFINITY, f64::INFINITY);
        }
        (1.0 / smaller.sqrt(), 1.0 / larger.sqrt())
    }

    pub fn elongation(&self) -> f64 {
        let (major, minor) = self.radii();
        if minor > 0.0 {
            major / minor
        } else {
            f64::INFINITY
        }
    }

    /// Direction of the major axis, in radians within `0..pi`.
    pub fn position_angle(&self) -> f64 {
        EllipticalFit {
            x: self.x,
            y: self.y,
            amplitude: self.amplitude,
            background: self.background,
            a: self.a,
            b: self.b,
            c: self.c,
        }
        .position_angle()
    }

    /// Full width at half maximum, as the geometric mean of the two axes.
    ///
    /// Half maximum is where `(1 + Q) ^ -beta` is one half, so
    /// `Q = 2^(1/beta) - 1`.
    pub fn fwhm(&self) -> f64 {
        let (major, minor) = self.radii();
        let half = (2.0f64.powf(1.0 / self.beta) - 1.0).max(0.0).sqrt();
        2.0 * (major * minor).sqrt() * half
    }
}

/// Fits an elliptical Moffat profile, starting from `seed`.
///
/// Not on the detection path any more: seeding the three-colour fit from the
/// elliptical Gaussian directly proved both faster and more accurate, so this
/// green-only stage was dropped. Kept because it is a correct and tested
/// building block, and because that measurement comes from one camera.
#[allow(dead_code)]
pub fn fit_moffat(samples: &[Sample], seed: MoffatFit) -> Option<MoffatFit> {
    const PARAMETERS: usize = 8;

    if samples.len() < PARAMETERS * 3 {
        return None;
    }
    if !moffat_plausible(&seed, &seed) {
        return None;
    }

    let mut current = seed;

    let cost = |fit: &MoffatFit| -> f64 {
        samples
            .iter()
            .map(|sample| {
                let predicted = moffat_model(fit, sample.x, sample.y);
                residual_of(sample.value, sample.censored, predicted)
                    .map_or(0.0, |residual| residual * residual)
            })
            .sum::<f64>()
    };

    let mut best_cost = cost(&current);
    let mut damping = 1e-3;

    for _ in 0..40 {
        let mut normal = [[0.0f64; PARAMETERS]; PARAMETERS];
        let mut gradient = [0.0f64; PARAMETERS];

        for sample in samples {
            let (value, jacobian) = moffat_model_and_jacobian(&current, sample.x, sample.y);
            let Some(residual) = residual_of(sample.value, sample.censored, value) else {
                continue;
            };
            for i in 0..PARAMETERS {
                for j in 0..PARAMETERS {
                    normal[i][j] += jacobian[i] * jacobian[j];
                }
                gradient[i] += jacobian[i] * residual;
            }
        }

        let mut improved = false;
        for _ in 0..8 {
            let mut damped = normal;
            for (index, row) in damped.iter_mut().enumerate() {
                row[index] *= 1.0 + damping;
            }

            let Some(step) = solve_fixed(&damped, &gradient) else {
                damping *= 10.0;
                continue;
            };

            let candidate = MoffatFit {
                background: current.background + step[0],
                amplitude: current.amplitude + step[1],
                x: current.x + step[2],
                y: current.y + step[3],
                a: current.a + step[4],
                b: current.b + step[5],
                c: current.c + step[6],
                beta: current.beta + step[7],
            };

            if !moffat_plausible(&candidate, &seed) {
                damping *= 10.0;
                continue;
            }

            let candidate_cost = cost(&candidate);
            if candidate_cost < best_cost {
                let converged = (best_cost - candidate_cost) < best_cost * 1e-8;
                current = candidate;
                best_cost = candidate_cost;
                damping = (damping * 0.3).max(1e-9);
                improved = true;
                if converged {
                    // Done: stop the whole fit, not just this damping attempt.
                    return moffat_plausible(&current, &seed).then_some(current);
                }
                break;
            }
            damping *= 10.0;
        }

        if !improved {
            break;
        }
    }

    moffat_plausible(&current, &seed).then_some(current)
}

#[allow(dead_code)]
fn moffat_plausible(fit: &MoffatFit, seed: &MoffatFit) -> bool {
    if ![fit.x, fit.y, fit.a, fit.b, fit.c, fit.amplitude, fit.beta]
        .iter()
        .all(|value| value.is_finite())
    {
        return false;
    }
    if fit.a <= 0.0 || fit.c <= 0.0 || fit.determinant() <= 0.0 || fit.amplitude <= 0.0 {
        return false;
    }
    // Below 1 the profile carries infinite flux; real stars sit around 2 to 5,
    // and above about 20 it is a Gaussian in all but name.
    if !(1.2..=20.0).contains(&fit.beta) {
        return false;
    }

    let (major, minor) = fit.radii();
    if !(0.1..=30.0).contains(&minor) || !(0.1..=30.0).contains(&major) {
        return false;
    }
    if major / minor > 5.0 {
        return false;
    }

    (fit.x - seed.x).hypot(fit.y - seed.y) < 4.0
}

fn moffat_model(fit: &MoffatFit, x: f64, y: f64) -> f64 {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    fit.background + fit.amplitude * (1.0 + quadratic).powf(-fit.beta)
}

fn moffat_model_and_jacobian(fit: &MoffatFit, x: f64, y: f64) -> (f64, [f64; 8]) {
    let dx = x - fit.x;
    let dy = y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    let base = 1.0 + quadratic;

    let shape = base.powf(-fit.beta);
    // d/dQ of (1 + Q)^-beta, times the amplitude.
    let slope = -fit.amplitude * fit.beta * base.powf(-fit.beta - 1.0);

    (
        fit.background + fit.amplitude * shape,
        [
            1.0,                                      // background
            shape,                                    // amplitude
            -slope * 2.0 * (fit.a * dx + fit.b * dy), // x
            -slope * 2.0 * (fit.b * dx + fit.c * dy), // y
            slope * dx * dx,                          // a
            slope * 2.0 * dx * dy,                    // b
            slope * dy * dy,                          // c
            -fit.amplitude * shape * base.ln(),       // beta
        ],
    )
}

/// One pixel of a colour mosaic: position, value, and which filter covered it.
pub struct ColourSample {
    pub x: f64,
    pub y: f64,
    /// The measured value, or -- when `censored` -- a lower bound on it.
    pub value: f64,
    pub channel: usize,
    /// Whether the sensor clipped here. See [`Sample::censored`].
    pub censored: bool,
}

/// A Moffat profile shared across the colour channels of a Bayer mosaic.
///
/// # Why fit all the colours at once
///
/// Detection and centroiding here used only the green pixels, which in a Bayer
/// mosaic are a checkerboard -- half the sensor, at an effective spacing of
/// about 1.4 pixels. When a star's width is comparable to that, and on these
/// frames it is (1.8 px), the position is limited by how coarsely the star is
/// sampled rather than by noise or by the choice of profile. Using the red and
/// blue sites as well doubles the samples and halves the spacing.
///
/// They cannot simply be pooled. A star has a colour, so its red, green and
/// blue amplitudes differ, and the three colours sit on interleaved lattices --
/// so scaling them by any fixed factor leaves whichever colour is
/// over-weighted pulling the centroid toward its own lattice. That would be a
/// systematic sub-pixel error varying with the star's colour, which is worse
/// than the sampling problem being solved.
///
/// So the shape and position are shared -- one star, one place, one profile --
/// while each channel keeps its own amplitude and its own background. The
/// per-channel background matters because the background map is measured on
/// green pixels alone, leaving red and blue offset by their own sky and bias
/// levels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColourMoffat {
    pub x: f64,
    pub y: f64,
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub beta: f64,
    pub amplitude: [f64; CHANNELS],
    pub background: [f64; CHANNELS],
}

/// Index of each parameter in the solver's vector.
const P_X: usize = 0;
const P_Y: usize = 1;
const P_A: usize = 2;
const P_B: usize = 3;
const P_C: usize = 4;
const P_BETA: usize = 5;
const P_AMPLITUDE: usize = 6;
const P_BACKGROUND: usize = P_AMPLITUDE + CHANNELS;
const PARAMETERS: usize = P_BACKGROUND + CHANNELS;

impl ColourMoffat {
    /// Seeds every channel from a single-channel fit.
    pub fn from_moffat(fit: &MoffatFit) -> Self {
        Self {
            x: fit.x,
            y: fit.y,
            a: fit.a,
            b: fit.b,
            c: fit.c,
            beta: fit.beta,
            amplitude: [fit.amplitude; CHANNELS],
            background: [fit.background; CHANNELS],
        }
    }

    /// This profile as a single-channel one, using `channel`'s brightness.
    pub fn channel_fit(&self, channel: usize) -> MoffatFit {
        MoffatFit {
            x: self.x,
            y: self.y,
            amplitude: self.amplitude[channel],
            background: self.background[channel],
            a: self.a,
            b: self.b,
            c: self.c,
            beta: self.beta,
        }
    }

    pub fn determinant(&self) -> f64 {
        self.a * self.c - self.b * self.b
    }

    pub fn radii(&self) -> (f64, f64) {
        self.channel_fit(0).radii()
    }

    pub fn elongation(&self) -> f64 {
        self.channel_fit(0).elongation()
    }

    pub fn position_angle(&self) -> f64 {
        self.channel_fit(0).position_angle()
    }

    pub fn fwhm(&self) -> f64 {
        self.channel_fit(0).fwhm()
    }
}

/// Fits one profile jointly to all colour channels.
pub fn fit_colour_moffat(samples: &[ColourSample], seed: ColourMoffat) -> Option<ColourMoffat> {
    if samples.len() < PARAMETERS * 3 {
        return None;
    }
    if !colour_plausible(&seed, &seed) {
        return None;
    }

    // Every channel needs enough pixels of its own to pin its amplitude and
    // background; otherwise those two trade off against each other freely and
    // drag the shared shape with them.
    let mut per_channel = [0usize; CHANNELS];
    for sample in samples {
        if sample.channel < CHANNELS {
            per_channel[sample.channel] += 1;
        }
    }
    if per_channel.iter().any(|count| *count < 6) {
        return None;
    }

    let mut current = seed;

    let cost = |fit: &ColourMoffat| -> f64 {
        samples
            .iter()
            .map(|sample| {
                let predicted = colour_model(fit, sample);
                residual_of(sample.value, sample.censored, predicted)
                    .map_or(0.0, |residual| residual * residual)
            })
            .sum::<f64>()
    };

    let mut best_cost = cost(&current);
    let mut damping = 1e-3;

    for _ in 0..40 {
        let mut normal = [[0.0f64; PARAMETERS]; PARAMETERS];
        let mut gradient = [0.0f64; PARAMETERS];

        for sample in samples {
            let (value, jacobian) = colour_model_and_jacobian(&current, sample);
            let Some(residual) = residual_of(sample.value, sample.censored, value) else {
                continue;
            };
            for i in 0..PARAMETERS {
                if jacobian[i] == 0.0 {
                    continue;
                }
                for j in 0..PARAMETERS {
                    normal[i][j] += jacobian[i] * jacobian[j];
                }
                gradient[i] += jacobian[i] * residual;
            }
        }

        let mut improved = false;
        for _ in 0..8 {
            let mut damped = normal;
            for (index, row) in damped.iter_mut().enumerate() {
                row[index] *= 1.0 + damping;
            }

            let Some(step) = solve_fixed(&damped, &gradient) else {
                damping *= 10.0;
                continue;
            };

            let mut candidate = current;
            candidate.x += step[P_X];
            candidate.y += step[P_Y];
            candidate.a += step[P_A];
            candidate.b += step[P_B];
            candidate.c += step[P_C];
            candidate.beta += step[P_BETA];
            for channel in 0..CHANNELS {
                candidate.amplitude[channel] += step[P_AMPLITUDE + channel];
                candidate.background[channel] += step[P_BACKGROUND + channel];
            }

            if !colour_plausible(&candidate, &seed) {
                damping *= 10.0;
                continue;
            }

            let candidate_cost = cost(&candidate);
            if candidate_cost < best_cost {
                let converged = (best_cost - candidate_cost) < best_cost * 1e-8;
                current = candidate;
                best_cost = candidate_cost;
                damping = (damping * 0.3).max(1e-9);
                improved = true;
                if converged {
                    // Done: stop the whole fit, not just this damping attempt.
                    return colour_plausible(&current, &seed).then_some(current);
                }
                break;
            }
            damping *= 10.0;
        }

        if !improved {
            break;
        }
    }

    colour_plausible(&current, &seed).then_some(current)
}

fn colour_plausible(fit: &ColourMoffat, seed: &ColourMoffat) -> bool {
    if ![fit.x, fit.y, fit.a, fit.b, fit.c, fit.beta]
        .iter()
        .chain(fit.amplitude.iter())
        .chain(fit.background.iter())
        .all(|value| value.is_finite())
    {
        return false;
    }
    if fit.a <= 0.0 || fit.c <= 0.0 || fit.determinant() <= 0.0 {
        return false;
    }
    if !(1.2..=20.0).contains(&fit.beta) {
        return false;
    }
    // A star may be faint or even absent in one colour -- a very red star has
    // little blue -- so a channel is allowed to fall to nothing. What is not
    // allowed is a negative amplitude, which would be fitting a hole.
    if fit.amplitude.iter().any(|value| *value < 0.0) {
        return false;
    }
    if fit.amplitude.iter().all(|value| *value <= 0.0) {
        return false;
    }

    let (major, minor) = fit.radii();
    if !(0.1..=30.0).contains(&minor) || !(0.1..=30.0).contains(&major) {
        return false;
    }
    if major / minor > 5.0 {
        return false;
    }

    (fit.x - seed.x).hypot(fit.y - seed.y) < 4.0
}

fn colour_model(fit: &ColourMoffat, sample: &ColourSample) -> f64 {
    let dx = sample.x - fit.x;
    let dy = sample.y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    fit.background[sample.channel]
        + fit.amplitude[sample.channel] * moffat_shape(1.0 + quadratic, fit.beta)
}

/// `base` raised to `-beta`, the Moffat profile's radial term.
///
/// Written as `exp(-beta * ln base)`, which is what `powf` computes anyway but
/// measurably faster here -- 8.5 ns against 15.3 ns on this machine. This is
/// the innermost line of a solve, evaluated hundreds of millions of times, so
/// the indirection earns its keep. The degenerate cases agree too: a zero or
/// negative base gives an infinity or a NaN either way.
#[inline(always)]
fn moffat_shape(base: f64, beta: f64) -> f64 {
    (-beta * base.ln()).exp()
}

fn colour_model_and_jacobian(
    fit: &ColourMoffat,
    sample: &ColourSample,
) -> (f64, [f64; PARAMETERS]) {
    let channel = sample.channel;
    let dx = sample.x - fit.x;
    let dy = sample.y - fit.y;
    let quadratic = fit.a * dx * dx + 2.0 * fit.b * dx * dy + fit.c * dy * dy;
    let base = 1.0 + quadratic;

    // One logarithm serves all three uses: the profile itself; its radial
    // derivative, since `base^(-beta-1)` is just `shape / base` and needs no
    // second power; and the derivative with respect to `beta`, which wants the
    // logarithm directly. Three transcendental calls become two, and the
    // costlier `powf` becomes `exp`.
    let log_base = base.ln();
    let shape = (-fit.beta * log_base).exp();
    let amplitude = fit.amplitude[channel];
    let slope = -amplitude * fit.beta * shape / base;

    let mut jacobian = [0.0; PARAMETERS];
    jacobian[P_X] = -slope * 2.0 * (fit.a * dx + fit.b * dy);
    jacobian[P_Y] = -slope * 2.0 * (fit.b * dx + fit.c * dy);
    jacobian[P_A] = slope * dx * dx;
    jacobian[P_B] = slope * 2.0 * dx * dy;
    jacobian[P_C] = slope * dy * dy;
    jacobian[P_BETA] = -amplitude * shape * log_base;
    // Only this sample's own channel has an amplitude and a background here.
    jacobian[P_AMPLITUDE + channel] = shape;
    jacobian[P_BACKGROUND + channel] = 1.0;

    (fit.background[channel] + amplitude * shape, jacobian)
}

/// How well the fit pinned this star's position, in pixels.
///
/// This is the standard error of the fitted centre, taken from the curvature of
/// the fit at its solution: the same normal matrix the optimiser already builds,
/// inverted and scaled by how well the model actually reproduced the pixels.
///
/// It is what makes a mixed population of stars usable together. A faint star
/// is noisy; a star whose core clipped is constrained only by its wings; a
/// bright unclipped star is neither. Rather than sorting them into "trusted"
/// and "not" by some threshold, each one reports how much it should be
/// believed, and the astrometric fit weights them accordingly.
///
/// Returns `None` when the fit is not over-determined enough for the estimate
/// to mean anything.
pub fn colour_position_uncertainty(samples: &[ColourSample], fit: &ColourMoffat) -> Option<f64> {
    let mut normal = [[0.0f64; PARAMETERS]; PARAMETERS];
    let mut cost = 0.0;
    let mut active = 0usize;

    for sample in samples {
        let (value, jacobian) = colour_model_and_jacobian(fit, sample);
        // A censored pixel whose bound the model already clears constrains
        // nothing, so it must not be counted as evidence either.
        let Some(residual) = residual_of(sample.value, sample.censored, value) else {
            continue;
        };
        active += 1;
        cost += residual * residual;
        for i in 0..PARAMETERS {
            for j in 0..PARAMETERS {
                normal[i][j] += jacobian[i] * jacobian[j];
            }
        }
    }

    if active <= PARAMETERS + 2 {
        return None;
    }
    let variance = cost / (active - PARAMETERS) as f64;

    // Column `k` of the inverse is the solution against the `k`th unit vector,
    // and its `k`th entry is the variance of that parameter.
    let mut unit = [0.0; PARAMETERS];
    unit[P_X] = 1.0;
    let x_column = solve_fixed(&normal, &unit)?;
    unit[P_X] = 0.0;
    unit[P_Y] = 1.0;
    let y_column = solve_fixed(&normal, &unit)?;

    let sigma_squared = variance * (x_column[P_X] + y_column[P_Y]);
    (sigma_squared > 0.0 && sigma_squared.is_finite()).then(|| sigma_squared.sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng, rngs::StdRng};

    /// Renders a star the way a Bayer green channel samples it: every other
    /// pixel, in a checkerboard.
    fn render(
        truth: &GaussianFit,
        radius: i32,
        saturation: Option<f64>,
        noise: f64,
        seed: u64,
    ) -> Vec<Sample> {
        let mut rng = StdRng::seed_from_u64(seed);
        let (cx, cy) = (truth.x.round() as i32, truth.y.round() as i32);
        let mut samples = Vec::new();

        for dy in -radius..=radius {
            for dx in -radius..=radius {
                let (x, y) = (cx + dx, cy + dy);
                if (x + y) % 2 != 0 {
                    continue; // green pixels only
                }
                let mut value = model(truth, f64::from(x), f64::from(y));
                if noise > 0.0 {
                    value += rng.random_range(-noise..noise);
                }
                if let Some(limit) = saturation
                    && value >= limit
                {
                    continue; // clipped: carries no information
                }
                samples.push(Sample {
                    x: f64::from(x),
                    y: f64::from(y),
                    value,
                    censored: false,
                });
            }
        }
        samples
    }

    fn truth() -> GaussianFit {
        GaussianFit {
            x: 100.35,
            y: 200.62,
            amplitude: 0.4,
            sigma: 1.8,
            background: 0.05,
        }
    }

    /// A rough seed, as a moment centroid would supply.
    fn seed(truth: &GaussianFit, offset: f64) -> GaussianFit {
        GaussianFit {
            x: truth.x + offset,
            y: truth.y - offset,
            amplitude: truth.amplitude * 0.7,
            sigma: truth.sigma * 1.4,
            background: 0.0,
        }
    }

    #[test]
    fn recovers_a_noiseless_star() {
        let truth = truth();
        let samples = render(&truth, 6, None, 0.0, 1);
        let fit = fit_gaussian(&samples, seed(&truth, 0.5)).expect("fit succeeds");

        assert!((fit.x - truth.x).abs() < 1e-4, "x {} vs {}", fit.x, truth.x);
        assert!((fit.y - truth.y).abs() < 1e-4, "y {} vs {}", fit.y, truth.y);
        assert!((fit.sigma - truth.sigma).abs() < 1e-4);
        assert!((fit.amplitude - truth.amplitude).abs() < 1e-4);
    }

    /// The point of the exercise: with noise, the fit must locate the star more
    /// precisely than the moment centroid it started from.
    #[test]
    fn beats_a_moment_centroid_under_noise() {
        let truth = truth();
        let mut fit_error = 0.0;
        let mut moment_error = 0.0;
        let trials = 60u64;

        for trial in 0..trials {
            let samples = render(&truth, 6, None, 0.05, 100 + trial);

            // The moment centroid the old code computed, on the same pixels.
            let mut weight = 0.0;
            let (mut sum_x, mut sum_y) = (0.0, 0.0);
            for sample in &samples {
                let above = sample.value - truth.background;
                if above <= 0.0 {
                    continue;
                }
                weight += above;
                sum_x += above * sample.x;
                sum_y += above * sample.y;
            }
            let moment = GaussianFit {
                x: sum_x / weight,
                y: sum_y / weight,
                amplitude: truth.amplitude,
                sigma: truth.sigma,
                background: truth.background,
            };
            moment_error += (moment.x - truth.x).hypot(moment.y - truth.y);

            let fit = fit_gaussian(&samples, moment).expect("fit succeeds");
            fit_error += (fit.x - truth.x).hypot(fit.y - truth.y);
        }

        fit_error /= trials as f64;
        moment_error /= trials as f64;
        assert!(
            fit_error < moment_error,
            "fit averaged {fit_error:.4} px, moment centroid {moment_error:.4} px"
        );
    }

    /// The case an aperture sum cannot handle: a clipped core.
    ///
    /// The brightest stars in any real frame saturate, and their peak pixels are
    /// discarded. Summing what is left understates them badly; fitting the
    /// wings recovers what the star actually delivered.
    #[test]
    fn recovers_the_brightness_of_a_saturated_star() {
        let mut bright = truth();
        bright.amplitude = 4.0; // far above the clipping level

        let limit = 0.9;
        let samples = render(&bright, 8, Some(limit), 0.0, 3);
        assert!(
            samples.len() > 20,
            "not enough unsaturated wing left to test with"
        );

        let fit = fit_gaussian(&samples, seed(&bright, 0.4)).expect("fit succeeds");

        // Position must survive the loss of the core.
        assert!((fit.x - bright.x).abs() < 0.05);
        assert!((fit.y - bright.y).abs() < 0.05);

        // And the flux must reflect the true star, not the clipped remnant.
        let clipped_sum: f64 = samples.iter().map(|s| s.value - bright.background).sum();
        assert!(
            fit.flux() > clipped_sum * 2.0,
            "fitted flux {:.3} is no better than the clipped sum {clipped_sum:.3}",
            fit.flux()
        );
        assert!(
            (fit.flux() / bright.flux() - 1.0).abs() < 0.2,
            "fitted flux {:.3} vs true {:.3}",
            fit.flux(),
            bright.flux()
        );
    }

    #[test]
    fn reports_fwhm_from_sigma() {
        let fit = GaussianFit {
            sigma: 2.0,
            ..truth()
        };
        assert!((fit.fwhm() - 4.709_640_09).abs() < 1e-6);
    }

    #[test]
    fn refuses_too_few_samples() {
        let truth = truth();
        let samples = render(&truth, 1, None, 0.0, 4);
        assert!(fit_gaussian(&samples, seed(&truth, 0.2)).is_none());
    }

    /// A fit must stay on the star it was given, not slide onto a brighter
    /// neighbour -- which in a crowded field would silently pair two different
    /// stars and poison the astrometry.
    #[test]
    fn stays_on_its_own_star_beside_a_brighter_neighbour() {
        let target = truth();
        let neighbour = GaussianFit {
            x: target.x + 11.0,
            y: target.y + 3.0,
            amplitude: target.amplitude * 6.0,
            ..target
        };

        // Both stars present in the same patch of pixels.
        let mut samples = render(&target, 7, None, 0.0, 5);
        for sample in &mut samples {
            sample.value += neighbour.amplitude
                * (-((sample.x - neighbour.x).powi(2) + (sample.y - neighbour.y).powi(2))
                    / (2.0 * neighbour.sigma * neighbour.sigma))
                    .exp();
        }

        let fit = fit_gaussian(&samples, seed(&target, 0.3)).expect("fit succeeds");
        assert!(
            (fit.x - target.x).hypot(fit.y - target.y) < 1.0,
            "fit moved to ({}, {}), away from its star at ({}, {})",
            fit.x,
            fit.y,
            target.x,
            target.y
        );
    }

    /// Whatever else it does, a fit may not report a position far from the
    /// detection it was seeded from.
    #[test]
    fn never_reports_a_position_far_from_its_seed() {
        let truth = truth();
        let samples = render(&truth, 6, None, 0.0, 6);
        let far = GaussianFit {
            x: truth.x + 30.0,
            y: truth.y + 30.0,
            ..seed(&truth, 0.0)
        };
        if let Some(fit) = fit_gaussian(&samples, far) {
            assert!(
                (fit.x - far.x).hypot(fit.y - far.y) < 4.0,
                "fit jumped {:.1} px from its seed",
                (fit.x - far.x).hypot(fit.y - far.y)
            );
        }
    }

    #[test]
    fn refuses_pure_noise() {
        let mut rng = StdRng::seed_from_u64(7);
        let samples: Vec<Sample> = (0..80)
            .map(|index| Sample {
                x: f64::from(index % 9),
                y: f64::from(index / 9),
                value: rng.random_range(-0.01..0.01),
                censored: false,
            })
            .collect();
        let seed = GaussianFit {
            x: 4.0,
            y: 4.0,
            amplitude: 0.1,
            sigma: 2.0,
            background: 0.0,
        };
        // Either it refuses, or it returns something with no real amplitude.
        if let Some(fit) = fit_gaussian(&samples, seed) {
            assert!(fit.amplitude < 0.05, "found a star in noise: {fit:?}");
        }
    }

    /// Builds the quadratic form for a star of given widths and angle.
    fn form(sigma_major: f64, sigma_minor: f64, angle: f64) -> (f64, f64, f64) {
        let (sin, cos) = angle.sin_cos();
        let major = 1.0 / (sigma_major * sigma_major);
        let minor = 1.0 / (sigma_minor * sigma_minor);
        (
            cos * cos * major + sin * sin * minor,
            cos * sin * (major - minor),
            sin * sin * major + cos * cos * minor,
        )
    }

    fn elongated(sigma_major: f64, sigma_minor: f64, angle: f64) -> EllipticalFit {
        let (a, b, c) = form(sigma_major, sigma_minor, angle);
        EllipticalFit {
            x: 100.35,
            y: 200.62,
            amplitude: 0.4,
            background: 0.05,
            a,
            b,
            c,
        }
    }

    /// Renders an elliptical star onto the Bayer green checkerboard.
    fn render_elliptical(truth: &EllipticalFit, radius: i32, noise: f64, seed: u64) -> Vec<Sample> {
        let mut rng = StdRng::seed_from_u64(seed);
        let (cx, cy) = (truth.x.round() as i32, truth.y.round() as i32);
        let mut samples = Vec::new();
        for dy in -radius..=radius {
            for dx in -radius..=radius {
                let (x, y) = (cx + dx, cy + dy);
                if (x + y) % 2 != 0 {
                    continue;
                }
                let mut value = elliptical_model(truth, f64::from(x), f64::from(y));
                if noise > 0.0 {
                    value += rng.random_range(-noise..noise);
                }
                samples.push(Sample {
                    x: f64::from(x),
                    y: f64::from(y),
                    value,
                    censored: false,
                });
            }
        }
        samples
    }

    #[test]
    fn recovers_an_elongated_star() {
        let truth = elongated(3.0, 1.6, 0.7);
        let samples = render_elliptical(&truth, 9, 0.0, 11);

        let seed = EllipticalFit {
            x: truth.x + 0.4,
            y: truth.y - 0.3,
            amplitude: truth.amplitude * 0.7,
            background: 0.0,
            ..EllipticalFit::from_circular(&GaussianFit {
                x: 0.0,
                y: 0.0,
                amplitude: 0.0,
                sigma: 2.2,
                background: 0.0,
            })
        };

        let fit = fit_elliptical_gaussian(&samples, seed).expect("fit succeeds");

        assert!((fit.x - truth.x).abs() < 1e-3, "x {} vs {}", fit.x, truth.x);
        assert!((fit.y - truth.y).abs() < 1e-3, "y {} vs {}", fit.y, truth.y);

        let (major, minor) = fit.sigmas();
        assert!((major - 3.0).abs() < 0.01, "major {major}");
        assert!((minor - 1.6).abs() < 0.01, "minor {minor}");
        assert!((fit.elongation() - 3.0 / 1.6).abs() < 0.02);

        let angle_error = (fit.position_angle() - 0.7).abs();
        assert!(angle_error < 0.01, "angle {} vs 0.7", fit.position_angle());
    }

    /// The reason for the two extra parameters: a round model fitted to a
    /// stretched star is biased, because the green pixels are a checkerboard
    /// and so sample it asymmetrically.
    #[test]
    fn beats_a_circular_fit_on_an_elongated_star() {
        let truth = elongated(3.2, 1.5, 0.6);
        let mut circular_error = 0.0;
        let mut elliptical_error = 0.0;
        let trials = 40u64;

        for trial in 0..trials {
            let samples = render_elliptical(&truth, 9, 0.03, 200 + trial);

            let circular_seed = GaussianFit {
                x: truth.x + 0.3,
                y: truth.y - 0.2,
                amplitude: truth.amplitude,
                sigma: 2.2,
                background: 0.0,
            };
            let circular = fit_gaussian(&samples, circular_seed).expect("circular fit");
            circular_error += (circular.x - truth.x).hypot(circular.y - truth.y);

            let elliptical =
                fit_elliptical_gaussian(&samples, EllipticalFit::from_circular(&circular))
                    .expect("elliptical fit");
            elliptical_error += (elliptical.x - truth.x).hypot(elliptical.y - truth.y);
        }

        circular_error /= trials as f64;
        elliptical_error /= trials as f64;
        assert!(
            elliptical_error < circular_error,
            "elliptical averaged {elliptical_error:.5} px, circular {circular_error:.5} px"
        );
    }

    #[test]
    fn measures_the_flux_of_an_elongated_star() {
        let truth = elongated(2.8, 1.7, 1.2);
        let samples = render_elliptical(&truth, 10, 0.0, 12);
        let fit = fit_elliptical_gaussian(
            &samples,
            EllipticalFit::from_circular(&GaussianFit {
                x: truth.x,
                y: truth.y,
                amplitude: truth.amplitude,
                sigma: 2.2,
                background: 0.0,
            }),
        )
        .expect("fit succeeds");

        assert!(
            (fit.flux() / truth.flux() - 1.0).abs() < 0.01,
            "flux {:.4} vs {:.4}",
            fit.flux(),
            truth.flux()
        );
    }

    /// A round star must come back round, with no spurious elongation.
    #[test]
    fn a_round_star_stays_round() {
        let round = elongated(2.0, 2.0, 0.0);
        let samples = render_elliptical(&round, 8, 0.0, 13);
        let fit = fit_elliptical_gaussian(
            &samples,
            EllipticalFit::from_circular(&GaussianFit {
                x: round.x + 0.2,
                y: round.y,
                amplitude: round.amplitude,
                sigma: 2.4,
                background: 0.0,
            }),
        )
        .expect("fit succeeds");

        assert!(
            (fit.elongation() - 1.0).abs() < 0.02,
            "invented elongation {:.3}",
            fit.elongation()
        );
    }

    /// Axes aligned with the pixel grid are where a naive eigenvector
    /// calculation degenerates, so both alignments are checked explicitly.
    #[test]
    fn reports_axis_aligned_angles() {
        let along_x = elongated(3.0, 1.5, 0.0);
        assert!(
            along_x.position_angle() < 1e-9
                || (along_x.position_angle() - std::f64::consts::PI).abs() < 1e-9
        );
        let (major, minor) = along_x.sigmas();
        assert!((major - 3.0).abs() < 1e-9 && (minor - 1.5).abs() < 1e-9);

        let along_y = elongated(3.0, 1.5, std::f64::consts::FRAC_PI_2);
        assert!(
            (along_y.position_angle() - std::f64::consts::FRAC_PI_2).abs() < 1e-9,
            "angle {}",
            along_y.position_angle()
        );
    }

    /// A form that is not positive definite is not a star.
    #[test]
    fn refuses_a_degenerate_shape() {
        let samples = render_elliptical(&elongated(3.0, 1.5, 0.4), 9, 0.0, 14);
        let saddle = EllipticalFit {
            a: 1.0,
            b: 2.0,
            c: 1.0, // determinant is negative
            ..elongated(3.0, 1.5, 0.4)
        };
        assert!(fit_elliptical_gaussian(&samples, saddle).is_none());
    }

    /// A satellite trail or diffraction spike must never be *reported* as an
    /// extremely elongated star.
    ///
    /// The fitter cannot return an implausible shape at all -- every candidate
    /// is checked before it is accepted -- so what a streak produces is the
    /// best shape within the cap, not a rejection. That is the contract worth
    /// pinning: whatever comes back describes something star-like, and a streak
    /// that survives here is thrown out later by the solver, when the position
    /// it implies fails to match the catalogue.
    #[test]
    fn never_reports_an_extreme_elongation() {
        let streak = elongated(12.0, 0.9, 0.3);
        let samples = render_elliptical(&streak, 14, 0.0, 15);

        let fit = fit_elliptical_gaussian(
            &samples,
            EllipticalFit::from_circular(&GaussianFit {
                x: streak.x,
                y: streak.y,
                amplitude: streak.amplitude,
                sigma: 3.0,
                background: 0.0,
            }),
        );

        if let Some(fit) = fit {
            assert!(
                fit.elongation() <= 5.0 + 1e-9,
                "reported a {:.1}:1 shape as a star",
                fit.elongation()
            );
            let (major, minor) = fit.sigmas();
            assert!((0.3..=20.0).contains(&major) && (0.3..=20.0).contains(&minor));
        }
    }

    fn moffat(radius_major: f64, radius_minor: f64, angle: f64, beta: f64) -> MoffatFit {
        let (a, b, c) = form(radius_major, radius_minor, angle);
        MoffatFit {
            x: 100.35,
            y: 200.62,
            amplitude: 0.4,
            background: 0.05,
            a,
            b,
            c,
            beta,
        }
    }

    fn render_moffat(truth: &MoffatFit, radius: i32, noise: f64, seed: u64) -> Vec<Sample> {
        let mut rng = StdRng::seed_from_u64(seed);
        let (cx, cy) = (truth.x.round() as i32, truth.y.round() as i32);
        let mut samples = Vec::new();
        for dy in -radius..=radius {
            for dx in -radius..=radius {
                let (x, y) = (cx + dx, cy + dy);
                if (x + y) % 2 != 0 {
                    continue;
                }
                let mut value = moffat_model(truth, f64::from(x), f64::from(y));
                if noise > 0.0 {
                    value += rng.random_range(-noise..noise);
                }
                samples.push(Sample {
                    x: f64::from(x),
                    y: f64::from(y),
                    value,
                    censored: false,
                });
            }
        }
        samples
    }

    fn seed_from(truth: &MoffatFit, offset: f64) -> MoffatFit {
        let gaussian = EllipticalFit {
            x: truth.x + offset,
            y: truth.y - offset,
            amplitude: truth.amplitude * 0.8,
            background: 0.0,
            a: 1.0 / 4.0,
            b: 0.0,
            c: 1.0 / 4.0,
        };
        MoffatFit::from_gaussian(&gaussian, 3.0)
    }

    #[test]
    fn recovers_a_known_moffat() {
        let truth = moffat(2.4, 1.5, 0.6, 2.8);
        let samples = render_moffat(&truth, 10, 0.0, 31);
        let fit = fit_moffat(&samples, seed_from(&truth, 0.3)).expect("fit succeeds");

        assert!((fit.x - truth.x).abs() < 1e-3, "x {} vs {}", fit.x, truth.x);
        assert!((fit.y - truth.y).abs() < 1e-3, "y {} vs {}", fit.y, truth.y);
        assert!(
            (fit.beta - truth.beta).abs() < 0.05,
            "beta {} vs {}",
            fit.beta,
            truth.beta
        );

        let (major, minor) = fit.radii();
        assert!((major - 2.4).abs() < 0.02, "major {major}");
        assert!((minor - 1.5).abs() < 0.02, "minor {minor}");
    }

    /// The reason for the extra parameter: a Gaussian cannot represent broad
    /// wings, so fitted to a real profile it compromises -- and the compromise
    /// moves the centre.
    #[test]
    fn beats_a_gaussian_on_a_broad_winged_star() {
        // beta = 2.0 is a markedly non-Gaussian profile, as real seeing is.
        let truth = moffat(2.2, 1.6, 0.5, 2.0);
        let mut gaussian_error = 0.0;
        let mut moffat_error = 0.0;
        let trials = 40u64;

        for trial in 0..trials {
            let samples = render_moffat(&truth, 10, 0.02, 300 + trial);

            let circular = fit_gaussian(
                &samples,
                GaussianFit {
                    x: truth.x + 0.3,
                    y: truth.y - 0.2,
                    amplitude: truth.amplitude,
                    sigma: 2.0,
                    background: 0.0,
                },
            )
            .expect("circular fit");
            let elliptical =
                fit_elliptical_gaussian(&samples, EllipticalFit::from_circular(&circular))
                    .expect("elliptical fit");
            gaussian_error += (elliptical.x - truth.x).hypot(elliptical.y - truth.y);

            let fit = fit_moffat(&samples, MoffatFit::from_gaussian(&elliptical, 3.0))
                .expect("moffat fit");
            moffat_error += (fit.x - truth.x).hypot(fit.y - truth.y);
        }

        gaussian_error /= trials as f64;
        moffat_error /= trials as f64;
        assert!(
            moffat_error < gaussian_error,
            "moffat averaged {moffat_error:.5} px, gaussian {gaussian_error:.5} px"
        );
    }

    #[test]
    fn measures_the_flux_of_a_moffat() {
        let truth = moffat(2.2, 1.8, 0.2, 2.5);
        let samples = render_moffat(&truth, 14, 0.0, 32);
        let fit = fit_moffat(&samples, seed_from(&truth, 0.2)).expect("fit succeeds");
        assert!(
            (fit.flux() / truth.flux() - 1.0).abs() < 0.02,
            "flux {:.4} vs {:.4}",
            fit.flux(),
            truth.flux()
        );
    }

    /// Half maximum must actually be where the profile is half its peak.
    #[test]
    fn fwhm_is_where_the_profile_halves() {
        let round = moffat(2.0, 2.0, 0.0, 3.0);
        let half_width = round.fwhm() / 2.0;

        let peak = moffat_model(&round, round.x, round.y) - round.background;
        let at_half = moffat_model(&round, round.x + half_width, round.y) - round.background;
        assert!(
            (at_half / peak - 0.5).abs() < 1e-9,
            "profile is {:.4} of its peak at half the fwhm",
            at_half / peak
        );
    }

    /// A profile that really is Gaussian should drive beta high, since a Moffat
    /// becomes a Gaussian in that limit.
    #[test]
    fn a_gaussian_star_pushes_beta_high() {
        let gaussian_truth = elongated(2.0, 2.0, 0.0);
        let samples = render_elliptical(&gaussian_truth, 9, 0.0, 33);

        let seed = MoffatFit::from_gaussian(&gaussian_truth, 3.0);
        let fit = fit_moffat(&samples, seed).expect("fit succeeds");
        assert!(
            fit.beta > 5.0,
            "beta stayed at {:.2} for a genuinely Gaussian star",
            fit.beta
        );
    }

    /// Below beta = 1 the profile's flux diverges, so the fit must refuse it.
    #[test]
    fn refuses_divergent_wings() {
        let truth = moffat(2.0, 2.0, 0.0, 2.5);
        let samples = render_moffat(&truth, 10, 0.0, 34);
        let bad = MoffatFit { beta: 0.5, ..truth };
        assert!(fit_moffat(&samples, bad).is_none());
    }

    #[test]
    fn moffat_refuses_too_few_samples() {
        let truth = moffat(2.0, 2.0, 0.0, 3.0);
        let samples = render_moffat(&truth, 2, 0.0, 35);
        assert!(fit_moffat(&samples, seed_from(&truth, 0.1)).is_none());
    }

    use crate::star::internal::is_green::{BLUE, GREEN, RED};

    fn colour_truth(radius_major: f64, radius_minor: f64, beta: f64) -> ColourMoffat {
        let (a, b, c) = form(radius_major, radius_minor, 0.4);
        ColourMoffat {
            x: 100.35,
            y: 200.62,
            a,
            b,
            c,
            beta,
            // A distinctly red star, with different sky levels per channel.
            amplitude: [0.60, 0.35, 0.12],
            background: [0.08, 0.05, 0.03],
        }
    }

    /// Renders a full Bayer mosaic: every pixel, coloured by its site.
    fn render_mosaic(
        truth: &ColourMoffat,
        radius: i32,
        noise: f64,
        seed: u64,
    ) -> Vec<ColourSample> {
        let mut rng = StdRng::seed_from_u64(seed);
        let (cx, cy) = (truth.x.round() as i32, truth.y.round() as i32);
        let mut samples = Vec::new();
        for dy in -radius..=radius {
            for dx in -radius..=radius {
                let (x, y) = (cx + dx, cy + dy);
                // RGGB: red at even/even, blue at odd/odd, green elsewhere.
                let channel = match (x.rem_euclid(2), y.rem_euclid(2)) {
                    (0, 0) => RED,
                    (1, 1) => BLUE,
                    _ => GREEN,
                };
                let sample = ColourSample {
                    x: f64::from(x),
                    y: f64::from(y),
                    value: 0.0,
                    channel,
                    censored: false,
                };
                let mut value = colour_model(truth, &sample);
                if noise > 0.0 {
                    value += rng.random_range(-noise..noise);
                }
                samples.push(ColourSample { value, ..sample });
            }
        }
        samples
    }

    fn colour_seed(truth: &ColourMoffat, offset: f64) -> ColourMoffat {
        ColourMoffat {
            x: truth.x + offset,
            y: truth.y - offset,
            a: 1.0 / 9.0,
            b: 0.0,
            c: 1.0 / 9.0,
            beta: 3.0,
            amplitude: [0.3; CHANNELS],
            background: [0.0; CHANNELS],
        }
    }

    #[test]
    fn recovers_a_coloured_star() {
        let truth = colour_truth(2.2, 1.6, 2.6);
        let samples = render_mosaic(&truth, 9, 0.0, 41);
        let fit = fit_colour_moffat(&samples, colour_seed(&truth, 0.3)).expect("fit succeeds");

        assert!((fit.x - truth.x).abs() < 1e-3, "x {} vs {}", fit.x, truth.x);
        assert!((fit.y - truth.y).abs() < 1e-3, "y {} vs {}", fit.y, truth.y);
        assert!((fit.beta - truth.beta).abs() < 0.05);

        // Each channel's own brightness and background must come back.
        for channel in 0..CHANNELS {
            assert!(
                (fit.amplitude[channel] - truth.amplitude[channel]).abs() < 0.01,
                "channel {channel} amplitude {} vs {}",
                fit.amplitude[channel],
                truth.amplitude[channel]
            );
            assert!(
                (fit.background[channel] - truth.background[channel]).abs() < 0.01,
                "channel {channel} background {} vs {}",
                fit.background[channel],
                truth.background[channel]
            );
        }
    }

    /// The point of the exercise: with all three colours the position is more
    /// precise than with green alone, because the star is sampled twice as
    /// densely.
    #[test]
    fn beats_a_green_only_fit() {
        let truth = colour_truth(1.5, 1.3, 2.5); // undersampled, as real frames are
        let mut green_error = 0.0;
        let mut colour_error = 0.0;
        let trials = 50u64;

        for trial in 0..trials {
            let mosaic = render_mosaic(&truth, 7, 0.02, 500 + trial);

            // Green pixels alone, fitted with the single-channel Moffat.
            let green: Vec<Sample> = mosaic
                .iter()
                .filter(|sample| sample.channel == GREEN)
                .map(|sample| Sample {
                    x: sample.x,
                    y: sample.y,
                    value: sample.value - truth.background[GREEN],
                    censored: false,
                })
                .collect();

            let green_seed = MoffatFit {
                x: truth.x + 0.25,
                y: truth.y - 0.2,
                amplitude: truth.amplitude[GREEN],
                background: 0.0,
                a: 1.0 / 9.0,
                b: 0.0,
                c: 1.0 / 9.0,
                beta: 3.0,
            };
            if let Some(fit) = fit_moffat(&green, green_seed) {
                green_error += (fit.x - truth.x).hypot(fit.y - truth.y);
            } else {
                green_error += 1.0; // a failure is worse than any success
            }

            let fit =
                fit_colour_moffat(&mosaic, colour_seed(&truth, 0.25)).expect("colour fit succeeds");
            colour_error += (fit.x - truth.x).hypot(fit.y - truth.y);
        }

        green_error /= trials as f64;
        colour_error /= trials as f64;
        assert!(
            colour_error < green_error,
            "colour averaged {colour_error:.5} px, green alone {green_error:.5} px"
        );
    }

    /// Pooling the channels without per-channel amplitudes biases the centroid
    /// toward whichever colour is over-weighted, because the colours sit on
    /// interleaved lattices. This pins that the joint fit does not do that.
    #[test]
    fn a_strongly_coloured_star_is_not_pulled_toward_a_lattice() {
        // Almost all of this star's light is red, so a naive pooling would drag
        // the centroid onto the red sites.
        let mut truth = colour_truth(1.6, 1.5, 2.5);
        truth.amplitude = [0.9, 0.08, 0.02];

        let samples = render_mosaic(&truth, 8, 0.0, 42);
        let fit = fit_colour_moffat(&samples, colour_seed(&truth, 0.2)).expect("fit succeeds");

        assert!(
            (fit.x - truth.x).hypot(fit.y - truth.y) < 0.01,
            "centroid moved to ({:.4}, {:.4}) from ({:.4}, {:.4})",
            fit.x,
            fit.y,
            truth.x,
            truth.y
        );
    }

    /// A channel with too few pixels of its own cannot pin its amplitude
    /// against its background, and would drag the shared shape with it.
    #[test]
    fn refuses_when_a_channel_is_barely_sampled() {
        let truth = colour_truth(2.0, 1.8, 2.5);
        let mut kept_blue = 0;
        let mut samples = render_mosaic(&truth, 9, 0.0, 43);
        samples.retain(|sample| {
            if sample.channel != BLUE {
                return true;
            }
            kept_blue += 1;
            kept_blue <= 3
        });
        assert_eq!(
            kept_blue.min(4),
            4,
            "the mosaic should have had blue to remove"
        );
        assert!(fit_colour_moffat(&samples, colour_seed(&truth, 0.2)).is_none());
    }

    #[test]
    fn refuses_a_negative_amplitude() {
        let truth = colour_truth(2.0, 1.8, 2.5);
        let samples = render_mosaic(&truth, 9, 0.0, 44);
        let bad = ColourMoffat {
            amplitude: [-0.5, 0.3, 0.2],
            ..colour_seed(&truth, 0.0)
        };
        assert!(fit_colour_moffat(&samples, bad).is_none());
    }

    /// Keeping a clipped core as a lower bound must locate the star better than
    /// discarding it does.
    ///
    /// Both fits see identical unsaturated pixels; the only difference is
    /// whether the clipped ones are present as one-sided constraints. The star
    /// is elongated and offset from the pixel grid, which is when a wings-only
    /// fit has least to go on.
    #[test]
    fn censoring_a_clipped_core_beats_discarding_it() {
        let mut truth = elongated(2.6, 1.7, 0.5);
        // Clipped hard enough that little wing is left: with a gentler cut both
        // fits recover the star from its wings alone and the bound adds
        // nothing, which is itself the finding -- censoring earns its keep only
        // when the core it replaces was carrying real information.
        truth.amplitude = 40.0;
        let limit = 0.9;

        let mut discarded_error = 0.0;
        let mut censored_error = 0.0;
        let trials = 30u64;

        for trial in 0..trials {
            let mut rng = StdRng::seed_from_u64(700 + trial);
            let (cx, cy) = (truth.x.round() as i32, truth.y.round() as i32);

            let mut kept = Vec::new();
            let mut all = Vec::new();
            for dy in -9..=9 {
                for dx in -9..=9 {
                    let (x, y) = (cx + dx, cy + dy);
                    if (x + y) % 2 != 0 {
                        continue;
                    }
                    let clean = elliptical_model(&truth, f64::from(x), f64::from(y));
                    let value = clean + rng.random_range(-0.01..0.01);

                    if value >= limit {
                        // Discarded from one fit, kept as a bound in the other.
                        all.push(Sample {
                            x: f64::from(x),
                            y: f64::from(y),
                            value: limit,
                            censored: true,
                        });
                    } else {
                        kept.push(Sample {
                            x: f64::from(x),
                            y: f64::from(y),
                            value,
                            censored: false,
                        });
                        all.push(Sample {
                            x: f64::from(x),
                            y: f64::from(y),
                            value,
                            censored: false,
                        });
                    }
                }
            }
            assert!(all.len() > kept.len(), "the star should have clipped");

            let seed = EllipticalFit {
                x: truth.x + 0.3,
                y: truth.y - 0.25,
                amplitude: 0.8,
                background: 0.0,
                a: 1.0 / 6.0,
                b: 0.0,
                c: 1.0 / 6.0,
            };

            let discarded = fit_elliptical_gaussian(&kept, seed).expect("wings-only fit");
            discarded_error += (discarded.x - truth.x).hypot(discarded.y - truth.y);

            let censored = fit_elliptical_gaussian(&all, seed).expect("censored fit");
            censored_error += (censored.x - truth.x).hypot(censored.y - truth.y);
        }

        discarded_error /= trials as f64;
        censored_error /= trials as f64;
        assert!(
            censored_error < discarded_error,
            "censored averaged {censored_error:.5} px, discarding averaged {discarded_error:.5} px"
        );
    }

    /// A censored sample must cost nothing once the model clears its bound:
    /// a core that rises above the clipping level is entirely consistent with a
    /// pixel that clipped, and penalising it would fit the clipping.
    #[test]
    fn a_cleared_bound_costs_nothing() {
        assert_eq!(residual_of(0.9, true, 1.4), None);
        assert_eq!(residual_of(0.9, true, 0.9), None);
        // Below the bound it is a real discrepancy.
        let close = |actual: Option<f64>, expected: f64| {
            assert!(
                actual.is_some_and(|value| (value - expected).abs() < 1e-12),
                "{actual:?} is not {expected}"
            );
        };
        close(residual_of(0.9, true, 0.4), 0.5);
        // An ordinary sample always counts, in either direction.
        close(residual_of(0.9, false, 1.4), -0.5);
        close(residual_of(0.9, false, 0.4), 0.5);
    }

    /// The reported uncertainty has to mean something: a star measured under
    /// more noise must report a larger one, and the figure must be in the right
    /// ballpark against the scatter actually observed.
    #[test]
    fn uncertainty_tracks_the_noise() {
        let truth = colour_truth(2.0, 1.8, 2.5);
        let mut previous = 0.0;

        for noise in [0.005, 0.02, 0.08] {
            let mut reported = 0.0;
            let mut scatter = Vec::new();
            let trials = 30u64;

            for trial in 0..trials {
                let samples = render_mosaic(&truth, 9, noise, 800 + trial);
                let fit =
                    fit_colour_moffat(&samples, colour_seed(&truth, 0.2)).expect("fit succeeds");
                reported += colour_position_uncertainty(&samples, &fit).expect("an estimate");
                scatter.push((fit.x - truth.x).hypot(fit.y - truth.y));
            }

            reported /= trials as f64;
            let observed =
                (scatter.iter().map(|e| e * e).sum::<f64>() / scatter.len() as f64).sqrt();

            assert!(
                reported > previous,
                "uncertainty did not grow with noise: {reported:.5} after {previous:.5}"
            );
            // Within a factor of three of the real scatter is enough to weight by.
            assert!(
                reported > observed / 3.0 && reported < observed * 3.0,
                "reported {reported:.5} px against observed scatter {observed:.5} px"
            );
            previous = reported;
        }
    }

    /// A star whose core clipped is pinned only by its wings, so it must report
    /// a larger uncertainty than the same star measured intact.
    #[test]
    fn a_clipped_star_reports_less_confidence() {
        let mut truth = colour_truth(2.2, 1.9, 2.5);
        truth.amplitude = [3.0, 2.5, 1.5];
        let limit = 0.9;

        let intact = render_mosaic(&truth, 9, 0.01, 61);
        let clipped: Vec<ColourSample> = intact
            .iter()
            .map(|sample| ColourSample {
                x: sample.x,
                y: sample.y,
                channel: sample.channel,
                value: sample.value.min(limit),
                censored: sample.value >= limit,
            })
            .collect();
        assert!(
            clipped.iter().any(|sample| sample.censored),
            "the test star should have clipped"
        );

        let seed = colour_seed(&truth, 0.2);
        let intact_fit = fit_colour_moffat(&intact, seed).expect("intact fit");
        let clipped_fit = fit_colour_moffat(&clipped, seed).expect("clipped fit");

        let intact_sigma = colour_position_uncertainty(&intact, &intact_fit).expect("estimate");
        let clipped_sigma = colour_position_uncertainty(&clipped, &clipped_fit).expect("estimate");

        assert!(
            clipped_sigma > intact_sigma,
            "clipped star reported {clipped_sigma:.5} px, intact {intact_sigma:.5} px"
        );
    }
}
