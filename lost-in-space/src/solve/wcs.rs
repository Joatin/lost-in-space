//! The world coordinate system: the mapping between pixels and the sky.
//!
//! This is a gnomonic (TAN) projection, the standard for astronomical imaging
//! and what a telescope's optics actually produce to first order. It is made of
//! two parts:
//!
//! * a **tangent point** on the sphere, with an east/north basis;
//! * an **affine map** from pixel coordinates to tangent-plane coordinates.
//!
//! The affine map is six numbers rather than a similarity's four. That is
//! deliberate: it absorbs the parity flip of a mirrored optical train and the
//! small shear a camera that is not quite square to the optical axis
//! introduces, both of which a rotation-and-scale-only model would push into
//! the residuals and mistake for bad matches.
//!
//! Solving *for* a `Wcs` is [`Wcs::fit`]; everything else here is using one.

use realpix::Vec3;

use super::distortion::Distortion;

/// A gnomonic mapping between pixel and sky coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wcs {
    /// The direction the projection is tangent to.
    centre: Vec3,
    east: Vec3,
    north: Vec3,
    /// `xi = x_coefficients . (x, y, 1)`, in radians.
    x_coefficients: [f64; 3],
    /// `eta = y_coefficients . (x, y, 1)`, in radians.
    y_coefficients: [f64; 3],
    /// Optical distortion, applied to pixels before the linear map.
    ///
    /// Kept separate rather than folded in, because the linear part is what
    /// `pixel_scale`, `roll` and `is_mirrored` describe, and because a lens's
    /// distortion outlives any one exposure -- it can be carried over to other
    /// frames from the same optics.
    distortion: Option<Distortion>,
}

impl Wcs {
    /// Builds a WCS from a tangent point and an affine pixel-to-tangent map.
    pub fn new(centre: Vec3, x_coefficients: [f64; 3], y_coefficients: [f64; 3]) -> Option<Self> {
        let centre = normalise(centre)?;
        let (east, north) = basis(centre);
        let wcs = Self {
            centre,
            east,
            north,
            x_coefficients,
            y_coefficients,
            distortion: None,
        };
        wcs.determinant().is_finite().then_some(wcs)
    }

    /// This WCS with a distortion model attached.
    pub fn with_distortion(mut self, distortion: Distortion) -> Self {
        self.distortion = Some(distortion);
        self
    }

    /// Just the linear part, with any distortion dropped.
    pub fn without_distortion(mut self) -> Self {
        self.distortion = None;
        self
    }

    /// The optical distortion attached to this solution, if one was fitted.
    pub fn distortion(&self) -> Option<&Distortion> {
        self.distortion.as_ref()
    }

    /// The sky direction a pixel looks at.
    pub fn pixel_to_sky(&self, x: f64, y: f64) -> Vec3 {
        let (xi, eta) = self.pixel_to_tangent(x, y);
        // The inverse gnomonic projection is exact in this form: a point on the
        // tangent plane and the sphere's centre define the line of sight.
        normalise([
            self.centre[0] + xi * self.east[0] + eta * self.north[0],
            self.centre[1] + xi * self.east[1] + eta * self.north[1],
            self.centre[2] + xi * self.east[2] + eta * self.north[2],
        ])
        .unwrap_or(self.centre)
    }

    /// The pixel a sky direction lands on, or `None` if it is behind the camera.
    ///
    /// The distortion is applied last, so the result is where the star would
    /// actually be *measured*, not where an ideal lens would put it.
    pub fn sky_to_pixel(&self, direction: Vec3) -> Option<(f64, f64)> {
        let depth = dot(direction, self.centre);
        if depth <= 0.0 {
            return None;
        }

        let xi = dot(direction, self.east) / depth;
        let eta = dot(direction, self.north) / depth;

        let [a0, a1, a2] = self.x_coefficients;
        let [b0, b1, b2] = self.y_coefficients;
        let determinant = a0 * b1 - a1 * b0;
        if determinant == 0.0 || !determinant.is_finite() {
            return None;
        }

        let xi = xi - a2;
        let eta = eta - b2;
        let x = (b1 * xi - a1 * eta) / determinant;
        let y = (a0 * eta - b0 * xi) / determinant;

        Some(match &self.distortion {
            Some(distortion) => distortion.distort(x, y),
            None => (x, y),
        })
    }

    /// Tangent-plane coordinates of a pixel, in radians.
    ///
    /// The distortion correction is applied first, so this is the full model.
    pub fn pixel_to_tangent(&self, x: f64, y: f64) -> (f64, f64) {
        let (x, y) = match &self.distortion {
            Some(distortion) => distortion.correct(x, y),
            None => (x, y),
        };
        let [a0, a1, a2] = self.x_coefficients;
        let [b0, b1, b2] = self.y_coefficients;
        (a0 * x + a1 * y + a2, b0 * x + b1 * y + b2)
    }

    /// The affine map's coefficients, as `(x_coefficients, y_coefficients)`.
    ///
    /// Each is dotted with `(x, y, 1)` to give a tangent-plane coordinate in
    /// radians.
    pub fn linear(&self) -> ([f64; 3], [f64; 3]) {
        (self.x_coefficients, self.y_coefficients)
    }

    /// The directions the tangent plane's two axes point along, as `(xi, eta)`.
    ///
    /// These are an arbitrary orthonormal pair, chosen for numerical comfort
    /// rather than to mean anything: near the poles they are **not** east and
    /// north. Anything that needs those has to rotate into them --
    /// [`Wcs::to_fits`] does.
    pub fn tangent_basis(&self) -> (Vec3, Vec3) {
        (self.east, self.north)
    }

    /// The direction the projection is tangent to.
    pub fn tangent_point(&self) -> Vec3 {
        self.centre
    }

    fn determinant(&self) -> f64 {
        self.x_coefficients[0] * self.y_coefficients[1]
            - self.x_coefficients[1] * self.y_coefficients[0]
    }

    /// Radians per pixel, as the geometric mean of the two axes.
    pub fn pixel_scale(&self) -> f64 {
        self.determinant().abs().sqrt()
    }

    /// Whether the image is mirrored relative to the sky.
    ///
    /// A negative determinant means the map reverses handedness, which happens
    /// with an odd number of reflections in the optical train -- a star diagonal,
    /// for instance.
    pub fn is_mirrored(&self) -> bool {
        self.determinant() < 0.0
    }

    /// The position angle of the image's y axis, east of north, in radians.
    pub fn roll(&self) -> f64 {
        self.y_coefficients[1].atan2(self.x_coefficients[1])
    }

    /// Fits a WCS to pixel/direction correspondences by least squares.
    ///
    /// Needs at least three pairs; more are strongly preferred, since three
    /// leaves no residual to judge the fit by. The tangent point is anchored at
    /// the sky position of the inputs' pixel centroid -- see
    /// [`Wcs::fit_at_pixel`] for why the anchor matters.
    pub fn fit(pairs: &[(f64, f64, Vec3)]) -> Option<Self> {
        let count = pairs.len() as f64;
        let x = pairs.iter().map(|(x, _, _)| x).sum::<f64>() / count;
        let y = pairs.iter().map(|(_, y, _)| y).sum::<f64>() / count;
        Self::fit_at_pixel(pairs, x, y)
    }

    /// [`Wcs::fit_at_pixel`], with each correspondence weighted.
    ///
    /// Weights should be inverse variances -- one over the square of each
    /// star's positional standard error. Stars differ enormously in how well
    /// they are pinned: a faint one or one whose core clipped says much less
    /// about where the camera pointed than a well-measured one, and an
    /// unweighted fit lets them say it just as loudly.
    pub fn fit_at_pixel_weighted(
        pairs: &[(f64, f64, Vec3)],
        weights: &[f64],
        x: f64,
        y: f64,
    ) -> Option<Self> {
        if pairs.len() < 3 || weights.len() != pairs.len() {
            return None;
        }

        let mut sum = [0.0; 3];
        for (_, _, direction) in pairs {
            sum = add(sum, *direction);
        }
        let mut anchor = normalise(sum)?;
        let mut fit = Self::fit_about_weighted(pairs, weights, anchor)?;

        for _ in 0..16 {
            let moved = fit.pixel_to_sky(x, y);
            let step = realpix::angular_distance(anchor, moved);
            anchor = moved;
            fit = Self::fit_about_weighted(pairs, weights, anchor)?;
            if step < 1e-15 {
                break;
            }
        }

        Some(fit)
    }

    /// Fits a WCS whose tangent point is the sky position of `(x, y)`.
    ///
    /// The anchor is not a free choice. A pixel-to-tangent-plane map is affine
    /// only about the projection's *own* tangent point -- the optical axis.
    /// Re-expressing the same projection about a different point is a
    /// homography, not an affine map, so an affine fit anchored away from the
    /// axis carries a model error growing as the anchor's offset times the
    /// square of the field radius. Over a few degrees that is seconds of arc:
    /// small enough to miss in testing, large enough to matter in the answer.
    ///
    /// Anchoring at the image centre, where the optical axis very nearly is,
    /// keeps that term negligible. This is also what the FITS convention means
    /// by `CRPIX` and `CRVAL`.
    pub fn fit_at_pixel(pairs: &[(f64, f64, Vec3)], x: f64, y: f64) -> Option<Self> {
        if pairs.len() < 3 {
            return None;
        }

        // Finding the anchor needs a fit, and the fit needs the anchor, so this
        // iterates: each pass re-fits about the current guess and reads off
        // where `(x, y)` now looks. A fit anchored off-axis carries model error
        // that displaces the anchor, so a single pass lands short -- but the
        // error shrinks quadratically and a handful of passes reach the
        // floating-point floor.
        let mut sum = [0.0; 3];
        for (_, _, direction) in pairs {
            sum = add(sum, *direction);
        }
        let mut anchor = normalise(sum)?;
        let mut fit = Self::fit_about(pairs, anchor)?;

        for _ in 0..16 {
            let moved = fit.pixel_to_sky(x, y);
            let step = realpix::angular_distance(anchor, moved);
            anchor = moved;
            fit = Self::fit_about(pairs, anchor)?;
            if step < 1e-15 {
                break;
            }
        }

        Some(fit)
    }

    /// Fits a WCS with the tangent point fixed at `centre`.
    ///
    /// Refinement uses this so that the tangent point stays put between
    /// iterations and the fit cannot drift along with it.
    pub fn fit_about(pairs: &[(f64, f64, Vec3)], centre: Vec3) -> Option<Self> {
        Self::fit_about_weighted(pairs, &vec![1.0; pairs.len()], centre)
    }

    /// [`Wcs::fit_about`], with each correspondence weighted.
    fn fit_about_weighted(
        pairs: &[(f64, f64, Vec3)],
        weights: &[f64],
        centre: Vec3,
    ) -> Option<Self> {
        if pairs.len() < 3 || weights.len() != pairs.len() {
            return None;
        }
        let centre = normalise(centre)?;
        let (east, north) = basis(centre);

        // Two independent least-squares problems sharing one normal matrix:
        // (x, y, 1) -> xi and (x, y, 1) -> eta.
        let mut normal = [[0.0f64; 3]; 3];
        let mut rhs_xi = [0.0f64; 3];
        let mut rhs_eta = [0.0f64; 3];

        for ((x, y, direction), weight) in pairs.iter().zip(weights) {
            let depth = dot(*direction, centre);
            if depth <= 0.0 {
                return None;
            }
            let xi = dot(*direction, east) / depth;
            let eta = dot(*direction, north) / depth;

            let row = [*x, *y, 1.0];
            for i in 0..3 {
                for j in 0..3 {
                    normal[i][j] += weight * row[i] * row[j];
                }
                rhs_xi[i] += weight * row[i] * xi;
                rhs_eta[i] += weight * row[i] * eta;
            }
        }

        let x_coefficients = solve_3x3(normal, rhs_xi)?;
        let y_coefficients = solve_3x3(normal, rhs_eta)?;

        Self::new(centre, x_coefficients, y_coefficients)
    }

    /// The angular residual, in radians, between a correspondence and this fit.
    pub fn residual(&self, x: f64, y: f64, direction: Vec3) -> f64 {
        realpix::angular_distance(self.pixel_to_sky(x, y), direction)
    }

    /// The radius, in radians, of a circle covering an image of this size.
    pub fn field_radius(&self, width: f64, height: f64) -> f64 {
        let centre = self.pixel_to_sky(width / 2.0, height / 2.0);
        [(0.0, 0.0), (width, 0.0), (0.0, height), (width, height)]
            .into_iter()
            .map(|(x, y)| realpix::angular_distance(centre, self.pixel_to_sky(x, y)))
            .fold(0.0, f64::max)
    }
}

/// Solves a symmetric 3x3 system by Gaussian elimination with partial pivoting.
fn solve_3x3(mut matrix: [[f64; 3]; 3], mut rhs: [f64; 3]) -> Option<[f64; 3]> {
    for column in 0..3 {
        let mut pivot = column;
        for row in column + 1..3 {
            if matrix[row][column].abs() > matrix[pivot][column].abs() {
                pivot = row;
            }
        }
        if matrix[pivot][column].abs() < 1e-12 {
            return None; // singular: the points are collinear or coincident
        }
        matrix.swap(column, pivot);
        rhs.swap(column, pivot);

        for row in column + 1..3 {
            let factor = matrix[row][column] / matrix[column][column];
            let (upper, lower) = matrix.split_at_mut(row);
            let pivot_row = &upper[column];
            for (target, pivot) in lower[0][column..3].iter_mut().zip(&pivot_row[column..3]) {
                *target -= factor * pivot;
            }
            rhs[row] -= factor * rhs[column];
        }
    }

    let mut solution = [0.0; 3];
    for row in (0..3).rev() {
        let mut value = rhs[row];
        for column in row + 1..3 {
            value -= matrix[row][column] * solution[column];
        }
        solution[row] = value / matrix[row][row];
    }

    solution.iter().all(|v| v.is_finite()).then_some(solution)
}

/// An east/north basis at `centre`.
fn basis(centre: Vec3) -> (Vec3, Vec3) {
    let reference = if centre[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let east = normalise(cross(reference, centre)).unwrap_or([0.0, 1.0, 0.0]);
    let north = cross(centre, east);
    (east, north)
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalise(v: Vec3) -> Option<Vec3> {
    let length = dot(v, v).sqrt();
    if length <= 0.0 || !length.is_finite() {
        return None;
    }
    Some([v[0] / length, v[1] / length, v[2] / length])
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng, rngs::StdRng};

    /// Builds a WCS the way a real camera would define one, with its optical
    /// axis -- the projection's tangent point -- at pixel `(ref_x, ref_y)`.
    fn camera_at(
        ra: f64,
        dec: f64,
        roll: f64,
        scale: f64,
        mirrored: bool,
        ref_x: f64,
        ref_y: f64,
    ) -> Wcs {
        let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
        let (sin, cos) = roll.sin_cos();
        let flip = if mirrored { -1.0 } else { 1.0 };
        let a = [scale * cos, -scale * sin];
        let b = [flip * scale * sin, flip * scale * cos];
        Wcs::new(
            centre,
            [a[0], a[1], -(a[0] * ref_x + a[1] * ref_y)],
            [b[0], b[1], -(b[0] * ref_x + b[1] * ref_y)],
        )
        .unwrap()
    }

    fn camera(ra: f64, dec: f64, roll: f64, scale: f64, mirrored: bool) -> Wcs {
        camera_at(ra, dec, roll, scale, mirrored, 0.0, 0.0)
    }

    #[test]
    fn pixels_round_trip_through_the_sky() {
        let wcs = camera(1.2, -0.4, 0.7, 2.66f64.to_radians() / 3600.0, false);
        for (x, y) in [(0.0, 0.0), (100.0, -250.0), (3492.0, 2330.0)] {
            let direction = wcs.pixel_to_sky(x, y);
            let (back_x, back_y) = wcs.sky_to_pixel(direction).unwrap();
            assert!((back_x - x).abs() < 1e-9, "{back_x} != {x}");
            assert!((back_y - y).abs() < 1e-9, "{back_y} != {y}");
        }
    }

    #[test]
    fn reports_its_own_scale_and_parity() {
        let scale = 2.66f64.to_radians() / 3600.0;
        for mirrored in [false, true] {
            let wcs = camera(0.3, 0.9, 1.1, scale, mirrored);
            assert!((wcs.pixel_scale() - scale).abs() / scale < 1e-12);
            assert_eq!(wcs.is_mirrored(), mirrored);
        }
    }

    /// The fit must recover a WCS exactly from noise-free correspondences,
    /// when anchored at the same pixel the truth is tangent to.
    #[test]
    fn fitting_recovers_a_known_wcs() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let (axis_x, axis_y) = (2000.0, 1500.0);

        for mirrored in [false, true] {
            let truth = camera_at(2.5, 0.6, -0.4, scale, mirrored, axis_x, axis_y);

            let pairs: Vec<(f64, f64, Vec3)> = [
                (10.0, 20.0),
                (3000.0, 100.0),
                (500.0, 2500.0),
                (2800.0, 2300.0),
                (1500.0, 1200.0),
            ]
            .into_iter()
            .map(|(x, y)| (x, y, truth.pixel_to_sky(x, y)))
            .collect();

            let fitted = Wcs::fit_at_pixel(&pairs, axis_x, axis_y).expect("fit succeeds");

            assert!((fitted.pixel_scale() - scale).abs() / scale < 1e-9);
            assert_eq!(fitted.is_mirrored(), mirrored);
            for (x, y, direction) in &pairs {
                let residual = fitted.residual(*x, *y, *direction).to_degrees() * 3600.0;
                assert!(residual < 1e-6, "residual {residual} arcsec");
            }
            let offset = realpix::angular_distance(
                fitted.tangent_point(),
                truth.pixel_to_sky(axis_x, axis_y),
            );
            assert!(offset < 1e-12, "tangent point off by {offset} rad");
        }
    }

    /// Anchoring away from the optical axis costs accuracy. This pins how much,
    /// so that the choice of anchor stays a deliberate one.
    #[test]
    fn anchoring_away_from_the_optical_axis_costs_arcseconds() {
        let scale = 2.66f64.to_radians() / 3600.0;
        let (axis_x, axis_y) = (3492.0, 2330.0);
        let truth = camera_at(1.4, 0.59, 0.2, scale, false, axis_x, axis_y);

        let pairs: Vec<(f64, f64, Vec3)> = (0..200)
            .map(|i| {
                let x = (i % 20) as f64 * 360.0;
                let y = (i / 20) as f64 * 460.0;
                (x, y, truth.pixel_to_sky(x, y))
            })
            .collect();

        let centred = Wcs::fit_at_pixel(&pairs, axis_x, axis_y).unwrap();
        let corner = Wcs::fit_at_pixel(&pairs, 0.0, 0.0).unwrap();

        let worst = |wcs: &Wcs| {
            pairs
                .iter()
                .map(|(x, y, d)| wcs.residual(*x, *y, *d).to_degrees() * 3600.0)
                .fold(0.0, f64::max)
        };

        assert!(worst(&centred) < 1e-6, "on-axis fit should be exact");
        assert!(
            worst(&corner) > 0.1,
            "off-axis anchoring was expected to cost real accuracy, got {}",
            worst(&corner)
        );
    }

    /// With centroid noise the fit should land well inside the noise itself --
    /// that is the whole point of using every matched star rather than four.
    #[test]
    fn fitting_averages_down_centroid_noise() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let truth = camera_at(1.0, -0.2, 0.3, scale, false, 2000.0, 1500.0);
        let mut rng = StdRng::seed_from_u64(7);

        let pairs: Vec<(f64, f64, Vec3)> = (0..200)
            .map(|_| {
                let x: f64 = rng.random_range(0.0..4000.0);
                let y: f64 = rng.random_range(0.0..3000.0);
                let direction = truth.pixel_to_sky(x, y);
                // Half a pixel of centroid error.
                let noise_x: f64 = rng.random_range(-0.5..0.5);
                let noise_y: f64 = rng.random_range(-0.5..0.5);
                (x + noise_x, y + noise_y, direction)
            })
            .collect();

        let fitted = Wcs::fit_at_pixel(&pairs, 2000.0, 1500.0).expect("fit succeeds");
        let offset =
            realpix::angular_distance(fitted.tangent_point(), truth.pixel_to_sky(2000.0, 1500.0));
        let half_pixel = scale / 2.0;
        assert!(
            offset < half_pixel,
            "tangent point off by {} pixels",
            offset / scale
        );
    }

    /// A weighted fit must actually listen to its weights: a badly-measured
    /// star, told it is badly measured, must not drag the solution.
    #[test]
    fn weighting_discounts_an_unreliable_star() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let (axis_x, axis_y) = (2000.0, 1500.0);
        let truth = camera_at(1.1, 0.3, 0.2, scale, false, axis_x, axis_y);

        let mut pairs: Vec<(f64, f64, Vec3)> = (0..60)
            .map(|index| {
                let x = 200.0 + f64::from(index % 10) * 380.0;
                let y = 150.0 + f64::from(index / 10) * 480.0;
                (x, y, truth.pixel_to_sky(x, y))
            })
            .collect();

        // One star measured twenty pixels out of place.
        let (bad_x, bad_y, direction) = pairs[7];
        pairs[7] = (bad_x + 20.0, bad_y - 20.0, direction);

        let error_of = |wcs: &Wcs| -> f64 {
            pairs
                .iter()
                .enumerate()
                .filter(|(index, _)| *index != 7)
                .map(|(_, (x, y, d))| wcs.residual(*x, *y, *d).to_degrees() * 3600.0)
                .fold(0.0, f64::max)
        };

        let equal = vec![1.0; pairs.len()];
        let unweighted =
            Wcs::fit_at_pixel_weighted(&pairs, &equal, axis_x, axis_y).expect("fit succeeds");

        let mut weights = equal.clone();
        weights[7] = 0.001;
        let weighted =
            Wcs::fit_at_pixel_weighted(&pairs, &weights, axis_x, axis_y).expect("fit succeeds");

        assert!(
            error_of(&weighted) < error_of(&unweighted) / 5.0,
            "weighting barely helped: {:.4}\" against {:.4}\"",
            error_of(&weighted),
            error_of(&unweighted)
        );
    }

    /// Equal weights must reproduce the unweighted fit exactly.
    #[test]
    fn equal_weights_match_the_plain_fit() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let truth = camera_at(0.4, -0.7, 1.3, scale, false, 1000.0, 800.0);
        let pairs: Vec<(f64, f64, Vec3)> = [
            (10.0, 20.0),
            (1900.0, 60.0),
            (80.0, 1500.0),
            (1700.0, 1400.0),
        ]
        .into_iter()
        .map(|(x, y)| (x, y, truth.pixel_to_sky(x, y)))
        .collect();

        let plain = Wcs::fit_at_pixel(&pairs, 1000.0, 800.0).unwrap();
        let weighted =
            Wcs::fit_at_pixel_weighted(&pairs, &vec![1.0; pairs.len()], 1000.0, 800.0).unwrap();
        assert_eq!(plain, weighted);
    }

    #[test]
    fn collinear_points_do_not_produce_a_fit() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let truth = camera(0.0, 0.0, 0.0, scale, false);
        let pairs: Vec<(f64, f64, Vec3)> = (0..5)
            .map(|i| {
                let x = i as f64 * 100.0;
                (x, 0.0, truth.pixel_to_sky(x, 0.0))
            })
            .collect();
        assert!(Wcs::fit(&pairs).is_none());
    }

    #[test]
    fn works_at_the_pole() {
        let scale = 2.0f64.to_radians() / 3600.0;
        let truth = camera_at(
            0.0,
            std::f64::consts::FRAC_PI_2 - 1e-6,
            0.4,
            scale,
            false,
            1000.0,
            900.0,
        );
        let pairs: Vec<(f64, f64, Vec3)> = [
            (0.0, 0.0),
            (2000.0, 50.0),
            (100.0, 1800.0),
            (1900.0, 1700.0),
        ]
        .into_iter()
        .map(|(x, y)| (x, y, truth.pixel_to_sky(x, y)))
        .collect();

        let fitted = Wcs::fit_at_pixel(&pairs, 1000.0, 900.0).expect("fit succeeds at the pole");
        for (x, y, direction) in &pairs {
            assert!(fitted.residual(*x, *y, *direction).to_degrees() * 3600.0 < 1e-6);
        }
    }

    #[test]
    fn field_radius_covers_the_corners() {
        let scale = 2.66f64.to_radians() / 3600.0;
        let wcs = camera(1.0, 0.5, 0.0, scale, false);
        let radius = wcs.field_radius(6984.0, 4660.0);
        let expected = (6984.0f64.powi(2) + 4660.0f64.powi(2)).sqrt() / 2.0 * scale;
        assert!(
            (radius - expected).abs() / expected < 0.01,
            "{radius} vs {expected}"
        );
    }

    #[test]
    fn directions_behind_the_camera_have_no_pixel() {
        let wcs = camera(0.0, 0.0, 0.0, 2.0f64.to_radians() / 3600.0, false);
        assert!(wcs.sky_to_pixel([-1.0, 0.0, 0.0]).is_none());
    }
}
