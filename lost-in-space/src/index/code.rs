//! The canonical geometric code of a four-star quad.
//!
//! A quad's code is what makes blind solving possible: it is a description of
//! the *shape* four stars make, independent of where they are on the sky, how
//! the camera was rotated, and what the image scale was. The catalogue side and
//! the image side must compute it identically, down to the tie-breaks, or a
//! match never lands -- so both go through this module and nothing else.
//!
//! # Construction
//!
//! The four stars are projected gnomonically about their own centroid, giving a
//! flat tangent plane in which the image's own gnomonic geometry is reproduced
//! to third order. In that plane:
//!
//! 1. `A` and `B` are the most widely separated pair.
//! 2. Coordinates are the similarity transform taking `A` to `(0, 0)` and `B`
//!    to `(1, 1)`. Translation, rotation and scale all drop out here.
//! 3. `C` and `D` are the remaining two, and the code is
//!    `(x_c, y_c, x_d, y_d)`.
//!
//! `C` and `D` are required to fall inside the circle having `AB` as its
//! diameter. Being defined purely by `A` and `B`, that test is itself invariant
//! under rotation, and it bounds the code to a known box -- which is what lets
//! the lookup grid be a fixed, memory-mappable table.
//!
//! # Symmetries
//!
//! Three relabelings describe the same four stars, and each is resolved here so
//! that one shape always yields one code:
//!
//! * `C` and `D` swap -- resolved by requiring `x_c <= x_d`.
//! * `A` and `B` swap, which maps every point `(x, y)` to `(1 - x, 1 - y)` --
//!   resolved by requiring `x_c + x_d <= 1`.
//! * A mirror image, which maps `(x, y)` to `(y, x)` -- *not* resolved, because
//!   handedness is real information: an image is mirrored or it is not,
//!   depending on the optical train. The index stores one handedness and the
//!   solver queries [`QuadCode::mirrored`] alongside the original, which keeps
//!   the index half the size at the cost of a second probe.

use realpix::Vec3;

/// The lowest value a code component can take.
///
/// `C` and `D` lie within the circle of centre `(0.5, 0.5)` and radius
/// `sqrt(2) / 2` -- the circle on `AB` as diameter, in code coordinates.
pub const CODE_MIN: f64 = 0.5 - core::f64::consts::FRAC_1_SQRT_2;

/// The highest value a code component can take. See [`CODE_MIN`].
pub const CODE_MAX: f64 = 0.5 + core::f64::consts::FRAC_1_SQRT_2;

/// The width of the code range, `CODE_MAX - CODE_MIN`.
pub const CODE_SPAN: f64 = CODE_MAX - CODE_MIN;

/// The squared radius of the circle `C` and `D` must fall inside.
const CONTAINMENT_R2: f64 = 0.5;

/// A point on the tangent plane, in units of the sphere's radius.
pub type Point = [f64; 2];

/// The canonical code of one quad, together with the star ordering it implies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuadCode {
    /// `(x_c, y_c, x_d, y_d)`, each within [`CODE_MIN`]..=[`CODE_MAX`].
    ///
    /// `f32` is deliberate: the span is ~1.41 and `f32` resolves it to about
    /// 1e-7, while the tolerance a match is tested at is ~5e-3. Halving the
    /// index's code table is worth far more than the unused precision.
    pub values: [f32; 4],

    /// Which input star plays `A`, `B`, `C`, `D`, as indices into the input.
    ///
    /// The solver needs this: a code match is only a hypothesis until the four
    /// correspondences it implies are turned into a transform, and that
    /// requires knowing which catalogue star pairs with which image star.
    pub order: [u8; 4],
}

impl QuadCode {
    /// The code of four stars given as unit vectors.
    ///
    /// Returns `None` for a degenerate quad: coincident stars, a non-finite
    /// position, a quad spanning more than a hemisphere, or one whose `C`/`D`
    /// fall outside the containment circle.
    pub fn from_stars(stars: &[Vec3; 4]) -> Option<Self> {
        Self::from_points(&project_about_centroid(stars)?)
    }

    /// The code of four points already on a common tangent plane.
    ///
    /// This is the image-side entry point, where the "tangent plane" is the
    /// sensor itself: pixel coordinates are a similarity transform away from
    /// true tangent-plane coordinates, and every step below is invariant under
    /// exactly that.
    pub fn from_points(points: &[Point; 4]) -> Option<Self> {
        let (ia, ib) = widest_pair(points)?;
        let (ic, id) = match (ia, ib) {
            (0, 1) => (2, 3),
            (0, 2) => (1, 3),
            (0, 3) => (1, 2),
            (1, 2) => (0, 3),
            (1, 3) => (0, 2),
            _ => (0, 1),
        };

        let a = points[ia];
        let b = points[ib];
        let c = to_ab_frame(a, b, points[ic])?;
        let d = to_ab_frame(a, b, points[id])?;

        if !inside_containment_circle(c) || !inside_containment_circle(d) {
            return None;
        }

        Some(canonicalise(c, d, [ia, ib, ic, id]))
    }

    /// Every code a measurement of this shape could plausibly have produced.
    ///
    /// The two tie-breaks are discontinuous. A shape whose `x_c + x_d` sits at
    /// 1, or whose `x_c` and `x_d` are equal, is on a knife edge: an arbitrarily
    /// small measurement error sends the labelling one way or the other, and
    /// the code jumps by a large, finite amount. Between a catalogue quad and
    /// the same quad seen through a camera there is always *some* difference --
    /// if nothing else, the two are projected about different tangent points --
    /// so a quad near a boundary will disagree with its own index entry.
    ///
    /// Rather than store every labelling of every quad, which would multiply
    /// the index by four, the query side asks for all the labellings its
    /// measurement is close enough to have come from. Away from the boundaries
    /// that is just the one code; near them it is two or four.
    ///
    /// `margin` should be about twice the tolerance the lookup will use, since
    /// the tie-break quantities are sums and differences of two components.
    pub fn probes(&self, margin: f64) -> Vec<Self> {
        let [xc, yc, xd, yd] = self.values.map(f64::from);
        let [a, b, c, d] = self.order;

        let mut probes = vec![*self];

        let near_ab_boundary = (xc + xd - 1.0).abs() <= margin;
        let near_cd_boundary = (xd - xc).abs() <= margin;

        // The other `A`/`B` labelling maps every point to `(1 - x, 1 - y)`.
        if near_ab_boundary {
            probes.push(swap_ab([xc, yc], [xd, yd], [a, b, c, d]));
        }

        // The other `C`/`D` labelling is a straight exchange.
        if near_cd_boundary {
            probes.push(Self {
                values: [xd as f32, yd as f32, xc as f32, yc as f32],
                order: [a, b, d, c],
            });
        }

        if near_ab_boundary && near_cd_boundary {
            probes.push(swap_ab([xd, yd], [xc, yc], [a, b, d, c]));
        }

        probes
    }

    /// This code as it would have been measured in a mirrored image.
    ///
    /// Reflecting the plane about the `AB` axis maps `(x, y)` to `(y, x)`; the
    /// result is re-canonicalised because the reflection can change which
    /// labelling wins the tie-breaks.
    pub fn mirrored(&self) -> Self {
        let [xc, yc, xd, yd] = self.values.map(f64::from);
        canonicalise([yc, xc], [yd, xd], self.order.map(usize::from))
    }
}

/// Relabels `A` and `B`, restoring the `C`/`D` tie-break afterwards.
///
/// Swapping `A` and `B` maps every point to `(1 - x, 1 - y)`, which reverses
/// the x ordering of `C` and `D`. Without putting them back in order the result
/// is not in canonical form, and so cannot be compared against the canonical
/// codes stored in the index.
fn swap_ab(c: Point, d: Point, order: [u8; 4]) -> QuadCode {
    let [a, b, first, second] = order;

    let flipped_c = [1.0 - c[0], 1.0 - c[1]];
    let flipped_d = [1.0 - d[0], 1.0 - d[1]];

    let ((c, ic), (d, id)) = if flipped_c[0] <= flipped_d[0] {
        ((flipped_c, first), (flipped_d, second))
    } else {
        ((flipped_d, second), (flipped_c, first))
    };

    QuadCode {
        values: [c[0] as f32, c[1] as f32, d[0] as f32, d[1] as f32],
        order: [b, a, ic, id],
    }
}

/// Applies the `C`/`D` and `A`/`B` tie-breaks and packs the result.
fn canonicalise(c: Point, d: Point, order: [usize; 4]) -> QuadCode {
    let [ia, ib, ic, id] = order;

    // `A`/`B`: swapping them maps every point to `(1 - x, 1 - y)`, so exactly
    // one of the two labellings has `x_c + x_d <= 1`. On the measure-zero tie
    // fall through to `y`, then to the individual components, so that the
    // choice stays deterministic rather than depending on rounding.
    let swap_ab = {
        let sum_x = c[0] + d[0];
        if sum_x != 1.0 {
            sum_x > 1.0
        } else {
            let sum_y = c[1] + d[1];
            if sum_y != 1.0 {
                sum_y > 1.0
            } else {
                c[0] > 0.5
            }
        }
    };

    let (c, d, ia, ib) = if swap_ab {
        ([1.0 - c[0], 1.0 - c[1]], [1.0 - d[0], 1.0 - d[1]], ib, ia)
    } else {
        (c, d, ia, ib)
    };

    // `C`/`D`: order by `x`, falling through to `y` on a tie.
    let swap_cd = (c[0], c[1]) > (d[0], d[1]);
    let (c, d, ic, id) = if swap_cd {
        (d, c, id, ic)
    } else {
        (c, d, ic, id)
    };

    QuadCode {
        values: [c[0] as f32, c[1] as f32, d[0] as f32, d[1] as f32],
        order: [ia as u8, ib as u8, ic as u8, id as u8],
    }
}

/// The indices of the most widely separated pair, or `None` if degenerate.
fn widest_pair(points: &[Point; 4]) -> Option<(usize, usize)> {
    let mut best = None;
    let mut best_d2 = 0.0;

    for i in 0..4 {
        for j in i + 1..4 {
            let dx = points[j][0] - points[i][0];
            let dy = points[j][1] - points[i][1];
            let d2 = dx * dx + dy * dy;
            if d2 > best_d2 {
                best_d2 = d2;
                best = Some((i, j));
            }
        }
    }

    if best_d2.is_finite() { best } else { None }
}

/// Maps a point into the frame where `a` is `(0, 0)` and `b` is `(1, 1)`.
///
/// This is the similarity `z -> (1 + i) * (z - a) / (b - a)` written out in
/// real arithmetic, which is where the invariance to translation, rotation and
/// scale actually comes from.
fn to_ab_frame(a: Point, b: Point, p: Point) -> Option<Point> {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let norm = dx * dx + dy * dy;
    if norm <= 0.0 || !norm.is_finite() {
        return None;
    }

    let px = p[0] - a[0];
    let py = p[1] - a[1];

    let along = (px * dx + py * dy) / norm;
    let across = (py * dx - px * dy) / norm;

    let point = [along - across, along + across];
    point.iter().all(|v| v.is_finite()).then_some(point)
}

fn inside_containment_circle(p: Point) -> bool {
    let dx = p[0] - 0.5;
    let dy = p[1] - 0.5;
    dx * dx + dy * dy <= CONTAINMENT_R2
}

/// Gnomonic projection of four stars about their own centroid.
///
/// Projecting about the quad's centroid rather than, say, the enclosing HEALPix
/// cell centre keeps every star close to the tangent point, where the
/// projection's departure from the image's own geometry is third order in the
/// separation and far below the matching tolerance.
///
/// The tangent basis is built from an arbitrary reference direction, so it
/// spins freely as the tangent point approaches a pole. That is harmless here
/// precisely because the code is rotation-invariant -- the basis cancels.
pub fn project_about_centroid(stars: &[Vec3; 4]) -> Option<[Point; 4]> {
    let mut centre = [0.0; 3];
    for star in stars {
        for (axis, value) in centre.iter_mut().zip(star) {
            *axis += value;
        }
    }
    let centre = normalise(centre)?;

    // Any direction not parallel to `centre` gives a usable basis; the z axis
    // is fine except at the poles, where the x axis takes over.
    let reference = if centre[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let east = normalise(cross(reference, centre))?;
    let north = cross(centre, east);

    let mut points = [[0.0; 2]; 4];
    for (point, star) in points.iter_mut().zip(stars) {
        let depth = dot(*star, centre);
        if depth <= 0.0 {
            return None; // on or behind the horizon of the tangent point
        }
        *point = [dot(*star, east) / depth, dot(*star, north) / depth];
        if !point.iter().all(|v| v.is_finite()) {
            return None;
        }
    }

    Some(points)
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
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
    use proptest::prelude::*;

    /// The code is `f32`, and a similarity transform is applied in `f64` before
    /// the narrowing, so agreement to ~1e-5 is all that can be asked for.
    const TOLERANCE: f32 = 1e-5;

    fn assert_codes_match(left: &QuadCode, right: &QuadCode, what: &str) {
        for (a, b) in left.values.iter().zip(&right.values) {
            assert!(
                (a - b).abs() < TOLERANCE,
                "{what}: {:?} != {:?}",
                left.values,
                right.values
            );
        }
    }

    /// A similarity transform: rotate by `angle`, scale by `scale`, translate.
    fn transform(points: &[Point; 4], angle: f64, scale: f64, dx: f64, dy: f64) -> [Point; 4] {
        let (sin, cos) = angle.sin_cos();
        points.map(|[x, y]| {
            [
                scale * (x * cos - y * sin) + dx,
                scale * (x * sin + y * cos) + dy,
            ]
        })
    }

    fn quad() -> impl Strategy<Value = [Point; 4]> {
        prop::array::uniform4((-1.0f64..1.0, -1.0f64..1.0).prop_map(|(x, y)| [x, y]))
    }

    proptest! {
        /// The property the whole scheme rests on: an image of the same four
        /// stars, taken at any rotation, any scale, anywhere on the sensor,
        /// must produce the same code.
        #[test]
        fn code_is_invariant_under_rotation_scale_and_translation(
            points in quad(),
            angle in 0.0f64..core::f64::consts::TAU,
            scale in 0.05f64..20.0,
            dx in -50.0f64..50.0,
            dy in -50.0f64..50.0,
        ) {
            let Some(original) = QuadCode::from_points(&points) else { return Ok(()) };
            let moved = transform(&points, angle, scale, dx, dy);
            let Some(transformed) = QuadCode::from_points(&moved) else {
                panic!("a similarity transform turned a valid quad into an invalid one");
            };

            assert_codes_match(&original, &transformed, "similarity");
        }

        /// The order the four stars arrive in is an accident of detection, and
        /// must not reach the code.
        #[test]
        fn code_is_invariant_under_relabelling(
            points in quad(),
            permutation in prop::sample::subsequence(vec![0usize, 1, 2, 3], 4),
        ) {
            let Some(original) = QuadCode::from_points(&points) else { return Ok(()) };
            let shuffled: [Point; 4] = core::array::from_fn(|i| points[permutation[i]]);
            let Some(relabelled) = QuadCode::from_points(&shuffled) else {
                panic!("relabelling turned a valid quad into an invalid one");
            };

            assert_codes_match(&original, &relabelled, "relabelling");
        }

        /// A mirrored image yields the mirrored code, which is what lets the
        /// index store a single handedness.
        #[test]
        fn mirroring_the_points_matches_mirroring_the_code(points in quad()) {
            let Some(original) = QuadCode::from_points(&points) else { return Ok(()) };
            let flipped = points.map(|[x, y]| [x, -y]);
            let Some(from_flipped) = QuadCode::from_points(&flipped) else {
                panic!("mirroring turned a valid quad into an invalid one");
            };

            assert_codes_match(&original.mirrored(), &from_flipped, "mirror");
        }

        /// Mirroring is an involution, so applying it twice is the identity.
        #[test]
        fn mirroring_twice_is_the_identity(points in quad()) {
            let Some(original) = QuadCode::from_points(&points) else { return Ok(()) };
            assert_codes_match(&original.mirrored().mirrored(), &original, "double mirror");
        }

        /// Every component must land in the box the lookup grid is sized for.
        #[test]
        fn code_components_stay_within_the_declared_range(points in quad()) {
            let Some(code) = QuadCode::from_points(&points) else { return Ok(()) };
            for value in code.values {
                let value = f64::from(value);
                prop_assert!(
                    (CODE_MIN - 1e-6..=CODE_MAX + 1e-6).contains(&value),
                    "component {value} outside [{CODE_MIN}, {CODE_MAX}]"
                );
            }
        }

        /// The tie-breaks must actually hold on every accepted quad.
        #[test]
        fn canonical_form_holds(points in quad()) {
            let Some(code) = QuadCode::from_points(&points) else { return Ok(()) };
            let [xc, yc, xd, _] = code.values.map(f64::from);
            prop_assert!(xc <= xd + 1e-6, "x_c > x_d");
            prop_assert!(xc + xd <= 1.0 + 1e-6, "x_c + x_d > 1");
            let _ = yc;
        }

        /// Positions on the sky must behave exactly as positions on a sensor:
        /// the same shape, wherever it sits, yields the same code. Declination
        /// is drawn over the full range so the poles are covered.
        #[test]
        fn sky_positions_give_rotation_invariant_codes(
            lon in 0.0f64..core::f64::consts::TAU,
            lat in -1.5f64..1.5,
            roll in 0.0f64..core::f64::consts::TAU,
            points in quad(),
        ) {
            let scaled = points.map(|[x, y]| [x * 0.01, y * 0.01]);
            let Some(reference) = QuadCode::from_points(&scaled) else { return Ok(()) };

            // Whether `C` and `D` fall inside the containment circle is a
            // yes-or-no test, and projecting the quad onto the sky moves them by
            // a little -- third order in their separation. A quad sitting on
            // that boundary can therefore be inside on the plane and outside on
            // the sky, and neither answer is wrong. Only quads comfortably
            // inside are required to survive the trip; a borderline one being
            // dropped costs nothing, since it is one quad among millions.
            let margin = |x: f64, y: f64| CONTAINMENT_R2 - ((x - 0.5).powi(2) + (y - 0.5).powi(2));
            let [xc, yc, xd, yd] = reference.values.map(f64::from);
            prop_assume!(margin(xc, yc) > 1e-3 && margin(xd, yd) > 1e-3);

            // The two tie-breaks are knife edges of the same kind: which star
            // is `C` and which is `D` (`x_c <= x_d`), and whether `A` and `B`
            // are the way round they were given (`x_c + x_d <= 1`). A quad
            // sitting on either can come back from the sky with the opposite
            // labelling over a difference of a few parts in a million, and
            // neither answer is wrong -- which is exactly why a lookup probes
            // both, see [`QuadCode::probes`] and the test beneath it. Only
            // quads clear of the edges are required to be invariant.
            prop_assume!(xd - xc > 1e-3);
            prop_assume!(1.0 - (xc + xd) > 1e-3);

            // Place the quad on the sky at (lon, lat), rotated by `roll`.
            let (sin_lon, cos_lon) = lon.sin_cos();
            let (sin_lat, cos_lat) = lat.sin_cos();
            let centre = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];
            let east = normalise(cross([0.0, 0.0, 1.0], centre))
                .unwrap_or([0.0, 1.0, 0.0]);
            let north = cross(centre, east);

            let (sin_roll, cos_roll) = roll.sin_cos();
            let stars: [Vec3; 4] = scaled.map(|[x, y]| {
                let (x, y) = (x * cos_roll - y * sin_roll, x * sin_roll + y * cos_roll);
                normalise([
                    centre[0] + x * east[0] + y * north[0],
                    centre[1] + x * east[1] + y * north[1],
                    centre[2] + x * east[2] + y * north[2],
                ])
                .unwrap()
            });

            let Some(on_sky) = QuadCode::from_stars(&stars) else {
                panic!("a quad valid on the plane was rejected on the sky");
            };

            // The gnomonic round trip is not an exact similarity, so this is
            // looser than the pure-plane tests -- but still far tighter than
            // the tolerance a match is tested at.
            for (a, b) in reference.values.iter().zip(&on_sky.values) {
                prop_assert!(
                    (a - b).abs() < 2e-3,
                    "sky code {:?} differs from plane code {:?}",
                    on_sky.values,
                    reference.values
                );
            }
        }
    }

    #[test]
    fn coincident_stars_are_rejected() {
        let point = [1.0, 2.0];
        assert!(QuadCode::from_points(&[point; 4]).is_none());
    }

    #[test]
    fn non_finite_positions_are_rejected() {
        let points = [[0.0, 0.0], [1.0, 0.0], [f64::NAN, 0.5], [0.5, 0.5]];
        assert!(QuadCode::from_points(&points).is_none());
    }

    #[test]
    fn stars_spanning_more_than_a_hemisphere_are_rejected() {
        let stars = [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
        ];
        assert!(QuadCode::from_stars(&stars).is_none());
    }

    /// A quad whose `C`/`D` fall outside the containment circle is not indexable,
    /// even though `A`/`B` are still the widest pair.
    #[test]
    fn quads_outside_the_containment_circle_are_rejected() {
        // C sits far off the AB axis, outside the circle on AB as diameter.
        let points = [[0.0, 0.0], [1.0, 0.0], [0.5, 0.9], [0.5, 0.1]];
        assert!(QuadCode::from_points(&points).is_none());
    }

    /// Away from the boundaries a code needs no alternatives.
    #[test]
    fn an_unambiguous_code_probes_only_itself() {
        // x_c + x_d far from 1 and x_c far from x_d.
        let points = [[0.0, 0.0], [1.0, 1.0], [0.15, 0.3], [0.35, 0.25]];
        let code = QuadCode::from_points(&points).expect("valid quad");
        assert!((f64::from(code.values[0]) + f64::from(code.values[2]) - 1.0).abs() > 0.05);
        assert_eq!(code.probes(0.01).len(), 1);
    }

    /// A quad on the `A`/`B` knife edge must offer the other labelling, and
    /// that labelling must be what the flipped measurement actually produces.
    #[test]
    fn a_code_on_the_ab_boundary_probes_both_labellings() {
        // Constructed so that x_c + x_d lands essentially on 1.
        let points = [[0.0, 0.0], [1.0, 1.0], [0.3, 0.55], [0.7, 0.45]];
        let code = QuadCode::from_points(&points).expect("valid quad");
        let sum = f64::from(code.values[0]) + f64::from(code.values[2]);
        assert!(
            (sum - 1.0).abs() < 0.01,
            "test quad is not on the boundary: {sum}"
        );

        let probes = code.probes(0.05);
        assert!(
            probes.len() >= 2,
            "boundary quad offered only {} probe(s)",
            probes.len()
        );

        // Swapping which star is A and which is B must yield a code the probe
        // set already contains.
        let swapped = [points[1], points[0], points[2], points[3]];
        let from_swapped = QuadCode::from_points(&swapped).expect("valid quad");
        assert!(
            probes.iter().any(|probe| probe
                .values
                .iter()
                .zip(&from_swapped.values)
                .all(|(a, b)| (a - b).abs() < 1e-5)),
            "the other labelling {:?} is not among the probes {:?}",
            from_swapped.values,
            probes.iter().map(|p| p.values).collect::<Vec<_>>()
        );
    }

    /// Every probe must be in canonical form to within the margin it was
    /// generated for -- any further out and it cannot match a stored code.
    ///
    /// The `C`/`D` alternative is the interesting one: it exchanges the pair,
    /// so it satisfies `x_c <= x_d` only because it is generated solely when
    /// those two are within the margin of each other.
    #[test]
    fn probes_are_canonical_to_within_the_margin() {
        let cases = [
            [[0.0, 0.0], [1.0, 1.0], [0.3, 0.55], [0.7, 0.45]],
            [[0.0, 0.0], [1.0, 1.0], [0.5, 0.4], [0.52, 0.6]],
            [[0.0, 0.0], [1.0, 1.0], [0.15, 0.3], [0.35, 0.25]],
        ];
        let margin = 0.05;

        for points in cases {
            let code = QuadCode::from_points(&points).expect("valid quad");
            for probe in code.probes(margin) {
                let [xc, _, xd, _] = probe.values.map(f64::from);
                assert!(
                    xc <= xd + margin + 1e-6,
                    "probe {:?} breaks x_c <= x_d by more than the margin",
                    probe.values
                );
            }
        }
    }

    /// Probing must never invent a labelling of different stars.
    #[test]
    fn probes_only_relabel_the_same_four_stars() {
        let points = [[0.0, 0.0], [1.0, 1.0], [0.3, 0.55], [0.7, 0.45]];
        let code = QuadCode::from_points(&points).expect("valid quad");
        for probe in code.probes(0.5) {
            let mut order = probe.order;
            order.sort_unstable();
            assert_eq!(order, [0, 1, 2, 3]);
        }
    }

    /// The star ordering must name the widest pair as `A` and `B`.
    #[test]
    fn order_identifies_the_widest_pair() {
        let points = [[0.5, 0.35], [0.0, 0.0], [0.5, 0.65], [1.0, 1.0]];
        let code = QuadCode::from_points(&points).expect("valid quad");
        let [a, b, _, _] = code.order;
        assert_eq!(
            [a.min(b), a.max(b)],
            [1, 3],
            "A and B should be the far pair"
        );
    }
}
