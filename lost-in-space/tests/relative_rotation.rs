//! Matching two frames of the same field that are not already aligned.
//!
//! Frames from one session differ by a small dither. Frames either side of a
//! meridian flip differ by a hundred and eighty degrees, and frames from
//! different nights or different optics differ by an arbitrary rotation and
//! scale. A relative solve is only useful if it handles those.

use lost_in_space::primitives::Centroid;
use lost_in_space::primitives::PixelPosition;
use lost_in_space::quad::{generate_quads_from_detected_stars, plate_solve_relative};
use lost_in_space::star::DetectedStars;
use rand::{Rng, SeedableRng, rngs::StdRng};

const WIDTH: u32 = 3000;
const HEIGHT: u32 = 2000;

fn star_field(count: usize, seed: u64) -> Vec<Centroid> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|_| Centroid {
            position: PixelPosition {
                x: rng.random_range(0.0..f64::from(WIDTH)),
                y: rng.random_range(0.0..f64::from(HEIGHT)),
            },
            flux: rng.random_range(1.0..10_000.0),
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.1,
        })
        .collect()
}

/// Rotates about the frame centre, scales, and shifts.
fn transformed(stars: &[Centroid], angle: f64, scale: f64, shift: (f64, f64)) -> Vec<Centroid> {
    let (cx, cy) = (f64::from(WIDTH) / 2.0, f64::from(HEIGHT) / 2.0);
    let (sin, cos) = angle.sin_cos();

    stars
        .iter()
        .map(|star| {
            let (dx, dy) = (star.position.x - cx, star.position.y - cy);
            Centroid {
                position: PixelPosition {
                    x: scale * (dx * cos - dy * sin) + cx + shift.0,
                    y: scale * (dx * sin + dy * cos) + cy + shift.1,
                },
                ..star.clone()
            }
        })
        .collect()
}

fn plate(centroids: Vec<Centroid>) -> lost_in_space::quad::UnresolvedPlate {
    generate_quads_from_detected_stars(DetectedStars {
        centroids,
        average_fwhm: 3.0,
        image_width: WIDTH,
        image_height: HEIGHT,
    })
    .expect("quads build")
}

/// Solves `moved` against `reference` and reports the recovered geometry.
fn solve(reference: Vec<Centroid>, moved: Vec<Centroid>) -> Option<(f64, f64, f64, f64)> {
    let plates = [plate(reference), plate(moved)];
    let solved = plate_solve_relative(&plates, None);
    solved[1].as_ref().map(|relative| {
        let transform = &relative.transform;
        (
            transform.scale,
            transform.sin_t.atan2(transform.cos_t),
            transform.translate_x,
            transform.translate_y,
        )
    })
}

#[test]
fn matches_frames_a_dither_apart() {
    let reference = star_field(300, 1);
    let moved = transformed(&reference, 0.0, 1.0, (7.0, -3.0));

    let (scale, angle, _, _) = solve(reference, moved).expect("a dither should solve");
    assert!((scale - 1.0).abs() < 0.01, "scale {scale}");
    assert!(angle.abs() < 0.01, "angle {angle}");
}

/// A meridian flip turns the field upside down. Frames either side of one are
/// of the same sky and should still match.
#[test]
fn matches_frames_across_a_meridian_flip() {
    let reference = star_field(300, 2);
    let moved = transformed(&reference, std::f64::consts::PI, 1.0, (0.0, 0.0));

    let (scale, angle, _, _) = solve(reference, moved).expect("a meridian flip should solve");
    assert!((scale - 1.0).abs() < 0.01, "scale {scale}");
    assert!(
        (angle.abs() - std::f64::consts::PI).abs() < 0.01,
        "angle {angle} is not half a turn"
    );
}

/// An arbitrary rotation, as between nights or after re-seating a camera.
#[test]
fn matches_frames_at_an_arbitrary_rotation() {
    let reference = star_field(300, 3);
    let moved = transformed(&reference, 0.7, 1.0, (25.0, -40.0));

    let (scale, angle, _, _) = solve(reference, moved).expect("a rotated frame should solve");
    assert!((scale - 1.0).abs() < 0.01, "scale {scale}");
    assert!((angle - 0.7).abs() < 0.01, "angle {angle} should be 0.7");
}

/// Different optics: rotated and at a different image scale.
#[test]
fn matches_frames_at_a_different_scale() {
    let reference = star_field(300, 4);
    let moved = transformed(&reference, 0.3, 1.15, (10.0, 10.0));

    let (scale, angle, _, _) = solve(reference, moved).expect("a rescaled frame should solve");
    assert!((scale - 1.15).abs() < 0.02, "scale {scale} should be 1.15");
    assert!((angle - 0.3).abs() < 0.01, "angle {angle} should be 0.3");
}

/// Two unrelated fields must not produce a transform.
#[test]
fn refuses_unrelated_fields() {
    let reference = star_field(300, 5);
    let unrelated = star_field(300, 6);

    if let Some((scale, angle, x, y)) = solve(reference, unrelated) {
        panic!("claimed to match unrelated fields: scale {scale}, angle {angle}, shift ({x}, {y})");
    }
}
