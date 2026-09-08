//! The round trip the whole index exists to serve.
//!
//! A camera sees stars as pixels. The index stores quads built from sky
//! positions. This test closes the loop: it takes quads *out* of a built index,
//! projects their stars through a simulated camera -- arbitrary pointing, roll,
//! focal length, and optionally a mirrored optical train -- and then asks the
//! index to find them again from the pixel coordinates alone.
//!
//! If catalogue-side and image-side geometry ever disagree, this fails. Nothing
//! else in the suite catches that, because every other test computes both sides
//! the same way.

use lost_in_space::index::{
    IndexOptions, LayerOptions, QuadCode, RawStar, SkyIndex, StarTableOptions, build_index,
};
use rand::{Rng, SeedableRng, rngs::StdRng};

const TABLE_ORDER: u8 = 6;
const DEPTH: u8 = 3;
const IMAGE_SIZE: f64 = 2048.0;

/// Matching tolerance in code units.
///
/// The catalogue projects each quad about its own centroid; a camera projects
/// the whole field about the field centre. The two differ by the gnomonic
/// projection's own curvature over the angle between them, which is third
/// order -- small, but not zero, and this is what it costs.
const TOLERANCE: f64 = 0.004;

fn uniform_sky(count: usize, seed: u64) -> Vec<RawStar> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|index| RawStar {
            id: index as u64,
            ra_deg: rng.random_range(0.0..360.0),
            dec_deg: rng.random_range(-1.0f64..1.0).asin().to_degrees(),
            mag: rng.random_range(2.0..16.0),
            pm_ra_cos_dec: 0.0,
            pm_dec: 0.0,
            bp_mag: None,
            rp_mag: None,
        })
        .collect()
}

/// A simulated camera: where it points, how it is rolled, and its plate scale.
struct Camera {
    centre: [f64; 3],
    east: [f64; 3],
    north: [f64; 3],
    roll: f64,
    pixels_per_radian: f64,
    mirrored: bool,
}

impl Camera {
    fn new(ra: f64, dec: f64, roll: f64, field_of_view: f64, mirrored: bool) -> Self {
        let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
        let east = normalise(cross([0.0, 0.0, 1.0], centre)).unwrap_or([0.0, 1.0, 0.0]);
        let north = cross(centre, east);
        Self {
            centre,
            east,
            north,
            roll,
            pixels_per_radian: IMAGE_SIZE / field_of_view,
            mirrored,
        }
    }

    /// Projects a star onto the sensor, or `None` if it is not in front of it.
    fn project(&self, star: [f64; 3]) -> Option<[f64; 2]> {
        let depth = dot(star, self.centre);
        if depth <= 0.0 {
            return None;
        }

        let x = dot(star, self.east) / depth;
        let y = dot(star, self.north) / depth;

        let (sin, cos) = self.roll.sin_cos();
        let (x, y) = (x * cos - y * sin, x * sin + y * cos);
        let y = if self.mirrored { -y } else { y };

        Some([
            x * self.pixels_per_radian + IMAGE_SIZE / 2.0,
            y * self.pixels_per_radian + IMAGE_SIZE / 2.0,
        ])
    }

    fn sees(&self, star: [f64; 3]) -> bool {
        self.project(star)
            .is_some_and(|[x, y]| (0.0..IMAGE_SIZE).contains(&x) && (0.0..IMAGE_SIZE).contains(&y))
    }
}

fn build(seed: u64) -> (tempfile::TempDir, SkyIndex) {
    let directory = tempfile::tempdir().unwrap();
    let options = IndexOptions {
        star_table: StarTableOptions {
            order: TABLE_ORDER,
            ..Default::default()
        },
        layer: LayerOptions::default(),
        depths: Some(vec![DEPTH]),
        ..Default::default()
    };
    build_index(uniform_sky(400_000, seed), directory.path(), &options).unwrap();
    let index = SkyIndex::open(directory.path()).unwrap();
    (directory, index)
}

/// Runs the round trip over many random pointings and returns
/// `(quads tried, quads recovered, worst code discrepancy)`.
fn round_trip(mirrored: bool, seed: u64) -> (usize, usize, f64) {
    let (_dir, index) = build(seed);
    let layer = index
        .layers()
        .iter()
        .find(|layer| layer.depth() == DEPTH)
        .expect("layer was built");

    let table = index.stars();
    let stars = table.stars();
    let mut rng = StdRng::seed_from_u64(seed ^ 0xabcd);

    let field_of_view = 9.0f64.to_radians();
    let mut tried = 0;
    let mut found = 0;
    let mut worst = 0.0f64;

    // A depth-3 quad spans 3.7 to 7.3 degrees, so many of the ones near a
    // 9-degree field's centre still straddle its edge. Enough pointings are
    // needed for the survivors to add up to a meaningful sample.
    for _ in 0..80 {
        let ra: f64 = rng.random_range(0.0..std::f64::consts::TAU);
        let dec: f64 = rng.random_range(-1.0f64..1.0).asin();
        let roll: f64 = rng.random_range(0.0..std::f64::consts::TAU);
        let camera = Camera::new(ra, dec, roll, field_of_view, mirrored);

        for (quad_index, rows) in layer.stars().iter().enumerate() {
            let positions = rows.map(|row| stars[row as usize].xyz());
            if !positions.iter().all(|star| camera.sees(*star)) {
                continue;
            }

            let pixels: Vec<[f64; 2]> = positions
                .iter()
                .map(|star| camera.project(*star).unwrap())
                .collect();
            let pixels: [[f64; 2]; 4] = pixels.try_into().unwrap();

            let Some(seen) = QuadCode::from_points(&pixels) else {
                continue;
            };

            // A mirrored optical train produces the mirrored code; the solver
            // probes both, so this test probes the one that should match.
            let probe = if mirrored { seen.mirrored() } else { seen };

            tried += 1;

            // A quad near a tie-break boundary is found through one of its
            // alternative labellings, so the discrepancy has to be measured
            // against whichever probe actually matched -- not against the
            // canonical one, which is exactly what it disagrees with.
            let mut best = f64::MAX;
            for variant in probe.probes(2.0 * TOLERANCE) {
                for candidate in layer.candidates(&variant.values, TOLERANCE) {
                    if candidate.stars == *rows {
                        let error = candidate
                            .code
                            .iter()
                            .zip(&variant.values)
                            .map(|(a, b)| f64::from((a - b).abs()))
                            .fold(0.0, f64::max);
                        best = best.min(error);
                    }
                }
            }

            if best < f64::MAX {
                found += 1;
                worst = worst.max(best);
            } else {
                eprintln!(
                    "MISS quad {quad_index}: stored {:?} probe {:?}",
                    layer.codes()[quad_index],
                    probe.values
                );
            }
        }
    }

    (tried, found, worst)
}

/// Every quad the camera can see must be recoverable from its pixels alone.
#[test]
fn quads_are_recovered_from_simulated_images() {
    let (tried, found, worst) = round_trip(false, 1);

    assert!(
        tried > 400,
        "only {tried} quads were visible; test is too weak"
    );
    assert_eq!(
        found,
        tried,
        "{} of {tried} visible quads were not recovered",
        tried - found
    );
    assert!(
        worst < TOLERANCE,
        "worst code discrepancy {worst} reaches the tolerance"
    );
}

/// The same, through a mirrored optical train.
#[test]
fn mirrored_images_are_recovered_too() {
    let (tried, found, worst) = round_trip(true, 2);

    assert!(
        tried > 400,
        "only {tried} quads were visible; test is too weak"
    );
    assert_eq!(
        found,
        tried,
        "{} of {tried} mirrored quads were not recovered",
        tried - found
    );
    assert!(worst < TOLERANCE, "worst code discrepancy {worst}");
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalise(v: [f64; 3]) -> Option<[f64; 3]> {
    let length = dot(v, v).sqrt();
    (length > 0.0).then(|| [v[0] / length, v[1] / length, v[2] / length])
}
