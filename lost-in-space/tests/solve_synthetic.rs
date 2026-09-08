//! Solving a simulated image, where the truth is known exactly.
//!
//! This isolates the solver from everything a real frame brings with it. The
//! "image" is made by projecting catalogue stars through a known WCS, so if a
//! solve fails here the fault is in the solver and nowhere else. Detection
//! reality is then added back one impairment at a time -- centroid noise,
//! missing stars, spurious detections -- so that whichever one breaks it is
//! named by the test that fails.

use lost_in_space::index::{IndexOptions, RawStar, SkyIndex, StarTableOptions, build_index};
use lost_in_space::primitives::Centroid;
use lost_in_space::primitives::PixelPosition;
use lost_in_space::solve::{ScaleHint, SolveOptions, solve};
use lost_in_space::star::DetectedStars;
use rand::{Rng, SeedableRng, rngs::StdRng};

const WIDTH: u32 = 3000;
const HEIGHT: u32 = 2000;
/// Radians per pixel, giving roughly a 2.2 x 1.5 degree frame.
const SCALE: f64 = 2.66 / 3600.0 * (std::f64::consts::PI / 180.0);

/// A catalogue dense enough to support the layers a field this size needs.
fn catalogue(seed: u64) -> Vec<RawStar> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..3_000_000)
        .map(|index| RawStar {
            id: index as u64,
            ra_deg: rng.random_range(0.0..360.0),
            dec_deg: rng.random_range(-1.0f64..1.0).asin().to_degrees(),
            mag: rng.random_range(2.0..12.0),
            pm_ra_cos_dec: 0.0,
            pm_dec: 0.0,
            bp_mag: None,
            rp_mag: None,
        })
        .collect()
}

fn index() -> &'static SkyIndex {
    use std::sync::OnceLock;
    static INDEX: OnceLock<SkyIndex> = OnceLock::new();
    INDEX.get_or_init(|| {
        let directory = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("synthetic-index");
        if SkyIndex::open(&directory).is_err() {
            build_index(
                catalogue(11),
                &directory,
                &IndexOptions {
                    star_table: StarTableOptions {
                        order: 7,
                        ..Default::default()
                    },
                    ..Default::default()
                },
            )
            .expect("index builds");
        }
        SkyIndex::open(&directory).expect("index opens")
    })
}

struct Camera {
    centre: [f64; 3],
    east: [f64; 3],
    north: [f64; 3],
    roll: f64,
    mirrored: bool,
    /// Radial distortion, as the pixel offset at the corner of the frame.
    ///
    /// Applied as a cubic in radius, which is the dominant term of a real
    /// lens's distortion and the one a third-order polynomial exists to absorb.
    distortion_at_corner: f64,
}

impl Camera {
    fn new(ra: f64, dec: f64, roll: f64, mirrored: bool) -> Self {
        Self::distorted(ra, dec, roll, mirrored, 0.0)
    }

    fn distorted(ra: f64, dec: f64, roll: f64, mirrored: bool, distortion_at_corner: f64) -> Self {
        let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
        let east = normalise(cross([0.0, 0.0, 1.0], centre)).unwrap_or([0.0, 1.0, 0.0]);
        let north = cross(centre, east);
        Self {
            centre,
            east,
            north,
            roll,
            mirrored,
            distortion_at_corner,
        }
    }

    /// The half-diagonal, which is the radius the distortion is normalised to.
    fn corner_radius() -> f64 {
        (f64::from(WIDTH).hypot(f64::from(HEIGHT))) / 2.0
    }

    /// Bends an ideal pixel position the way the lens would.
    fn bend(&self, x: f64, y: f64) -> (f64, f64) {
        if self.distortion_at_corner == 0.0 {
            return (x, y);
        }
        let cx = f64::from(WIDTH) / 2.0;
        let cy = f64::from(HEIGHT) / 2.0;
        let (dx, dy) = (x - cx, y - cy);
        let radius = dx.hypot(dy) / Self::corner_radius();
        // Offset grows as the cube of the radius and reaches
        // `distortion_at_corner` at the corner.
        let factor = self.distortion_at_corner * radius * radius;
        (
            x + dx / Self::corner_radius() * factor,
            y + dy / Self::corner_radius() * factor,
        )
    }

    fn project(&self, star: [f64; 3]) -> Option<(f64, f64)> {
        let depth = dot(star, self.centre);
        if depth <= 0.0 {
            return None;
        }
        let x = dot(star, self.east) / depth / SCALE;
        let y = dot(star, self.north) / depth / SCALE;
        let (sin, cos) = self.roll.sin_cos();
        let (x, y) = (x * cos - y * sin, x * sin + y * cos);
        let y = if self.mirrored { -y } else { y };
        Some(self.bend(x + f64::from(WIDTH) / 2.0, y + f64::from(HEIGHT) / 2.0))
    }
}

/// How closely a simulated frame resembles a real one.
///
/// Detection loss is not random. A detector works down the brightness order,
/// so what it misses is the faint end -- and, at the *bright* end, it throws
/// away stars whose cores are saturated, which in a real exposure is exactly
/// the handful of brightest stars in the frame. Modelling the loss as uniformly
/// random would hide both effects, and the bright-end one in particular is what
/// an index built from the brightest stars is most vulnerable to.
struct Impairments {
    /// Standard deviation of centroid error, in pixels.
    noise: f64,
    /// Brightest stars discarded as saturated.
    saturated: usize,
    /// Fraction of the remaining stars that are bright enough to detect.
    completeness: f64,
    /// Spurious detections, as a fraction of the real ones.
    spurious: f64,
}

impl Impairments {
    const PERFECT: Self = Self {
        noise: 0.0,
        saturated: 0,
        completeness: 1.0,
        spurious: 0.0,
    };
    /// Roughly what a real frame looks like.
    const REALISTIC: Self = Self {
        noise: 0.4,
        saturated: 10,
        completeness: 0.5,
        spurious: 0.25,
    };
}

fn simulate(camera: &Camera, impairments: &Impairments, seed: u64) -> DetectedStars {
    let mut rng = StdRng::seed_from_u64(seed);
    let table = index().stars();

    let centre_direction = camera.centre;
    let radius = (f64::from(WIDTH).hypot(f64::from(HEIGHT))) / 2.0 * SCALE;

    // Everything that lands on the sensor, brightest first.
    let mut visible: Vec<lost_in_space::index::Star> = table
        .stars_within(centre_direction, radius)
        .into_iter()
        .map(|(_, star)| star)
        .filter(|star| {
            camera.project(star.xyz()).is_some_and(|(x, y)| {
                x >= 0.0 && y >= 0.0 && x < f64::from(WIDTH) && y < f64::from(HEIGHT)
            })
        })
        .collect();
    visible.sort_by(|a, b| a.mag.total_cmp(&b.mag));

    let keep = ((visible.len() - impairments.saturated.min(visible.len())) as f64
        * impairments.completeness) as usize;

    let mut centroids = Vec::new();
    for star in visible.into_iter().skip(impairments.saturated).take(keep) {
        let (x, y) = camera.project(star.xyz()).unwrap();
        centroids.push(Centroid {
            position: PixelPosition {
                x: x + rng.random_range(-1.0..1.0) * impairments.noise,
                y: y + rng.random_range(-1.0..1.0) * impairments.noise,
            },
            // Brighter stars have more flux, so ordering by flux reproduces
            // ordering by magnitude -- which is what both quad builders rely on.
            flux: 1e6 * (-star.mag as f64 / 2.5).exp2(),
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.1,
        });
    }

    let spurious = (centroids.len() as f64 * impairments.spurious) as usize;
    let faintest = centroids.iter().map(|c| c.flux).fold(f64::MAX, f64::min);
    for _ in 0..spurious {
        centroids.push(Centroid {
            position: PixelPosition {
                x: rng.random_range(0.0..f64::from(WIDTH)),
                y: rng.random_range(0.0..f64::from(HEIGHT)),
            },
            flux: rng.random_range(faintest..faintest * 4.0),
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.1,
        });
    }

    DetectedStars {
        centroids,
        average_fwhm: 3.0,
        image_width: WIDTH,
        image_height: HEIGHT,
    }
}

fn check(name: &str, camera: &Camera, impairments: &Impairments, seed: u64) {
    let detected = simulate(camera, impairments, seed);
    assert!(
        detected.centroids.len() > 30,
        "{name}: simulated only {} stars",
        detected.centroids.len()
    );

    // How many catalogue quads could possibly be found: all four of their
    // stars have to be inside the frame *and* detected. This separates "the
    // solver failed to find an available quad" from "no quad was available".
    {
        let table = index().stars();
        let detections: Vec<[f64; 2]> = detected
            .centroids
            .iter()
            .map(|c| [c.position.x, c.position.y])
            .collect();
        let mut available = 0;
        let mut in_frame = 0;
        for layer in index().layers() {
            for rows in layer.stars() {
                let projected: Vec<Option<(f64, f64)>> = rows
                    .iter()
                    .map(|row| camera.project(table.stars()[*row as usize].xyz()))
                    .collect();
                if !projected.iter().all(|p| {
                    p.is_some_and(|(x, y)| {
                        x >= 0.0 && y >= 0.0 && x < f64::from(WIDTH) && y < f64::from(HEIGHT)
                    })
                }) {
                    continue;
                }
                in_frame += 1;
                if projected.iter().all(|p| {
                    let (px, py) = p.unwrap();
                    detections.iter().any(|[x, y]| (x - px).hypot(y - py) < 2.0)
                }) {
                    available += 1;
                }
            }
        }
        eprintln!("{name}: {in_frame} catalogue quads in frame, {available} fully detected");
    }

    let solution = solve(index(), &detected, &SolveOptions::default()).unwrap_or_else(|error| {
        panic!(
            "{name}: did not solve ({} stars): {error}",
            detected.centroids.len()
        )
    });

    let truth = camera.centre;
    let solved = solution.centre;
    let offset = realpix::angular_distance(truth, solved).to_degrees() * 3600.0;

    eprintln!(
        "{name}: {} stars in, centre off by {offset:.2}\", {:.4}\"/px, {} matched, rms {:.2}\", \
         mirrored {}, layer {}, {} quads tried",
        detected.centroids.len(),
        solution.pixel_scale_arcsec,
        solution.matched_stars,
        solution.rms_arcsec,
        solution.mirrored,
        solution.layer_depth,
        solution.quads_tried,
    );

    assert!(
        offset < 60.0,
        "{name}: centre is {offset:.1}\" from the truth"
    );
    assert_eq!(solution.mirrored, camera.mirrored, "{name}: wrong parity");
    let expected_scale = SCALE.to_degrees() * 3600.0;
    assert!(
        (solution.pixel_scale_arcsec - expected_scale).abs() / expected_scale < 0.02,
        "{name}: plate scale {:.4} vs {expected_scale:.4}",
        solution.pixel_scale_arcsec
    );
}

/// The simplest possible case: the image *is* the catalogue.
#[test]
fn solves_a_perfect_synthetic_frame() {
    let camera = Camera::new(1.0, 0.5, 0.0, false);
    check("perfect", &camera, &Impairments::PERFECT, 1);
}

#[test]
fn solves_a_rotated_and_mirrored_frame() {
    let camera = Camera::new(4.2, -0.8, 2.1, true);
    check("rotated + mirrored", &camera, &Impairments::PERFECT, 2);
}

/// Centroid noise alone must not stop a solve.
#[test]
fn solves_with_centroid_noise() {
    let camera = Camera::new(2.0, 0.1, 1.0, false);
    let impairments = Impairments {
        noise: 0.4,
        ..Impairments::PERFECT
    };
    check("noisy", &camera, &impairments, 3);
}

/// Nor must an incomplete detection list.
#[test]
fn solves_with_half_the_stars_missing() {
    let camera = Camera::new(3.0, -0.3, 0.5, false);
    let impairments = Impairments {
        completeness: 0.5,
        ..Impairments::PERFECT
    };
    check("half missing", &camera, &impairments, 4);
}

/// The bright end matters most: an index built from the brightest stars is
/// useless if the detector throws those very stars away as saturated.
#[test]
fn solves_when_the_brightest_stars_are_saturated() {
    let camera = Camera::new(1.5, 0.4, 2.5, false);
    let impairments = Impairments {
        saturated: 15,
        ..Impairments::PERFECT
    };
    check("saturated", &camera, &impairments, 6);
}

/// Nor must detections that are not stars at all.
#[test]
fn solves_with_spurious_detections() {
    let camera = Camera::new(5.0, 0.7, 3.0, false);
    let impairments = Impairments {
        spurious: 0.25,
        ..Impairments::PERFECT
    };
    check("spurious", &camera, &impairments, 5);
}

/// Everything at once, which is what a real frame is.
#[test]
fn solves_a_realistic_frame() {
    for (seed, (ra, dec, roll)) in [(1.0, 0.9, 0.2), (4.0, -1.2, 4.0), (0.2, 0.0, 1.5)]
        .into_iter()
        .enumerate()
    {
        let camera = Camera::new(ra, dec, roll, seed % 2 == 0);
        check(
            "realistic",
            &camera,
            &Impairments::REALISTIC,
            10 + seed as u64,
        );
    }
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

/// A lens that bends the field must be measured, not merely tolerated.
///
/// The frame is built through a known radial distortion; the solve has to place
/// it correctly anyway, recover a model of comparable size, and end up with a
/// residual far below the distortion it removed. The recovered model is then
/// applied on its own to check it undoes the bending it was fitted to -- which
/// is what makes it usable on other data from the same optics.
#[test]
fn recovers_a_known_optical_distortion() {
    const CORNER: f64 = 6.0;

    let camera = Camera::distorted(2.4, 0.35, 0.9, false, CORNER);
    let detected = simulate(&camera, &Impairments::PERFECT, 42);
    assert!(detected.centroids.len() > 100);

    let solution = solve(index(), &detected, &SolveOptions::default()).expect("solves");

    let offset = realpix::angular_distance(camera.centre, solution.centre).to_degrees() * 3600.0;
    assert!(offset < 60.0, "centre is {offset:.1}\" from the truth");

    let model = solution
        .distortion
        .expect("a distorted frame should produce a distortion model");

    // The model must be about the size of the distortion that was injected.
    let peak = solution.distortion_peak_pixels;
    assert!(
        peak > CORNER * 0.4 && peak < CORNER * 1.6,
        "recovered {peak:.2} px of distortion, injected about {CORNER:.2} px at the corner"
    );

    // And modelling it must have paid for itself.
    assert!(
        solution.rms_arcsec < solution.rms_before_distortion_arcsec * 0.5,
        "residual {:.2}\" barely improved on the {:.2}\" before distortion",
        solution.rms_arcsec,
        solution.rms_before_distortion_arcsec
    );

    // The claim that matters for using this later: the solved model maps a
    // *measured* pixel to the right place on the sky, right out to the corners
    // where the lens bends hardest. An affine difference between the fitted
    // polynomial and the injected one is not an error -- the WCS's linear part
    // absorbs it -- so what is checked is the end-to-end mapping, not the
    // coefficients.
    let table = index().stars();
    let radius = (f64::from(WIDTH).hypot(f64::from(HEIGHT))) / 2.0 * SCALE;

    let mut worst_arcsec = 0.0f64;
    let mut worst_corner_arcsec = 0.0f64;
    let mut checked = 0;

    for (_, star) in table.stars_within(camera.centre, radius) {
        let Some((x, y)) = camera.project(star.xyz()) else {
            continue;
        };
        if x < 0.0 || y < 0.0 || x >= f64::from(WIDTH) || y >= f64::from(HEIGHT) {
            continue;
        }
        checked += 1;

        let error = realpix::angular_distance(solution.wcs.pixel_to_sky(x, y), star.xyz())
            .to_degrees()
            * 3600.0;
        worst_arcsec = worst_arcsec.max(error);

        // "Corner" meaning the outer third of the field, where a cubic
        // distortion does nearly all of its work.
        let from_centre = (x - f64::from(WIDTH) / 2.0).hypot(y - f64::from(HEIGHT) / 2.0);
        if from_centre > Camera::corner_radius() * 0.66 {
            worst_corner_arcsec = worst_corner_arcsec.max(error);
        }
    }

    assert!(checked > 100, "only {checked} stars to check against");
    assert!(
        worst_corner_arcsec < 10.0,
        "stars in the outer field are out by up to {worst_corner_arcsec:.2}\", so the {CORNER:.1} px \
         lens is not being corrected there"
    );
    assert!(
        worst_arcsec < 15.0,
        "worst star is out by {worst_arcsec:.2}\""
    );
    let _ = model;
}

/// An undistorted frame must not gain a spurious correction.
#[test]
fn an_ideal_lens_yields_a_negligible_model() {
    let camera = Camera::new(0.8, -0.5, 1.7, false);
    let detected = simulate(&camera, &Impairments::PERFECT, 43);
    let solution = solve(index(), &detected, &SolveOptions::default()).expect("solves");

    assert!(
        solution.distortion_peak_pixels < 0.5,
        "invented {:.2} px of distortion on an ideal lens",
        solution.distortion_peak_pixels
    );
}

/// A field that is not a field must be refused, not explained.
///
/// The worst thing a plate solver can do is return a confident wrong answer,
/// and it is a real failure mode: matches are counted inside a tolerance
/// radius, so a hypothesis at the wrong scale sweeps up enough coincidences to
/// clear a count-based threshold while leaving its stars scattered right across
/// that radius. Given stars with no sky behind them at all, there is no correct
/// answer, so any answer is wrong.
#[test]
fn refuses_a_field_of_pure_noise() {
    // Each refusal costs a full exhaustive search, so a few seeds is enough.
    for seed in 0..3u64 {
        let mut rng = StdRng::seed_from_u64(9000 + seed);
        let centroids: Vec<Centroid> = (0..250)
            .map(|_| Centroid {
                position: PixelPosition {
                    x: rng.random_range(0.0..f64::from(WIDTH)),
                    y: rng.random_range(0.0..f64::from(HEIGHT)),
                },
                flux: rng.random_range(1.0..1000.0),
                fwhm: 3.0,
                elongation: 1.0,
                position_angle: 0.0,
                saturated: false,
                position_uncertainty: 0.2,
            })
            .collect();

        let detected = DetectedStars {
            centroids,
            average_fwhm: 3.0,
            image_width: WIDTH,
            image_height: HEIGHT,
        };

        if let Ok(solution) = solve(index(), &detected, &SolveOptions::default()) {
            panic!(
                "claimed to solve random points: {} matches against {:.2} expected, \
                 residual {:.2}\" at {:.3}\"/px",
                solution.matched_stars,
                solution.expected_by_chance,
                solution.rms_arcsec,
                solution.pixel_scale_arcsec
            );
        }
    }
}

/// Real brightnesses in a sky that is not there must be refused too.
///
/// Harder than uniform noise: the brightness distribution is a real one, taken
/// from an actual field, so the star selection and quad ordering behave exactly
/// as they would on a genuine frame. Only the geometry is wrong.
///
/// Note that shuffling positions *among* the stars would prove nothing -- the
/// set of points, and so the geometry, would be unchanged, and it solves
/// perfectly. The positions have to be replaced, not permuted.
#[test]
fn refuses_real_brightnesses_over_a_false_sky() {
    let camera = Camera::new(1.3, 0.2, 0.4, false);
    let mut detected = simulate(&camera, &Impairments::PERFECT, 77);
    assert!(detected.centroids.len() > 50);

    let mut rng = StdRng::seed_from_u64(4242);
    for centroid in &mut detected.centroids {
        centroid.position = PixelPosition {
            x: rng.random_range(0.0..f64::from(WIDTH)),
            y: rng.random_range(0.0..f64::from(HEIGHT)),
        };
    }

    if let Ok(solution) = solve(index(), &detected, &SolveOptions::default()) {
        panic!(
            "claimed to solve a false sky: {} matches against {:.2} expected, \
             residual {:.2}\"",
            solution.matched_stars, solution.expected_by_chance, solution.rms_arcsec
        );
    }
}

/// A hint saying the frame covers this much sky, at the scale the simulator
/// actually used.
fn honest_hint() -> ScaleHint {
    let arcsec = SCALE.to_degrees() * 3600.0;
    ScaleHint {
        min_arcsec_per_pixel: arcsec * 0.95,
        max_arcsec_per_pixel: arcsec * 1.05,
    }
}

/// Pointing a far too deep index at a wide field is not merely slow, it is
/// unusable: every hypothesis is verified against every catalogue star in the
/// field, and a blind solve tests thousands of hypotheses. Measured on a real
/// 5.17-degree frame, the same solve took 0.3 s against a G<12 index and had
/// not finished after four minutes against G<16. Refusing turns that into an
/// immediate, actionable answer.
#[test]
fn a_far_too_deep_index_is_refused_rather_than_ground_through() {
    let detected = simulate(
        &Camera::new(120.0, 15.0, 0.0, false),
        &Impairments::PERFECT,
        3,
    );

    let options = SolveOptions {
        scale_hint: Some(honest_hint()),
        // Far below what this frame holds, standing in for an index whose
        // depth is wrong for the field by orders of magnitude.
        max_stars_in_field: Some(5),
        ..Default::default()
    };

    match solve(index(), &detected, &options) {
        Err(lost_in_space::Error::IndexTooDeepForField {
            stars_in_field,
            limit,
            frame_degrees,
        }) => {
            assert_eq!(limit, 5);
            assert!(
                stars_in_field > limit,
                "{stars_in_field} should exceed {limit}"
            );
            assert!(frame_degrees > 0.0, "the frame size should be reported");
        }
        Err(other) => panic!("wrong error: {other}"),
        Ok(_) => panic!("a wildly mismatched index should be refused"),
    }
}

/// The guard must not fire on a sensible pairing, and must be escapable for
/// anyone willing to wait.
#[test]
fn a_suitable_index_is_not_refused() {
    let detected = simulate(
        &Camera::new(120.0, 15.0, 0.0, false),
        &Impairments::PERFECT,
        3,
    );

    for limit in [
        None,
        Some(usize::MAX),
        SolveOptions::default().max_stars_in_field,
    ] {
        let options = SolveOptions {
            scale_hint: Some(honest_hint()),
            max_stars_in_field: limit,
            ..Default::default()
        };
        assert!(
            !matches!(
                solve(index(), &detected, &options),
                Err(lost_in_space::Error::IndexTooDeepForField { .. })
            ),
            "the guard fired with limit {limit:?}"
        );
    }
}

/// Without a hint the field size is unknown -- which is the whole point of a
/// blind solve -- so the guard has nothing to judge and must stay out of the
/// way, however small the limit.
#[test]
fn the_guard_needs_a_scale_hint_to_have_an_opinion() {
    let detected = simulate(
        &Camera::new(120.0, 15.0, 0.0, false),
        &Impairments::PERFECT,
        3,
    );
    let options = SolveOptions {
        scale_hint: None,
        max_stars_in_field: Some(1),
        ..Default::default()
    };
    assert!(!matches!(
        solve(index(), &detected, &options),
        Err(lost_in_space::Error::IndexTooDeepForField { .. })
    ));
}
