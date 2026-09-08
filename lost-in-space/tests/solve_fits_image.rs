//! Solving real images: three frames from a Canon EOS 90D on a 247 mm lens.
//!
//! The frames carry the mount's own idea of where it was pointed (`RA`/`DEC`)
//! and the optics that took them (`FOCALLEN`, `XPIXSZ`), which gives an
//! independent check on both the position and the plate scale. The mount is
//! only good to a fraction of a degree, so it bounds the answer rather than
//! defining it -- the arcsecond-level claim rests on the fit residual against
//! hundreds of catalogue stars.

use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use fits_io::Fits;
use fits_io::fs::FsFits;
use lost_in_space::index::{IndexOptions, RawStar, SkyIndex, build_index};
use lost_in_space::solve::{ScaleHint, Solution, SolveOptions, solve};
use lost_in_space::star::{
    DetectionOptions, detect_stars_from_fits_image_hdu, detect_stars_from_fits_image_hdu_with,
};

/// 206.265 * 3.19 micron / 247 mm, from the frame headers.
const EXPECTED_SCALE_ARCSEC: f64 = 2.6637;

fn asset(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(name)
}

/// The Gaia catalogue these tests build an index from.
///
/// Not in the repository: it is 66 MB of derived data, reproducible with
/// `tools/fetch_gaia.py`. Without it these tests report why and pass, rather
/// than failing on a fresh clone for a reason that is not a defect.
fn catalogue_present() -> bool {
    let path = asset("../assets/gaia-dr3-mag-gt-12.fits");
    if path.exists() {
        return true;
    }
    eprintln!(
        "skipping: {} is absent; see docs/indexes.md for how to fetch a catalogue",
        path.display()
    );
    false
}

/// Builds the index once and shares it across the tests in this file.
fn index() -> &'static SkyIndex {
    static INDEX: OnceLock<SkyIndex> = OnceLock::new();
    INDEX.get_or_init(|| {
        let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sky-index");

        if SkyIndex::open(&directory).is_err() {
            let catalogue = lost_in_space::catalog::StarCatalog::open_gaia_fits(&asset(
                "../assets/gaia-dr3-mag-gt-12.fits",
            ))
            .expect("the Gaia asset is present");

            let stars: Vec<RawStar> = catalogue
                .stars_iter()
                .map(|star| RawStar {
                    id: star.id as u64,
                    ra_deg: star.ra_dec.ra.degrees(),
                    dec_deg: star.ra_dec.dec.degrees(),
                    mag: star.magnitude,
                    pm_ra_cos_dec: 0.0,
                    pm_dec: 0.0,
                    bp_mag: None,
                    rp_mag: None,
                })
                .collect();

            build_index(stars, &directory, &IndexOptions::default()).expect("index builds");
        }

        SkyIndex::open(&directory).expect("index opens")
    })
}

/// The optics the frame was taken with, from its own header.
fn optics(fits: &FsFits) -> ScaleHint {
    use fits_io::hdu::HDU;
    let header = fits.primary_hdu().header();
    ScaleHint::from_optics(
        header.focal_length().expect("FOCALLEN in header"),
        header
            .pixel_size_x_with_binning_in_microns()
            .expect("XPIXSZ in header"),
        0.2,
    )
}

struct Frame {
    solution: Solution,
    expected_ra: f64,
    expected_dec: f64,
    stars_detected: usize,
    median_elongation: f64,
    /// Mean direction of the major axes, in radians; see the doubling below.
    trail_angle: f64,
}

fn solve_frame(name: &str, use_hint: bool) -> Frame {
    solve_frame_with(name, use_hint, DetectionOptions::default())
}

fn solve_frame_with(name: &str, use_hint: bool, options: DetectionOptions) -> Frame {
    let fits = FsFits::open(&asset(name)).expect("frame opens");
    let hint = use_hint.then(|| optics(&fits));
    let detected =
        detect_stars_from_fits_image_hdu_with(fits.primary_hdu(), options).expect("stars detected");

    let options = SolveOptions {
        scale_hint: hint,
        ..Default::default()
    };

    {
        use lost_in_space::solve::{ImageQuadOptions, build_image_quads};
        let quads = build_image_quads(
            &detected.centroids,
            detected.image_width,
            detected.image_height,
            &ImageQuadOptions::default(),
        );
        eprintln!(
            "{name}: {}x{} px, {} centroids, {} image quads, index has {} layers, {} stars",
            detected.image_width,
            detected.image_height,
            detected.centroids.len(),
            quads.len(),
            index().layers().len(),
            index().stars().len(),
        );
    }

    let started = std::time::Instant::now();
    let solution = solve(index(), &detected, &options).unwrap_or_else(|error| {
        panic!("{name} did not solve: {error}");
    });
    let elapsed = started.elapsed();

    eprintln!(
        "{name}: RA {:.4} Dec {:.4}, {:.3}\"/px, roll {:.2}deg, {} matches vs {:.2} by chance, \
         rms {:.2}\", layer {}, {} quads tried, {elapsed:.1?}",
        solution.ra_degrees,
        solution.dec_degrees,
        solution.pixel_scale_arcsec,
        solution.roll_degrees,
        solution.matched_stars,
        solution.expected_by_chance,
        solution.rms_arcsec,
        solution.layer_depth,
        solution.quads_tried,
    );

    use fits_io::hdu::HDU;
    let header = fits.primary_hdu().header();

    let mut elongation: Vec<f64> = detected.centroids.iter().map(|c| c.elongation).collect();
    elongation.sort_by(f64::total_cmp);

    // Position angles are directions, not numbers: 179 degrees and 1 degree are
    // nearly the same axis, so they are averaged as doubled-angle vectors.
    let (mut sin, mut cos) = (0.0, 0.0);
    for centroid in &detected.centroids {
        sin += (2.0 * centroid.position_angle).sin();
        cos += (2.0 * centroid.position_angle).cos();
    }

    Frame {
        expected_ra: header.ra().expect("RA in header"),
        expected_dec: header.dec().expect("DEC in header"),
        stars_detected: detected.centroids.len(),
        median_elongation: elongation[elongation.len() / 2],
        trail_angle: 0.5 * sin.atan2(cos).rem_euclid(2.0 * std::f64::consts::PI),
        solution,
    }
}

/// Angular separation between two RA/Dec positions, in degrees.
fn separation(ra_a: f64, dec_a: f64, ra_b: f64, dec_b: f64) -> f64 {
    let to_vec = |ra: f64, dec: f64| {
        let (ra, dec) = (ra.to_radians(), dec.to_radians());
        [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()]
    };
    realpix::angular_distance(to_vec(ra_a, dec_a), to_vec(ra_b, dec_b)).to_degrees()
}

fn check(frame: &Frame, name: &str) {
    let solution = &frame.solution;

    assert!(
        frame.stars_detected > 1000,
        "{name}: only {} stars detected",
        frame.stars_detected
    );

    // The claim rests on the fit, not on the mount. These frames' headers are
    // out by more than a third of a degree -- `RA`/`DEC` record the target, not
    // where the mount actually ended up -- so the header bounds the answer
    // loosely and nothing more.
    let offset = separation(
        solution.ra_degrees,
        solution.dec_degrees,
        frame.expected_ra,
        frame.expected_dec,
    );
    assert!(
        offset < 1.0,
        "{name}: solved position is {offset:.3} degrees from the mount's, too far to be the same \
         field even allowing for pointing error"
    );

    // What actually establishes the answer: a thousand-plus catalogue stars
    // landing where the solution says they should, against a chance expectation
    // this module computes for itself.
    assert!(
        solution.matched_stars >= 500,
        "{name}: only {} catalogue stars matched",
        solution.matched_stars
    );
    // Ten times chance is the solver's own bar for accepting a hypothesis, and
    // at these counts it is not a close call: 1900 matches against 110 expected
    // is well over a hundred standard deviations of the Poisson null.
    assert!(
        solution.matched_stars as f64 > 10.0 * solution.expected_by_chance,
        "{name}: {} matches is not convincingly above the {:.1} expected by chance",
        solution.matched_stars,
        solution.expected_by_chance
    );

    // The plate scale is an independent check: it must agree with the focal
    // length and pixel pitch in the header, which the solve never saw.
    let scale_error =
        (solution.pixel_scale_arcsec - EXPECTED_SCALE_ARCSEC).abs() / EXPECTED_SCALE_ARCSEC;
    assert!(
        scale_error < 0.02,
        "{name}: plate scale {:.4}\"/px differs from the optics' {EXPECTED_SCALE_ARCSEC:.4}\"/px \
         by {:.2}%",
        solution.pixel_scale_arcsec,
        scale_error * 100.0
    );

    // These frames sit at about 0.6 arcsec, or 0.2 px, with the profile fit and
    // a converged distortion model. One arcsecond leaves room for a different
    // field while still catching a real regression in either.
    assert!(
        solution.rms_arcsec < 1.0,
        "{name}: fit residual {:.2}\" is too large",
        solution.rms_arcsec
    );

    // Modelling the lens has to earn its parameters.
    assert!(
        solution.rms_arcsec < solution.rms_before_distortion_arcsec,
        "{name}: distortion model made the residual worse ({:.2}\" from {:.2}\")",
        solution.rms_arcsec,
        solution.rms_before_distortion_arcsec
    );
}

/// Every frame must solve, given only its own optics.
#[test]
fn solves_every_test_frame_with_a_scale_hint() {
    if !catalogue_present() {
        return;
    }

    for name in ["tests/test01.fit", "tests/test02.fit", "tests/test03.fit"] {
        check(&solve_frame(name, true), name);
    }
}

/// The same frame with nothing supplied at all: no pointing, no scale, no
/// orientation. This is the case the index exists for.
/// No pointing, no scale, no orientation -- the case the index exists for.
///
/// The answer must match what the same frame gives when told its plate scale.
#[test]
fn solves_blind_with_no_hints() {
    if !catalogue_present() {
        return;
    }

    let blind = solve_frame("tests/test01.fit", false);
    check(&blind, "tests/test01.fit (blind)");

    let hinted = solve_frame("tests/test01.fit", true);
    let disagreement = separation(
        blind.solution.ra_degrees,
        blind.solution.dec_degrees,
        hinted.solution.ra_degrees,
        hinted.solution.dec_degrees,
    ) * 3600.0;
    assert!(
        disagreement < 5.0,
        "blind and hinted solves disagree by {disagreement:.2} arcsec"
    );
}

/// Two frames of the same target must agree with each other far more tightly
/// than either agrees with the mount.
#[test]
fn consecutive_frames_agree() {
    if !catalogue_present() {
        return;
    }

    let first = solve_frame("tests/test01.fit", true);
    let second = solve_frame("tests/test02.fit", true);

    let solved = separation(
        first.solution.ra_degrees,
        first.solution.dec_degrees,
        second.solution.ra_degrees,
        second.solution.dec_degrees,
    );
    let reported = separation(
        first.expected_ra,
        first.expected_dec,
        second.expected_ra,
        second.expected_dec,
    );

    eprintln!("frame separation: solved {solved:.4}deg, mount reported {reported:.4}deg");

    // Two consecutive subs of the same target are a small dither apart. The
    // mount's own numbers cannot check this -- they are out by a third of a
    // degree on each frame -- but the two solves must agree with each other far
    // more tightly than either agrees with the mount, which is what an
    // independent, correct solve of each looks like.
    assert!(
        solved < 0.05,
        "consecutive frames solved {solved:.4} degrees apart, too far for a dither"
    );
    let _ = reported;
}

/// The same lens must measure the same, whatever it is pointed at.
///
/// This is the strongest available check that the distortion model describes
/// the optics rather than the particular stars it was fitted to. All three
/// frames come from one lens, but `test03` points at a different part of the
/// sky entirely, with different stars in different places. A model fitted to
/// noise would not agree between them; a model of the lens must.
#[test]
fn the_lens_measures_the_same_on_every_frame() {
    if !catalogue_present() {
        return;
    }

    let frames: Vec<Solution> = ["tests/test01.fit", "tests/test02.fit", "tests/test03.fit"]
        .into_iter()
        .map(|name| solve_frame(name, true).solution)
        .collect();

    let peaks: Vec<f64> = frames.iter().map(|s| s.distortion_peak_pixels).collect();
    eprintln!("distortion at the frame edge, per frame: {peaks:?}");

    for peak in &peaks {
        assert!(
            *peak > 1.0,
            "a real camera lens should show more than {peak:.2} px of distortion"
        );
    }

    let smallest = peaks.iter().cloned().fold(f64::MAX, f64::min);
    let largest = peaks.iter().cloned().fold(0.0, f64::max);
    assert!(
        largest - smallest < 1.0,
        "frames disagree about the lens: {smallest:.2} px to {largest:.2} px"
    );

    // Stronger than the peak alone: the correction fields themselves must
    // agree, point by point, across the frame.
    let (width, height) = (6984.0, 4660.0);
    let mut worst_disagreement = 0.0f64;
    for step in 0..=8 {
        for edge in 0..4 {
            let fraction = f64::from(step) / 8.0;
            let (x, y) = match edge {
                0 => (fraction * width, 0.0),
                1 => (fraction * width, height),
                2 => (0.0, fraction * height),
                _ => (width, fraction * height),
            };
            let offsets: Vec<(f64, f64)> = frames
                .iter()
                .map(|s| s.distortion.expect("a distortion model").offset(x, y))
                .collect();
            for other in &offsets[1..] {
                worst_disagreement =
                    worst_disagreement.max((offsets[0].0 - other.0).hypot(offsets[0].1 - other.1));
            }
        }
    }

    eprintln!("worst point-by-point disagreement: {worst_disagreement:.3} px");
    assert!(
        worst_disagreement < 1.5,
        "correction fields disagree by up to {worst_disagreement:.2} px"
    );
}

/// The stars in these frames are measurably stretched, in one direction.
///
/// This is the check that the elliptical fit measures the sky rather than
/// itself. All three frames came off the same mount, and a mount that drifts
/// during an exposure trails every star in the frame the same way -- so the
/// elongation should be well above one, similar between frames, and pointing
/// along a shared axis. Noise would produce elongation scattered about a value
/// with no preferred direction.
#[test]
fn the_frames_show_consistent_trailing() {
    if !catalogue_present() {
        return;
    }

    // Star shape is only measured by the detailed profile fit.
    let frames: Vec<Frame> = ["tests/test01.fit", "tests/test02.fit", "tests/test03.fit"]
        .into_iter()
        .map(|name| solve_frame_with(name, true, DetectionOptions::detailed()))
        .collect();

    for frame in &frames {
        eprintln!(
            "elongation {:.3}, trailed toward {:.0} degrees",
            frame.median_elongation,
            frame.trail_angle.to_degrees()
        );
        assert!(
            frame.median_elongation > 1.05,
            "no measurable elongation ({:.3}); the fit is not seeing the trailing",
            frame.median_elongation
        );
        assert!(
            frame.median_elongation < 2.5,
            "implausible elongation {:.3} for guided subframes",
            frame.median_elongation
        );
    }

    let elongations: Vec<f64> = frames.iter().map(|f| f.median_elongation).collect();
    let smallest = elongations.iter().cloned().fold(f64::MAX, f64::min);
    let largest = elongations.iter().cloned().fold(0.0, f64::max);
    assert!(
        largest - smallest < 0.3,
        "frames disagree about the trailing: {smallest:.3} to {largest:.3}"
    );

    // Same mount drifting the same way: the trail axes must agree, compared
    // modulo pi because an axis has no head or tail.
    for frame in &frames[1..] {
        let difference =
            (frame.trail_angle - frames[0].trail_angle).rem_euclid(std::f64::consts::PI);
        let separation = difference.min(std::f64::consts::PI - difference);
        assert!(
            separation < 0.5,
            "trail directions differ by {:.0} degrees",
            separation.to_degrees()
        );
    }
}

/// The distortion fit must actually converge under the default settings.
///
/// It is a fixed-point iteration -- correcting the distortion changes the best
/// linear solution, which changes what the distortion should be -- and it
/// settles slowly, over tens of passes. A default that stops early does not
/// fail loudly; it just returns a worse answer, which is how it went unnoticed
/// through several rounds of tuning here. Four passes gave 0.95 arcsec on this
/// frame where convergence gives 0.56.
///
/// So: running to a far higher ceiling must not improve on the default.
#[test]
fn the_distortion_fit_converges_by_default() {
    if !catalogue_present() {
        return;
    }

    let fits = FsFits::open(&asset("tests/test01.fit")).expect("frame opens");
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu()).expect("stars detected");
    let hint = Some(optics(&fits));

    let settled = solve(
        index(),
        &detected,
        &SolveOptions {
            scale_hint: hint,
            ..Default::default()
        },
    )
    .expect("solves");

    let exhaustive = solve(
        index(),
        &detected,
        &SolveOptions {
            scale_hint: hint,
            distortion_iterations: 400,
            ..Default::default()
        },
    )
    .expect("solves");

    eprintln!(
        "default {:.4}\" vs 400 iterations {:.4}\"; distortion {:.2} px vs {:.2} px",
        settled.rms_arcsec,
        exhaustive.rms_arcsec,
        settled.distortion_peak_pixels,
        exhaustive.distortion_peak_pixels,
    );

    assert!(
        settled.rms_arcsec < exhaustive.rms_arcsec * 1.05,
        "the default stops short: {:.4}\" against {:.4}\" when run to exhaustion",
        settled.rms_arcsec,
        exhaustive.rms_arcsec
    );
    assert!(
        (settled.distortion_peak_pixels - exhaustive.distortion_peak_pixels).abs() < 0.2,
        "the correction is still moving: {:.2} px against {:.2} px",
        settled.distortion_peak_pixels,
        exhaustive.distortion_peak_pixels
    );
}

/// Stars with clipped cores must not be allowed to shape the optical model.
///
/// This exposure saturates about 90% of the catalogue stars it matches. Their
/// peak pixels carry no information and are discarded, so their positions come
/// from their wings alone -- and those positions are measurably biased, by an
/// amount that grows with how much of the core was lost.
///
/// Judged on the stars that are *not* clipped -- the only trustworthy reference
/// available -- a model fitted to everything is more than twice as far out as
/// one fitted to the unclipped stars alone. The overall RMS says the opposite,
/// because it is dominated by the very stars whose measurements are biased:
/// optimising it means fitting the bias.
#[test]
fn clipped_stars_must_not_shape_the_optical_model() {
    if !catalogue_present() {
        return;
    }

    use kiddo::{ImmutableKdTree, SquaredEuclidean};

    let fits = FsFits::open(&asset("tests/test01.fit")).expect("frame opens");
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu()).expect("stars detected");
    let hint = Some(optics(&fits));

    let width = f64::from(detected.image_width);
    let height = f64::from(detected.image_height);

    let pixels: Vec<[f64; 2]> = detected
        .centroids
        .iter()
        .map(|c| [c.position.x, c.position.y])
        .collect();
    let tree = ImmutableKdTree::new_from_slice(&pixels);

    // Median residual over unclipped stars only, whatever the model was fitted to.
    let judge = |solution: &Solution| -> f64 {
        let centre = solution.wcs.pixel_to_sky(width / 2.0, height / 2.0);
        let radius = solution.wcs.field_radius(width, height);
        let mut residuals = Vec::new();

        index().stars().visit_within(centre, radius, |_, star| {
            let Some((x, y)) = solution.wcs.sky_to_pixel(star.xyz()) else {
                return true;
            };
            if x < 0.0 || y < 0.0 || x >= width || y >= height {
                return true;
            }
            let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
            if nearest.distance > 36.0 {
                return true;
            }
            let centroid = &detected.centroids[nearest.item as usize];
            if centroid.saturated {
                return true;
            }
            residuals.push((centroid.position.x - x).hypot(centroid.position.y - y));
            true
        });

        residuals.sort_by(f64::total_cmp);
        assert!(residuals.len() > 50, "too few unclipped stars to judge by");
        residuals[residuals.len() / 2] * solution.pixel_scale_arcsec
    };

    let excluded = solve(
        index(),
        &detected,
        &SolveOptions {
            scale_hint: hint,
            ..Default::default()
        },
    )
    .expect("solves");

    let included = solve(
        index(),
        &detected,
        &SolveOptions {
            scale_hint: hint,
            exclude_saturated_from_fit: false,
            ..Default::default()
        },
    )
    .expect("solves");

    let (clean, contaminated) = (judge(&excluded), judge(&included));
    eprintln!(
        "median residual over unclipped stars: {clean:.3}\" excluding clipped, \
         {contaminated:.3}\" including them"
    );

    assert!(
        clean < contaminated * 0.75,
        "excluding clipped stars should clearly improve the model on unclipped ones, \
         but gave {clean:.3}\" against {contaminated:.3}\""
    );
}
