//! Detecting stars in an ordinary image, with no FITS involved.
//!
//! This is the monochrome path: every pixel carries signal, rather than one
//! colour in four. It is what a mono astronomy camera produces -- the norm for
//! serious imaging -- and what any PNG or TIFF export looks like once reduced
//! to luminance.

use image::{DynamicImage, ImageBuffer, Luma};
use lost_in_space::star::{DetectionOptions, ProfileFit, detect_stars_from_image_with};

const WIDTH: u32 = 600;
const HEIGHT: u32 = 400;

/// Paints Gaussian stars onto a flat sky.
fn render(stars: &[(f64, f64, f32)], sky: f32, noise: f32, seed: u64) -> DynamicImage {
    use rand::{Rng, SeedableRng, rngs::StdRng};
    let mut rng = StdRng::seed_from_u64(seed);
    let sigma = 1.6f64;

    let mut frame: ImageBuffer<Luma<u16>, Vec<u16>> = ImageBuffer::new(WIDTH, HEIGHT);
    for (x, y, pixel) in frame.enumerate_pixels_mut() {
        let mut value = sky;
        for (star_x, star_y, amplitude) in stars {
            let dx = f64::from(x) - star_x;
            let dy = f64::from(y) - star_y;
            let falloff = (-(dx * dx + dy * dy) / (2.0 * sigma * sigma)).exp();
            value += amplitude * falloff as f32;
        }
        if noise > 0.0 {
            value += rng.random_range(-noise..noise);
        }
        pixel[0] = (value.clamp(0.0, 1.0) * f32::from(u16::MAX)) as u16;
    }

    DynamicImage::ImageLuma16(frame)
}

fn scattered(count: usize, seed: u64) -> Vec<(f64, f64, f32)> {
    use rand::{Rng, SeedableRng, rngs::StdRng};
    let mut rng = StdRng::seed_from_u64(seed);
    let mut stars: Vec<(f64, f64, f32)> = Vec::new();

    while stars.len() < count {
        let x: f64 = rng.random_range(20.0..f64::from(WIDTH) - 20.0);
        let y: f64 = rng.random_range(20.0..f64::from(HEIGHT) - 20.0);
        // Keep them apart, so each is a separate detection rather than a blend.
        if stars
            .iter()
            .any(|(other_x, other_y, _)| (x - other_x).hypot(y - other_y) < 20.0)
        {
            continue;
        }
        stars.push((x, y, rng.random_range(0.2..0.7)));
    }
    stars
}

/// The nearest detection to a star, if there is one within a pixel.
fn matched(detected: &lost_in_space::star::DetectedStars, star: (f64, f64, f32)) -> Option<f64> {
    detected
        .centroids
        .iter()
        .map(|c| (c.position.x - star.0).hypot(c.position.y - star.1))
        .fold(None, |best: Option<f64>, distance| {
            Some(best.map_or(distance, |b| b.min(distance)))
        })
        .filter(|distance| *distance < 1.0)
}

#[test]
fn finds_stars_in_a_plain_image() {
    let stars = scattered(60, 1);
    let image = render(&stars, 0.05, 0.0, 2);

    let detected =
        detect_stars_from_image_with(&image, DetectionOptions::default()).expect("detection runs");

    let found = stars
        .iter()
        .filter(|s| matched(&detected, **s).is_some())
        .count();
    assert!(
        found >= stars.len() * 9 / 10,
        "found only {found} of {} stars",
        stars.len()
    );
}

/// Positions must be good to a fraction of a pixel, which is the whole point of
/// fitting a profile rather than taking the brightest pixel.
#[test]
fn locates_them_to_a_fraction_of_a_pixel() {
    let stars = scattered(60, 3);
    let image = render(&stars, 0.05, 0.002, 4);

    let detected =
        detect_stars_from_image_with(&image, DetectionOptions::default()).expect("detection runs");

    let errors: Vec<f64> = stars
        .iter()
        .filter_map(|s| matched(&detected, *s))
        .collect();
    assert!(errors.len() >= 50, "only {} stars matched", errors.len());

    let worst = errors.iter().cloned().fold(0.0, f64::max);
    let mean = errors.iter().sum::<f64>() / errors.len() as f64;
    eprintln!(
        "mean {mean:.3} px, worst {worst:.3} px over {} stars",
        errors.len()
    );
    assert!(mean < 0.1, "mean centroid error {mean:.3} px");
}

/// Every profile setting has to work on a mono frame, including the colour one
/// -- which has a single channel here and must fall back rather than fail.
#[test]
fn every_profile_setting_works_on_a_mono_frame() {
    let stars = scattered(40, 5);
    let image = render(&stars, 0.05, 0.002, 6);

    for profile in [ProfileFit::Moments, ProfileFit::Circular, ProfileFit::Full] {
        let detected = detect_stars_from_image_with(
            &image,
            DetectionOptions {
                profile,
                ..Default::default()
            },
        )
        .unwrap_or_else(|error| panic!("{profile:?} failed: {error}"));

        let found = stars
            .iter()
            .filter(|s| matched(&detected, **s).is_some())
            .count();
        assert!(
            found >= stars.len() * 8 / 10,
            "{profile:?} found only {found} of {}",
            stars.len()
        );
    }
}

/// An empty sky yields no stars, rather than noise or a panic.
#[test]
fn finds_nothing_in_an_empty_frame() {
    let image = render(&[], 0.05, 0.001, 7);
    let detected =
        detect_stars_from_image_with(&image, DetectionOptions::default()).expect("detection runs");
    assert!(
        detected.centroids.len() < 5,
        "found {} stars in an empty sky",
        detected.centroids.len()
    );
}
