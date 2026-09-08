//! Sweeps field sizes against an index, to find what it can actually solve.
//!
//! Real test images only cover the field sizes you happen to own optics for.
//! This projects the index's own stars through a simulated camera at a chosen
//! scale, adds the impairments a real detector introduces, and solves the
//! result blind -- so an index's usable range can be measured across the whole
//! span it claims, without needing a telescope for each one.
//!
//! ```text
//! cargo run --release --features fits --example simulate_and_solve -- <index-dir> [pointings]
//! ```

use lost_in_space::primitives::PixelPosition;
use std::path::Path;

use lost_in_space::index::SkyIndex;
use lost_in_space::primitives::Centroid;
use lost_in_space::solve::{SolveOptions, solve};
use lost_in_space::star::DetectedStars;
use rand::{Rng, SeedableRng, rngs::StdRng};

const WIDTH: u32 = 4000;
const HEIGHT: u32 = 3000;

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let directory = args
        .next()
        .expect("usage: simulate_and_solve <index-dir> [pointings]");
    let pointings: usize = args.next().and_then(|v| v.parse().ok()).unwrap_or(5);
    // Remaining arguments are field sizes in degrees, if given.
    let requested: Vec<f64> = args.filter_map(|value| value.parse().ok()).collect();

    let index = SkyIndex::open(Path::new(&directory))?;
    println!(
        "{directory}: {} stars, {} layers",
        index.stars().len(),
        index.layers().len()
    );
    println!(
        "\n  {:>10} {:>9} {:>8} {:>9} {:>9} {:>10}",
        "field", "arcsec/px", "solved", "stars", "offset \"", "time"
    );

    // Fields from a wide camera lens down to a long focal length.
    let fields = if requested.is_empty() {
        vec![40.0f64, 20.0, 10.0, 5.0, 2.5, 1.2, 0.6, 0.3, 0.15]
    } else {
        requested
    };

    for field_degrees in fields {
        let scale = field_degrees.to_radians() / f64::from(WIDTH);
        let mut solved = 0;
        let mut stars_seen = 0;
        let mut worst_offset = 0.0f64;
        let mut elapsed = std::time::Duration::ZERO;

        for pointing in 0..pointings {
            let mut rng = StdRng::seed_from_u64(1000 + pointing as u64);
            let ra: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let dec: f64 = rng.random_range(-1.0f64..1.0).asin();
            let roll: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let mirrored = pointing % 2 == 0;

            let detected = simulate(&index, ra, dec, roll, scale, mirrored, &mut rng);
            stars_seen += detected.centroids.len();
            if detected.centroids.len() < 20 {
                continue;
            }

            let started = std::time::Instant::now();
            let outcome = solve(&index, &detected, &SolveOptions::default());
            elapsed += started.elapsed();

            if let Ok(solution) = outcome {
                let truth = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
                let offset =
                    realpix::angular_distance(truth, solution.centre).to_degrees() * 3600.0;
                worst_offset = worst_offset.max(offset);
                solved += 1;

                // A wrong answer that reports success is the worst thing a
                // plate solver can do, so any such case is described in full.
                if offset > 60.0 {
                    eprintln!(
                        "    FALSE POSITIVE at {field_degrees}deg, pointing {pointing}: \
{:.3} deg off",
                        offset / 3600.0
                    );
                    eprintln!(
                        "      {} detections, {} matched, {:.2} expected by chance, \
rms {:.2}\", scale {:.3}\"/px (truth {:.3}), layer {}",
                        detected.centroids.len(),
                        solution.matched_stars,
                        solution.expected_by_chance,
                        solution.rms_arcsec,
                        solution.pixel_scale_arcsec,
                        scale.to_degrees() * 3600.0,
                        solution.layer_depth,
                    );
                }
            }
        }

        println!(
            "  {:>9.2}° {:>9.2} {:>5}/{:<3} {:>9} {:>9.2} {:>10.1?}",
            field_degrees,
            scale.to_degrees() * 3600.0,
            solved,
            pointings,
            stars_seen / pointings,
            worst_offset,
            elapsed / pointings as u32,
        );
    }

    Ok(())
}

/// A simulated frame: the index's own stars, seen through a real-ish detector.
fn simulate(
    index: &SkyIndex,
    ra: f64,
    dec: f64,
    roll: f64,
    scale: f64,
    mirrored: bool,
    rng: &mut StdRng,
) -> DetectedStars {
    let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
    let east = normalise(cross([0.0, 0.0, 1.0], centre)).unwrap_or([0.0, 1.0, 0.0]);
    let north = cross(centre, east);
    let (sin_roll, cos_roll) = roll.sin_cos();

    let radius = (f64::from(WIDTH).hypot(f64::from(HEIGHT))) / 2.0 * scale;

    let mut visible = Vec::new();
    index.stars().visit_within(centre, radius, |_, star| {
        let depth = dot(star.xyz(), centre);
        if depth <= 0.0 {
            return true;
        }
        let x = dot(star.xyz(), east) / depth / scale;
        let y = dot(star.xyz(), north) / depth / scale;
        let (x, y) = (x * cos_roll - y * sin_roll, x * sin_roll + y * cos_roll);
        let y = if mirrored { -y } else { y };
        let (x, y) = (x + f64::from(WIDTH) / 2.0, y + f64::from(HEIGHT) / 2.0);
        if x >= 0.0 && y >= 0.0 && x < f64::from(WIDTH) && y < f64::from(HEIGHT) {
            visible.push((star.mag, x, y));
        }
        true
    });

    // A detector works down the brightness order, loses the very brightest to
    // saturation, and adds a scattering of things that are not stars.
    visible.sort_by(|a, b| a.0.total_cmp(&b.0));
    let saturated = (visible.len() / 20).min(8);
    let keep = ((visible.len() - saturated) as f64 * 0.7) as usize;

    let mut centroids: Vec<Centroid> = visible
        .into_iter()
        .skip(saturated)
        .take(keep)
        .map(|(mag, x, y)| Centroid {
            position: PixelPosition {
                x: x + rng.random_range(-0.4..0.4),
                y: y + rng.random_range(-0.4..0.4),
            },
            flux: 1e6 * (-mag as f64 / 2.5).exp2(),
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.15,
        })
        .collect();

    let spurious = centroids.len() / 5;
    let faintest = centroids.iter().map(|c| c.flux).fold(f64::MAX, f64::min);
    for _ in 0..spurious {
        centroids.push(Centroid {
            position: PixelPosition {
                x: rng.random_range(0.0..f64::from(WIDTH)),
                y: rng.random_range(0.0..f64::from(HEIGHT)),
            },
            flux: rng.random_range(faintest / 2.0..faintest * 2.0),
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.3,
        });
    }

    DetectedStars {
        centroids,
        average_fwhm: 3.0,
        image_width: WIDTH,
        image_height: HEIGHT,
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
