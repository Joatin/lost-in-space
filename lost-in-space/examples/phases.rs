//! Times each stage of a solve, to show where the work actually goes.
//!
//! `solve` reports its own duration, which is only part of the story: reading
//! the frame and finding its stars can cost several times what the search does.
//! Optimising without this in front of you means optimising the wrong stage.
//!
//! ```text
//! cargo run --release --features fits --example phases -- <index-dir> <frame.fit>
//! ```

use std::path::Path;
use std::time::Instant;

use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::{HDU, ImageHDU};
use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{ImageQuadOptions, ScaleHint, SolveOptions, build_image_quads, solve};
use lost_in_space::star::{DetectionOptions, ProfileFit, detect_stars_from_fits_image_hdu_with};

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let index_dir = args.next().unwrap();
    let frame = args.next().unwrap();

    let t = Instant::now();
    let index = SkyIndex::open(Path::new(&index_dir))?;
    println!("open index      {:>10.1?}", t.elapsed());

    let t = Instant::now();
    let fits = FsFits::open(Path::new(&frame)).unwrap();
    let raw = fits.primary_hdu().read_image(0).unwrap();
    println!("read fits       {:>10.1?}", t.elapsed());
    drop(raw);

    let t = Instant::now();
    // `PROFILE=moments|circular|full` prices the profile models against the
    // tiered default a solve uses; `SHAPE_SAMPLE=n` sets how many of the
    // brightest get the full fit regardless.
    let profile_named = |name: &str| match name {
        "moments" => ProfileFit::Moments,
        "circular" => ProfileFit::Circular,
        _ => ProfileFit::Full,
    };
    let mut options = match std::env::var("PROFILE") {
        Ok(name) => DetectionOptions {
            profile: profile_named(&name),
            ..DetectionOptions::fast()
        },
        Err(_) => DetectionOptions::for_solving(),
    };
    if let Ok(sample) = std::env::var("SHAPE_SAMPLE") {
        options.shape_sample = sample.parse().ok();
    }
    let detected = detect_stars_from_fits_image_hdu_with(fits.primary_hdu(), options)?;
    println!(
        "detect stars    {:>10.1?}  ({} stars)",
        t.elapsed(),
        detected.centroids.len()
    );
    // The frame's shape, from whichever stars had theirs measured: a check
    // that a smaller `SHAPE_SAMPLE` still sees what a larger one did.
    let shaped: Vec<&lost_in_space::primitives::Centroid> = detected
        .centroids
        .iter()
        .filter(|c| c.elongation != 1.0 || c.position_angle != 0.0)
        .collect();
    if !shaped.is_empty() {
        let mean = |f: fn(&lost_in_space::primitives::Centroid) -> f64| {
            shaped.iter().map(|c| f(c)).sum::<f64>() / shaped.len() as f64
        };
        println!(
            "  shape: elongation {:.3}, angle {:.1} deg, over {} stars",
            mean(|c| c.elongation),
            mean(|c| c.position_angle).to_degrees(),
            shaped.len()
        );
    }

    let t = Instant::now();
    let quads = build_image_quads(
        &detected.centroids,
        detected.image_width,
        detected.image_height,
        &ImageQuadOptions::default(),
    );
    println!(
        "build quads     {:>10.1?}  ({} quads)",
        t.elapsed(),
        quads.len()
    );

    // `NO_HINT=1` solves fully blind, ignoring the optics in the header.
    let header = fits.primary_hdu().header();
    let hint = if std::env::var("NO_HINT").is_ok() {
        None
    } else {
        Some(ScaleHint::from_optics(
            header.focal_length().unwrap(),
            header.pixel_size_x_with_binning_in_microns().unwrap(),
            0.2,
        ))
    };

    let t = Instant::now();
    let solution = solve(
        &index,
        &detected,
        &SolveOptions {
            scale_hint: hint,
            ..Default::default()
        },
    )?;
    println!(
        "solve total     {:>10.1?}  ({} quads tried)",
        t.elapsed(),
        solution.quads_tried
    );
    println!(
        "  -> {:.4} {:.4}  rms {:.3}\"",
        solution.ra_degrees, solution.dec_degrees, solution.rms_arcsec
    );
    Ok(())
}
