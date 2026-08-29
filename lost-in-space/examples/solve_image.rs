//! Solves a FITS frame against a sky index and prints where it points.
//!
//! ```text
//! cargo run --release --features fits --example solve_image -- <index-dir> <frame.fit>
//! ```

use std::path::Path;
use std::time::Instant;

use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::HDU;
use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{ScaleHint, SolveOptions, solve};
use lost_in_space::star::detect_stars_from_fits_image_hdu;

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let index_dir = args
        .next()
        .expect("usage: solve_image <index-dir> <frame.fit> [--hint]");
    let frame = args
        .next()
        .expect("usage: solve_image <index-dir> <frame.fit> [--hint]");
    let rest: Vec<String> = args.collect();
    let use_hint = rest.iter().any(|flag| flag == "--hint");
    let distortion_order = rest
        .iter()
        .position(|flag| flag == "--order")
        .and_then(|at| rest.get(at + 1))
        .and_then(|value| value.parse().ok())
        .unwrap_or(3usize);
    // Left unset unless asked for, so the library's own default applies.
    let distortion_iterations: Option<usize> = rest
        .iter()
        .position(|flag| flag == "--iters")
        .and_then(|at| rest.get(at + 1))
        .and_then(|value| value.parse().ok());

    let index = SkyIndex::open(Path::new(&index_dir))?;
    let fits = FsFits::open(Path::new(&frame)).unwrap();

    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
    let header = fits.primary_hdu().header();

    let scale_hint = use_hint
        .then(|| {
            Some(ScaleHint::from_optics(
                header.focal_length()?,
                header.pixel_size_x_with_binning_in_microns()?,
                0.2,
            ))
        })
        .flatten();

    println!(
        "{frame}: {}x{} px, {} stars detected",
        detected.image_width,
        detected.image_height,
        detected.centroids.len()
    );

    {
        // Star shape, as the profile fit measured it. A frame whose stars share
        // an elongation and an angle was trailed during the exposure.
        let mut elongation: Vec<f64> = detected.centroids.iter().map(|c| c.elongation).collect();
        let mut fwhm: Vec<f64> = detected.centroids.iter().map(|c| c.fwhm).collect();
        elongation.sort_by(f64::total_cmp);
        fwhm.sort_by(f64::total_cmp);
        let median = |v: &Vec<f64>| v[v.len() / 2];

        // Position angles are directions, not numbers: averaging them directly
        // would put a star at 179 degrees and one at 1 degree in the middle,
        // which is exactly wrong. Doubling the angle before averaging as a
        // vector handles the wrap.
        let (mut sin, mut cos) = (0.0, 0.0);
        for centroid in &detected.centroids {
            sin += (2.0 * centroid.position_angle).sin();
            cos += (2.0 * centroid.position_angle).cos();
        }
        let concentration = sin.hypot(cos) / detected.centroids.len() as f64;
        let mean_angle = 0.5 * sin.atan2(cos).rem_euclid(2.0 * std::f64::consts::PI);

        println!(
            "  star shape    fwhm {:.2} px, elongation {:.3}, trailed toward {:.0}deg \
(alignment {:.2})",
            median(&fwhm),
            median(&elongation),
            mean_angle.to_degrees(),
            concentration
        );
    }

    let mut options = SolveOptions {
        scale_hint,
        distortion_order,
        ..Default::default()
    };
    if let Some(iterations) = distortion_iterations {
        options.distortion_iterations = iterations;
    }
    if rest.iter().any(|flag| flag == "--include-saturated") {
        options.exclude_saturated_from_fit = false;
    }

    let started = Instant::now();
    let solution = solve(&index, &detected, &options)?;
    let elapsed = started.elapsed();

    println!("solved in {elapsed:.1?}");
    println!(
        "  centre        {:.5}  {:.5}",
        solution.ra_degrees, solution.dec_degrees
    );
    if let (Some(ra), Some(dec)) = (header.ra(), header.dec()) {
        let to_vec = |ra: f64, dec: f64| {
            let (ra, dec) = (ra.to_radians(), dec.to_radians());
            [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()]
        };
        let offset = realpix::angular_distance(solution.centre, to_vec(ra, dec)).to_degrees();
        println!(
            "  mount said    {ra:.5}  {dec:.5}  ({:.3} deg away)",
            offset
        );
    }
    println!(
        "  field         {:.3} x {:.3} deg",
        solution.field_width_degrees, solution.field_height_degrees
    );
    println!(
        "  plate scale   {:.4} arcsec/px",
        solution.pixel_scale_arcsec
    );
    println!("  roll          {:.3} deg", solution.roll_degrees);
    println!("  mirrored      {}", solution.mirrored);

    // Colour comes from the index, so it is here for every matched star.
    let coloured: Vec<f32> = solution
        .matched
        .iter()
        .filter_map(|star| star.colour)
        .collect();
    if !coloured.is_empty() {
        let mean = coloured.iter().sum::<f32>() / coloured.len() as f32;
        let bluest = coloured.iter().cloned().fold(f32::INFINITY, f32::min);
        let reddest = coloured.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
        println!(
            "  colour        {} of {} matched carry BP-RP; mean {:.2}, {:.2} to {:.2}",
            coloured.len(),
            solution.matched.len(),
            mean,
            bluest,
            reddest
        );
    }
    println!(
        "  matched       {} stars ({:.2} expected by chance)",
        solution.matched_stars, solution.expected_by_chance
    );
    println!(
        "  residual      {:.3} arcsec rms over {} fitted stars  (was {:.3} before distortion)",
        solution.rms_arcsec, solution.fitted_stars, solution.rms_before_distortion_arcsec
    );
    match &solution.distortion {
        Some(model) => println!(
            "  distortion    order {}, up to {:.2} px at the frame edge",
            model.order(),
            solution.distortion_peak_pixels
        ),
        None => println!("  distortion    not modelled"),
    }
    println!(
        "  found via     layer {}, after {} candidate quads",
        solution.layer_depth, solution.quads_tried
    );

    Ok(())
}
