//! Breaks a solved frame's residual down by brightness and by position.
//!
//! A single RMS says how well a frame solved but not what is limiting it. The
//! two splits here separate the candidates:
//!
//! * **against brightness** -- centroid noise is photon-limited, so if faint
//!   stars are worse than bright ones the limit is the exposure and the optics,
//!   not the software;
//! * **against distance from the centre** -- an unmodelled optical term grows
//!   outward, so if the outer field is worse the distortion model is too simple.
//!
//! Residuals are also split into components along and across the radius, since
//! a leftover distortion term is radial while guiding error is not.
//!
//! ```text
//! cargo run --release --features fits --example analyse_residuals -- <index-dir> <frame.fit>
//! ```

use std::path::Path;

use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::HDU;
use fits_io::hdu::ImageHDU;
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{ScaleHint, SolveOptions, solve};
use lost_in_space::star::{SATURATION, detect_stars_from_fits_image_hdu};

struct Residual {
    arcsec: f64,
    /// Along the line from the field centre; a leftover optical term is radial.
    radial: f64,
    /// Across it.
    tangential: f64,
    magnitude: f32,
    radius: f64,
    /// Whether this star's core clipped, so the detector had to discard it.
    saturated: bool,
}

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let index_dir = args
        .next()
        .expect("usage: analyse_residuals <index-dir> <frame.fit>");
    let frame = args
        .next()
        .expect("usage: analyse_residuals <index-dir> <frame.fit>");

    let index = SkyIndex::open(Path::new(&index_dir))?;
    let fits = FsFits::open(Path::new(&frame)).unwrap();
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
    let header = fits.primary_hdu().header();

    let hint = match (
        header.focal_length(),
        header.pixel_size_x_with_binning_in_microns(),
    ) {
        (Some(focal), Some(pixel)) => Some(ScaleHint::from_optics(focal, pixel, 0.2)),
        _ => None,
    };

    let mut options = SolveOptions {
        scale_hint: hint,
        ..Default::default()
    };
    if std::env::args().any(|flag| flag == "--include-saturated") {
        options.exclude_saturated_from_fit = false;
    }
    let solution = solve(&index, &detected, &options)?;

    let width = f64::from(detected.image_width);
    let height = f64::from(detected.image_height);
    let (cx, cy) = (width / 2.0, height / 2.0);

    let pixels: Vec<[f64; 2]> = detected
        .centroids
        .iter()
        .map(|c| [c.position.x, c.position.y])
        .collect();
    let tree = ImmutableKdTree::new_from_slice(&pixels);

    // Rebuild the matched set under the final solution.
    let centre = solution.wcs.pixel_to_sky(cx, cy);
    let radius = solution.wcs.field_radius(width, height);
    let scale = solution.pixel_scale_arcsec;

    // The raw frame, to ask of each matched star whether its core clipped.
    // Saturation and brightness are confounded -- bright stars are the ones
    // that clip -- so the question can only be settled by comparing clipped and
    // unclipped stars *of the same magnitude*.
    let raw = fits
        .primary_hdu()
        .read_image(0)
        .expect("image reads")
        .expect("image present")
        .normalized();

    let is_saturated = |x: f64, y: f64| {
        let (cx, cy) = (x.round() as i64, y.round() as i64);
        for dy in -3..=3 {
            for dx in -3..=3 {
                let (px, py) = (cx + dx, cy + dy);
                if px < 0 || py < 0 || px >= i64::from(raw.width()) || py >= i64::from(raw.height())
                {
                    continue;
                }
                if raw.get_pixel(px as u32, py as u32)[0] >= SATURATION {
                    return true;
                }
            }
        }
        false
    };

    let mut residuals = Vec::new();
    index.stars().visit_within(centre, radius, |_, star| {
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

        let measured = pixels[nearest.item as usize];
        let (dx, dy) = (measured[0] - x, measured[1] - y);

        let (from_x, from_y) = (x - cx, y - cy);
        let distance = from_x.hypot(from_y);
        let (unit_x, unit_y) = if distance > 0.0 {
            (from_x / distance, from_y / distance)
        } else {
            (1.0, 0.0)
        };

        residuals.push(Residual {
            arcsec: dx.hypot(dy) * scale,
            radial: (dx * unit_x + dy * unit_y) * scale,
            tangential: (dx * -unit_y + dy * unit_x) * scale,
            magnitude: star.mag,
            radius: distance,
            saturated: is_saturated(measured[0], measured[1]),
        });
        true
    });

    // The solver clips at three sigma before fitting, so an unclipped RMS here
    // would not be the number it reports. Both are shown: the gap between them
    // is how much of the error lives in a few bad matches rather than in the
    // bulk of the stars.
    let unclipped = rms(&residuals);
    let limit = 3.0 * unclipped;
    let kept: Vec<&Residual> = residuals.iter().filter(|r| r.arcsec <= limit).collect();

    println!("{frame}");
    println!(
        "  {} matched, rms {:.3}\" unclipped, {:.3}\" after 3-sigma clipping ({} dropped)",
        residuals.len(),
        unclipped,
        rms_of(&kept),
        residuals.len() - kept.len()
    );
    println!(
        "  median residual {:.3}\"  (robust to outliers entirely)",
        median(&residuals.iter().collect::<Vec<_>>())
    );
    println!(
        "  plate scale {scale:.4}\"/px, distortion up to {:.2} px",
        solution.distortion_peak_pixels
    );

    // ---- against brightness -------------------------------------------
    println!("\n  by catalogue magnitude:");
    println!(
        "    {:>12} {:>7} {:>9} {:>9} {:>10} {:>11}",
        "magnitude", "stars", "median \"", "median px", "radial \"", "tangential \""
    );
    let edges = [0.0f32, 8.0, 9.0, 9.5, 10.0, 10.5, 11.0, 11.5, 99.0];
    for pair in edges.windows(2) {
        let (low, high) = (pair[0], pair[1]);
        let bin: Vec<&Residual> = residuals
            .iter()
            .filter(|r| r.magnitude >= low && r.magnitude < high)
            .collect();
        if bin.len() < 20 {
            continue;
        }
        println!(
            "    {:>5.1} - {:<4.1} {:>7} {:>9.3} {:>9.3} {:>10.3} {:>11.3}",
            low.max(0.0),
            high.min(20.0),
            bin.len(),
            median(&bin),
            median(&bin) / scale,
            median_of(&bin, |r| r.radial),
            median_of(&bin, |r| r.tangential),
        );
    }

    // ---- against position ---------------------------------------------
    println!("\n  by distance from the frame centre:");
    println!(
        "    {:>12} {:>7} {:>9} {:>9} {:>10} {:>11}",
        "radius px", "stars", "median \"", "median px", "radial \"", "tangential \""
    );
    let corner = width.hypot(height) / 2.0;
    for step in 0..6 {
        let low = corner * f64::from(step) / 6.0;
        let high = corner * f64::from(step + 1) / 6.0;
        let bin: Vec<&Residual> = residuals
            .iter()
            .filter(|r| r.radius >= low && r.radius < high)
            .collect();
        if bin.len() < 20 {
            continue;
        }
        println!(
            "    {:>5.0} - {:<5.0} {:>7} {:>9.3} {:>9.3} {:>10.3} {:>11.3}",
            low,
            high,
            bin.len(),
            median(&bin),
            median(&bin) / scale,
            median_of(&bin, |r| r.radial),
            median_of(&bin, |r| r.tangential),
        );
    }

    // ---- the two together --------------------------------------------
    //
    // The single splits are ambiguous on their own: brightness and radius could
    // each be standing in for the other. Crossing them separates the causes. A
    // leftover term in the distortion *mapping* affects every star at a given
    // radius equally, so its rows would be flat across brightness. A biased
    // centroid -- an asymmetric star profile that a symmetric model cannot
    // represent, as coma produces off-axis -- grows with brightness, because
    // more of the faint asymmetric skirt rises above the detection threshold.
    println!("\n  median radial residual, arcsec (rows: radius px, columns: magnitude):");
    let magnitude_edges = [0.0f32, 9.5, 10.5, 11.0, 11.5, 99.0];
    print!("    {:>12}", "");
    for pair in magnitude_edges.windows(2) {
        print!("{:>12}", format!("{:.1}-{:.1}", pair[0], pair[1].min(20.0)));
    }
    println!();

    let corner = width.hypot(height) / 2.0;
    for step in 0..5 {
        let low = corner * f64::from(step) / 5.0;
        let high = corner * f64::from(step + 1) / 5.0;
        print!("    {:>5.0} - {:<5.0}", low, high);
        for pair in magnitude_edges.windows(2) {
            let bin: Vec<&Residual> = residuals
                .iter()
                .filter(|r| {
                    r.radius >= low
                        && r.radius < high
                        && r.magnitude >= pair[0]
                        && r.magnitude < pair[1]
                })
                .collect();
            if bin.len() < 10 {
                print!("{:>12}", "-");
            } else {
                print!(
                    "{:>12}",
                    format!("{:.2} ({})", median_of(&bin, |r| r.radial), bin.len())
                );
            }
        }
        println!();
    }

    // ---- saturation against brightness --------------------------------
    let saturated_count = residuals.iter().filter(|r| r.saturated).count();
    println!(
        "\n  {saturated_count} of {} matched stars have a clipped core",
        residuals.len()
    );

    // The decisive comparison. If clipped stars were the problem, the unclipped
    // ones would be markedly better than the whole population under the same
    // fit. If both are alike, clipping is not what limits the answer.
    for (label, wanted) in [("unclipped", false), ("clipped", true)] {
        let bin: Vec<&Residual> = residuals.iter().filter(|r| r.saturated == wanted).collect();
        if bin.len() < 20 {
            continue;
        }
        println!(
            "    {label:>10}: {:>5} stars, median {:.3}\", rms {:.3}\"",
            bin.len(),
            median(&bin),
            rms_of(&bin)
        );
    }
    println!("\n  median radial residual by magnitude, clipped against not:");
    println!(
        "    {:>12} {:>18} {:>18}",
        "magnitude", "unclipped", "clipped"
    );
    for pair in magnitude_edges.windows(2) {
        let of = |saturated: bool| -> String {
            let bin: Vec<&Residual> = residuals
                .iter()
                .filter(|r| {
                    r.saturated == saturated && r.magnitude >= pair[0] && r.magnitude < pair[1]
                })
                .collect();
            if bin.len() < 8 {
                "-".to_string()
            } else {
                format!("{:.2} ({})", median_of(&bin, |r| r.radial), bin.len())
            }
        };
        let (clean, clipped) = (of(false), of(true));
        if clean == "-" && clipped == "-" {
            continue;
        }
        println!(
            "    {:>5.1} - {:<4.1} {:>18} {:>18}",
            pair[0],
            pair[1].min(20.0),
            clean,
            clipped
        );
    }

    Ok(())
}

fn rms(residuals: &[Residual]) -> f64 {
    let refs: Vec<&Residual> = residuals.iter().collect();
    rms_of(&refs)
}

fn rms_of(residuals: &[&Residual]) -> f64 {
    if residuals.is_empty() {
        return 0.0;
    }
    (residuals.iter().map(|r| r.arcsec * r.arcsec).sum::<f64>() / residuals.len() as f64).sqrt()
}

fn median(residuals: &[&Residual]) -> f64 {
    median_of(residuals, |r| r.arcsec)
}

/// The median of some quantity over a bin.
///
/// Used throughout instead of the mean: a handful of mismatched stars carry
/// residuals many times the typical one, and an average of those describes the
/// mismatches rather than the optics.
fn median_of(residuals: &[&Residual], pick: impl Fn(&Residual) -> f64) -> f64 {
    if residuals.is_empty() {
        return 0.0;
    }
    let mut values: Vec<f64> = residuals.iter().map(|r| pick(r)).collect();
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}
