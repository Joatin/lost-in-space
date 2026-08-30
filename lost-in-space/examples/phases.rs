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
    // `PROFILE=moments|circular|full` prices the profile models against each other.
    let profile = match std::env::var("PROFILE").as_deref() {
        Ok("moments") => ProfileFit::Moments,
        Ok("circular") => ProfileFit::Circular,
        _ => ProfileFit::Full,
    };
    let detected =
        detect_stars_from_fits_image_hdu_with(fits.primary_hdu(), DetectionOptions { profile })?;
    {
        use lost_in_space::star::{N, T_C, T_E, T_G, T_M, T_U};
        use std::sync::atomic::Ordering::Relaxed;
        let ms = |v: u64| v as f64 / 1e6;
        eprintln!(
            "  fits over {} stars (CPU ms across all threads):\n    gaussian {:.0}\n    elliptical {:.0}\n    moffat {:.0}\n    colour {:.0}\n    uncertainty {:.0}",
            N.load(Relaxed),
            ms(T_G.load(Relaxed)),
            ms(T_E.load(Relaxed)),
            ms(T_M.load(Relaxed)),
            ms(T_C.load(Relaxed)),
            ms(T_U.load(Relaxed)),
        );
    }
    println!(
        "detect stars    {:>10.1?}  ({} stars)",
        t.elapsed(),
        detected.centroids.len()
    );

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

    let header = fits.primary_hdu().header();
    let hint = Some(ScaleHint::from_optics(
        header.focal_length().unwrap(),
        header.pixel_size_x_with_binning_in_microns().unwrap(),
        0.2,
    ));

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
