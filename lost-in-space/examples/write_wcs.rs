//! Solves a FITS frame and writes its WCS out.
//!
//! ```text
//! cargo run --release --features fits --example write_wcs -- \
//!     frame.fit ~/.cache/lost-in-space/index-g14 frame.wcs
//! ```

use std::path::PathBuf;

use fits_io::Fits;
use fits_io::fs::FsFits;
use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{ScaleHint, SolveOptions, solve};
use lost_in_space::star::detect_stars_from_fits_image_hdu;

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let frame = PathBuf::from(
        args.next()
            .expect("usage: write_wcs <frame.fit> <index-dir>"),
    );
    let index_dir = PathBuf::from(args.next().expect("index directory"));
    let out = args.next().map(PathBuf::from);

    let index = SkyIndex::open(&index_dir)?;
    let fits = FsFits::open(&frame).map_err(lost_in_space::Error::FitsIoError)?;

    let hint = {
        use fits_io::hdu::HDU;
        let header = fits.primary_hdu().header();
        match (
            header.focal_length(),
            header.pixel_size_x_with_binning_in_microns(),
        ) {
            (Some(focal), Some(pixel)) => Some(ScaleHint::from_optics(focal, pixel, 0.2)),
            _ => None,
        }
    };

    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
    let (width, height) = (detected.image_width, detected.image_height);
    let solution = solve(
        &index,
        &detected,
        &SolveOptions {
            scale_hint: hint,
            ..Default::default()
        },
    )?;

    let header = solution.to_fits(width, height).expect("non-degenerate wcs");
    print!("{header}");

    if let Some(path) = out {
        header.write_sidecar(&path)?;
        eprintln!("wrote {}", path.display());
    }
    Ok(())
}
