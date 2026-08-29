//! Reads the Gaia FITS asset and reports what it carries.
//!
//! ```text
//! cargo run --release --features fits --example open_gaia_catalog
//! ```

use lost_in_space::catalog::StarCatalog;

fn main() -> lost_in_space::Result<()> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../assets/gaia-dr3-mag-gt-12.fits"
    );
    let catalog = StarCatalog::open_gaia_fits(path.as_ref())?;

    println!("{}: {} stars", catalog.name(), catalog.len());

    let with_colour = catalog
        .stars_iter()
        .filter(|star| star.bp_rp().is_some())
        .count();
    println!("  {with_colour} carry a BP-RP colour");

    if let Some(star) = catalog.star(0) {
        println!(
            "  brightest: G {:.3}, BP {:?}, RP {:?}, BP-RP {:?}",
            star.magnitude,
            star.bp_magnitude,
            star.rp_magnitude,
            star.bp_rp()
        );
    }

    Ok(())
}
