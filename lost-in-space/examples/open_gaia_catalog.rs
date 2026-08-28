use lost_in_space::catalog::StarCatalog;

fn main() -> lost_in_space::Result<()> {
    let star_catalog = StarCatalog::open_gaia_fits(
        concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../assets/gaia-dr3-mag-gt-12.fits"
        )
        .as_ref(),
    )?;

    let _star = star_catalog.star(0);

    Ok(())
}
