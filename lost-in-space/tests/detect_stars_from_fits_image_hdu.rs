use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::ImageHDU;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

/// The test frames are large exposures kept in the repository but excluded from
/// the published crate, so a test that needs one skips when it is absent.
fn frame(name: &str) -> Option<std::path::PathBuf> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name);
    if path.exists() {
        return Some(path);
    }
    eprintln!("skipping: {} is not in this checkout", path.display());
    None
}

#[test]
pub fn detect_stars_from_fits_image_hdu_should_work() {
    let fits = {
        let Some(path) = frame("test01.fit") else {
            return;
        };
        FsFits::open(&path).unwrap()
    };

    let detected_stars = detect_stars_from_fits_image_hdu(fits.primary_hdu()).unwrap();

    let image = fits
        .primary_hdu()
        .read_image(0)
        .unwrap()
        .unwrap()
        .rgb_image()
        .unwrap();
    detected_stars
        .save_star_plotted_image(
            concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/preview/detect_stars_from_fits_image_hdu_should_work_no_background.png"
            )
            .as_ref(),
            Some(200),
            None,
        )
        .unwrap();
    detected_stars
        .save_star_plotted_image(
            concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/preview/detect_stars_from_fits_image_hdu_should_work_with_background.png"
            )
            .as_ref(),
            Some(200),
            Some(image),
        )
        .unwrap();

    assert!(!detected_stars.centroids.is_empty(), "No stars detected");
}
