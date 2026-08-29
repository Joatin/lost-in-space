use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::ImageHDU;
use lost_in_space::quad::generate_quads_from_detected_stars;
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
fn generate_quads_from_detected_stars_should_work() {
    let fits = {
        let Some(path) = frame("test01.fit") else {
            return;
        };
        FsFits::open(&path).unwrap()
    };
    let detected_stars = detect_stars_from_fits_image_hdu(fits.primary_hdu()).unwrap();

    let plate = generate_quads_from_detected_stars(detected_stars).unwrap();

    let image = fits
        .primary_hdu()
        .read_image(0)
        .unwrap()
        .unwrap()
        .rgb_image()
        .unwrap();
    plate.save_quad_plotted_image(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/preview/generate_quads_from_detected_stars_should_work_work_no_background.png").as_ref(), None).unwrap();
    plate
        .save_quad_plotted_image(
            concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/preview/generate_quads_from_detected_stars_should_work_with_background.png"
            )
            .as_ref(),
            Some(image),
        )
        .unwrap();
}
