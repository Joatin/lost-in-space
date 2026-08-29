use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::ImageHDU;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

#[test]
pub fn detect_stars_from_fits_image_hdu_should_work() {
    let fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test01.fit").as_ref()).unwrap();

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
