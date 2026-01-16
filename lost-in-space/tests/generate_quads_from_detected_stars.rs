use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::ImageHDU;
use lost_in_space::quad::generate_quads_from_detected_stars;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

#[test]
fn generate_quads_from_detected_stars_should_work() {
    let fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test01.fit").as_ref()).unwrap();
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
