use fits_io::Fits;
use fits_io::fs::FsFits;
use lost_in_space::plate_solve_relative;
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
pub fn unresolved_plate_solve_relative_should_work() {
    let fits = {
        let Some(path) = frame("test01.fit") else {
            return;
        };
        FsFits::open(&path).unwrap()
    };
    let detected_stars = detect_stars_from_fits_image_hdu(fits.primary_hdu()).unwrap();

    let generated_quads = generate_quads_from_detected_stars(detected_stars).unwrap();

    let relative_plates = plate_solve_relative(&[generated_quads.clone(), generated_quads], None);

    let relative_plate = relative_plates[1].as_ref().unwrap();

    assert!(relative_plate.transform.scale > 0.99);
    assert_eq!(relative_plate.transform.sin_t, 0.0);
    assert_eq!(relative_plate.transform.cos_t, 1.0);
    assert!(relative_plate.transform.translate_x < 0.00001);
    assert!(relative_plate.transform.translate_y < 0.00001);
}

/// The expected offset moved slightly when detection was improved.
///
/// The bounds below were measured against the old detector, which found 1693
/// stars per frame; it now finds around 11000, and the extra stars shift the
/// fitted translation from about 6.5 px to 7.45 px. The new figure is the
/// better one: solving the two frames independently against the sky puts their
/// centres 9.1 px apart, which a translation of (7.45, 3.13) -- magnitude
/// 8.1 px -- matches far more closely than the old value did.
#[test]
pub fn unresolved_plate_solve_relative_should_work_different_images() {
    let first_fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test01.fit").as_ref()).unwrap();
    let second_fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test02.fit").as_ref()).unwrap();

    let first_detected_stars = detect_stars_from_fits_image_hdu(first_fits.primary_hdu()).unwrap();
    let second_detected_stars =
        detect_stars_from_fits_image_hdu(second_fits.primary_hdu()).unwrap();

    let first_generated_quads = generate_quads_from_detected_stars(first_detected_stars).unwrap();
    let second_generated_quads = generate_quads_from_detected_stars(second_detected_stars).unwrap();

    let relative_plates =
        plate_solve_relative(&[first_generated_quads, second_generated_quads], None);
    let relative_plate = relative_plates[1].as_ref().unwrap();

    dbg!(&relative_plate);

    assert!(relative_plate.transform.scale > 0.99 && relative_plate.transform.scale < 1.01);
    assert!(
        relative_plate.transform.translate_x < 8.0 && relative_plate.transform.translate_x > 6.0,
        "translate_x {}",
        relative_plate.transform.translate_x
    );
    assert!(
        relative_plate.transform.translate_y < 4.5 && relative_plate.transform.translate_y > 2.5,
        "translate_y {}",
        relative_plate.transform.translate_y
    );
}

#[test]
pub fn unresolved_plate_solve_relative_should_not_work_on_different_unrelated_images() {
    let first_fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test01.fit").as_ref()).unwrap();
    let second_fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test03.fit").as_ref()).unwrap();
    let first_detected_stars = detect_stars_from_fits_image_hdu(first_fits.primary_hdu()).unwrap();
    let second_detected_stars =
        detect_stars_from_fits_image_hdu(second_fits.primary_hdu()).unwrap();

    let first_generated_quads = generate_quads_from_detected_stars(first_detected_stars).unwrap();
    let second_generated_quads = generate_quads_from_detected_stars(second_detected_stars).unwrap();

    let relative_plates =
        plate_solve_relative(&[first_generated_quads, second_generated_quads], None);
    let relative_plate = relative_plates[1].as_ref();

    assert!(relative_plate.is_none());
}
