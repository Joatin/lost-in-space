use fits_io::Fits;
use fits_io::fs::FsFits;
use lost_in_space::plate_solve_relative;
use lost_in_space::quad::generate_quads_from_detected_stars;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

#[test]
pub fn unresolved_plate_solve_relative_should_work() {
    let fits =
        FsFits::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/test01.fit").as_ref()).unwrap();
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
        relative_plate.transform.translate_x < 7.0 && relative_plate.transform.translate_x > 6.0
    );
    assert!(
        relative_plate.transform.translate_y < 4.1 && relative_plate.transform.translate_y > 3.0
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
