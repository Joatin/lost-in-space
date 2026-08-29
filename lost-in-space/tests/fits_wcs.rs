//! Checks the FITS keywords a solution writes out against the FITS standard.
//!
//! The evaluator below is deliberately not the one in the crate. It follows
//! Calabretta & Greisen's spherical formulation -- native longitude and
//! latitude, then a rotation onto the celestial pole -- where [`Wcs`] works in
//! vectors and an orthonormal tangent basis. Two routes to the same place, so
//! agreement between them is evidence rather than a tautology.

use lost_in_space::solve::{Distortion, FitsWcs, Wcs};

/// Evaluates a FITS TAN (with SIP) header the way the standard says to.
fn fits_pixel_to_sky(header: &FitsWcs, x: f64, y: f64) -> (f64, f64) {
    // FITS counts the first pixel as one.
    let mut u = x + 1.0 - header.reference_pixel[0];
    let mut v = y + 1.0 - header.reference_pixel[1];

    if let Some((_, a, b)) = &header.sip {
        let (base_u, base_v) = (u, v);
        for ((p, q), coefficient) in a {
            u += coefficient * base_u.powi(*p as i32) * base_v.powi(*q as i32);
        }
        for ((p, q), coefficient) in b {
            v += coefficient * base_u.powi(*p as i32) * base_v.powi(*q as i32);
        }
    }

    // Intermediate world coordinates, in degrees.
    let plane_x = header.cd[0][0] * u + header.cd[0][1] * v;
    let plane_y = header.cd[1][0] * u + header.cd[1][1] * v;

    // Native spherical coordinates of the gnomonic projection.
    let radius = plane_x.hypot(plane_y);
    let phi = plane_x.atan2(-plane_y);
    let theta = (180.0 / std::f64::consts::PI).atan2(radius);

    // Rotate the native frame onto the celestial one. LONPOLE is 180 degrees,
    // its default for a tangent projection, which is what folds into the signs
    // below.
    let (ra0, dec0) = (
        header.reference_sky[0].to_radians(),
        header.reference_sky[1].to_radians(),
    );
    let (sin_theta, cos_theta) = theta.sin_cos();
    let (sin_phi, cos_phi) = phi.sin_cos();
    let (sin_dec0, cos_dec0) = dec0.sin_cos();

    let dec = (sin_theta * sin_dec0 - cos_theta * cos_dec0 * cos_phi).asin();
    let ra =
        ra0 + (cos_theta * sin_phi).atan2(sin_theta * cos_dec0 + cos_theta * sin_dec0 * cos_phi);

    (ra.to_degrees().rem_euclid(360.0), dec.to_degrees())
}

fn direction(ra_degrees: f64, dec_degrees: f64) -> [f64; 3] {
    let (ra, dec) = (ra_degrees.to_radians(), dec_degrees.to_radians());
    [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()]
}

/// Arcseconds between two sky positions.
///
/// Via the chord rather than `acos` of the dot product. The two agree in
/// theory; in practice `acos` next to zero loses half its digits, which here
/// would be a floor of some milliarcseconds -- larger than the disagreements
/// these tests are trying to see.
fn separation(a: (f64, f64), b: (f64, f64)) -> f64 {
    let (u, v) = (direction(a.0, a.1), direction(b.0, b.1));
    let chord = ((u[0] - v[0]).powi(2) + (u[1] - v[1]).powi(2) + (u[2] - v[2]).powi(2)).sqrt();
    2.0 * (chord / 2.0).clamp(-1.0, 1.0).asin().to_degrees() * 3600.0
}

/// A WCS pointing at `(ra, dec)`, turned by `roll`, at 2 arcseconds a pixel.
fn wcs_at(ra: f64, dec: f64, roll_degrees: f64) -> Wcs {
    let scale = (2.0 / 3600.0f64).to_radians();
    let (sin, cos) = roll_degrees.to_radians().sin_cos();
    // Anchored so the tangent point lands on pixel (1000, 800).
    let (ax, bx) = (scale * cos, -scale * sin);
    let (ay, by) = (scale * sin, scale * cos);
    Wcs::new(
        direction(ra, dec),
        [ax, bx, -(ax * 1000.0 + bx * 800.0)],
        [ay, by, -(ay * 1000.0 + by * 800.0)],
    )
    .expect("well-formed wcs")
}

/// The largest disagreement between the header and the WCS it came from.
fn worst_disagreement(wcs: &Wcs) -> f64 {
    let header = wcs.to_fits().expect("header builds");
    let mut worst: f64 = 0.0;
    for i in 0..15 {
        for j in 0..15 {
            let (x, y) = (i as f64 * 140.0, j as f64 * 110.0);
            let ours = wcs.pixel_to_sky(x, y);
            let ours = (
                ours[1].atan2(ours[0]).to_degrees().rem_euclid(360.0),
                ours[2].clamp(-1.0, 1.0).asin().to_degrees(),
            );
            worst = worst.max(separation(ours, fits_pixel_to_sky(&header, x, y)));
        }
    }
    worst
}

#[test]
fn the_header_says_what_the_wcs_says() {
    for (ra, dec) in [(0.0, 0.0), (123.4, -27.0), (300.0, 45.0), (80.0, 33.9)] {
        for roll in [0.0, 37.0, 180.0, -95.0] {
            let worst = worst_disagreement(&wcs_at(ra, dec, roll));
            assert!(
                worst < 1e-6,
                "({ra}, {dec}) rolled {roll}: header differs by {worst}\""
            );
        }
    }
}

/// `Wcs` measures its tangent plane against a basis that stops being east and
/// north above about 64 degrees of declination. A header that copies the affine
/// map across without rotating into east/north is self-consistent and wrong on
/// the sky, and only a field near a pole shows it up.
#[test]
fn a_field_near_the_pole_is_not_turned_the_wrong_way() {
    for dec in [63.0, 65.0, 80.0, 89.5, -89.5, -80.0, -65.0] {
        for ra in [0.0, 90.0, 217.0] {
            let worst = worst_disagreement(&wcs_at(ra, dec, 20.0));
            assert!(
                worst < 1e-6,
                "at dec {dec}, ra {ra}: header differs by {worst}\""
            );
        }
    }
}

#[test]
fn the_pole_itself_is_expressible() {
    for dec in [90.0, -90.0] {
        let worst = worst_disagreement(&wcs_at(0.0, dec, 0.0));
        assert!(worst < 1e-6, "at dec {dec}: header differs by {worst}\"");
    }
}

/// Builds a distortion whose polynomial is centred on `reference`.
fn distortion_centred_on(reference: [f64; 2]) -> Distortion {
    let samples: Vec<(f64, f64, f64, f64)> = (0..40)
        .flat_map(|i| (0..40).map(move |j| (i as f64 * 50.0, j as f64 * 40.0)))
        .map(|(x, y)| {
            let (u, v) = ((x - reference[0]) / 1000.0, (y - reference[1]) / 1000.0);
            // A plausible barrel-ish field, a pixel or two at the edges.
            let dx = 1.7 * u * u - 0.9 * u * v + 0.4 * v * v + 0.3 * u * u * u;
            let dy = -1.2 * u * u + 0.6 * u * v - 1.5 * v * v - 0.2 * v * v * v;
            (x, y, x + dx, y + dy)
        })
        .collect();
    Distortion::fit(&samples, 3, reference, 1000.0).expect("distortion fits")
}

#[test]
fn sip_terms_reproduce_the_distortion() {
    // The solver centres the distortion on the same pixel the tangent point
    // lands on, which is the case that needs no re-expansion.
    let wcs = wcs_at(200.0, 12.0, 15.0).with_distortion(distortion_centred_on([1000.0, 800.0]));
    let header = wcs.to_fits().expect("header builds");
    assert!(
        header.sip.is_some(),
        "a distortion should produce SIP terms"
    );

    let worst = worst_disagreement(&wcs);
    assert!(worst < 1e-6, "SIP header differs by {worst}\"");
}

/// SIP insists the polynomial be centred on `CRPIX`. When it is not, the
/// coefficients have to be re-expanded about it, which the header does with an
/// exact binomial shift rather than an approximation.
#[test]
fn sip_terms_survive_a_reference_that_is_not_crpix() {
    let wcs = wcs_at(200.0, 12.0, 15.0).with_distortion(distortion_centred_on([1500.0, 1200.0]));
    let header = wcs.to_fits().expect("header builds");

    let (_, a, _) = header.sip.as_ref().expect("SIP terms");
    assert!(
        a.iter().any(|((p, q), _)| p + q < 2),
        "shifting the centre should have produced low-order terms"
    );

    let worst = worst_disagreement(&wcs);
    assert!(worst < 1e-6, "re-expanded SIP header differs by {worst}\"");
}

#[test]
fn a_field_at_two_arcseconds_a_pixel_says_so() {
    let header = wcs_at(45.0, 20.0, 0.0).to_fits().expect("header builds");
    let determinant = header.cd[0][0] * header.cd[1][1] - header.cd[0][1] * header.cd[1][0];
    let arcsec = determinant.abs().sqrt() * 3600.0;
    assert!(
        (arcsec - 2.0).abs() < 1e-9,
        "pixel scale reads as {arcsec}\""
    );
}

#[test]
fn every_card_is_eighty_columns() {
    let header = wcs_at(45.0, 20.0, 30.0)
        .with_distortion(distortion_centred_on([1000.0, 800.0]))
        .to_fits()
        .expect("header builds")
        .with_image_size(4000, 3000)
        .with_residual_arcsec(0.42)
        .with_history("a line of provenance");

    for card in header.cards() {
        let rendered = card.to_card_string();
        assert_eq!(
            rendered.len(),
            80,
            "card {:?} is not 80 columns",
            card.keyword
        );
        assert!(
            card.keyword.len() <= 8,
            "keyword {:?} is longer than eight characters",
            card.keyword
        );
        assert!(rendered.is_ascii(), "card {:?} is not ASCII", card.keyword);
    }
}

/// FITS reads its structural keywords as integers, and a reader handed `2.0`
/// where it wants `2` gives up rather than rounding.
#[test]
fn structural_keywords_are_integers() {
    let header = wcs_at(45.0, 20.0, 0.0)
        .with_distortion(distortion_centred_on([1000.0, 800.0]))
        .to_fits()
        .expect("header builds")
        .with_image_size(4000, 3000);

    for card in header.cards() {
        if ["WCSAXES", "A_ORDER", "B_ORDER", "IMAGEW", "IMAGEH"].contains(&card.keyword.as_str()) {
            assert!(
                !card.value.contains('.'),
                "{} should be an integer, is {:?}",
                card.keyword,
                card.value
            );
        }
    }
}

#[test]
fn the_sidecar_is_a_whole_number_of_fits_blocks() {
    let bytes = wcs_at(45.0, 20.0, 0.0)
        .to_fits()
        .expect("header builds")
        .sidecar_bytes();

    assert_eq!(bytes.len() % 2880, 0, "not a whole number of blocks");
    assert!(bytes.starts_with(b"SIMPLE  =                    T"));
    let text = String::from_utf8(bytes).expect("ASCII");
    assert!(text.contains("END     "), "no END card");
    assert!(text.contains("'RA---TAN'"), "no CTYPE1 in the sidecar");
}

/// `AP`/`BP` take an undistorted pixel back to a measured one. They are a fit
/// rather than a rearrangement -- the inverse of a polynomial is not one -- so
/// what matters is how closely they undo the forward terms over the frame.
#[test]
fn the_inverse_sip_terms_undo_the_forward_ones() {
    let header = wcs_at(200.0, 12.0, 15.0)
        .with_distortion(distortion_centred_on([1000.0, 800.0]))
        .to_fits()
        .expect("header builds")
        .with_inverse_sip(2000, 1600);

    let (_, ap, bp) = header.inverse_sip.as_ref().expect("inverse terms");
    assert!(!ap.is_empty() && !bp.is_empty());
    assert!(
        ap.iter().any(|((p, q), _)| p + q < 2),
        "the inverse should carry its constant and linear parts"
    );

    let error = header.inverse_sip_error(2000, 1600);
    assert!(error < 0.01, "the inverse is out by {error} pixels");
}

#[test]
fn a_frame_with_no_distortion_has_no_inverse_terms() {
    let header = wcs_at(200.0, 12.0, 0.0)
        .to_fits()
        .expect("header builds")
        .with_inverse_sip(2000, 1600);
    assert!(header.inverse_sip.is_none());
    assert_eq!(header.inverse_sip_error(2000, 1600), 0.0);
}

#[test]
fn the_inverse_cards_are_well_formed() {
    let header = wcs_at(200.0, 12.0, 15.0)
        .with_distortion(distortion_centred_on([1000.0, 800.0]))
        .to_fits()
        .expect("header builds")
        .with_inverse_sip(2000, 1600);

    let keywords: Vec<String> = header.cards().iter().map(|c| c.keyword.clone()).collect();
    assert!(keywords.contains(&"AP_ORDER".to_string()));
    assert!(keywords.contains(&"BP_ORDER".to_string()));
    for card in header.cards() {
        assert_eq!(card.to_card_string().len(), 80, "{}", card.keyword);
        assert!(card.keyword.len() <= 8, "{} is too long", card.keyword);
    }
}

/// A minimal FITS file: `cards` in the primary header, then `data` bytes.
fn synthetic_fits(cards: &[&str], data: &[u8]) -> Vec<u8> {
    let mut header = String::new();
    for card in cards {
        header.push_str(&format!("{card:<80}"));
    }
    header.push_str(&format!("{:<80}", "END"));
    header.push_str(&" ".repeat((2880 - header.len() % 2880) % 2880));

    let mut bytes = header.into_bytes();
    bytes.extend_from_slice(data);
    bytes.extend(std::iter::repeat_n(0u8, (2880 - data.len() % 2880) % 2880));
    bytes
}

fn solved_header() -> FitsWcs {
    wcs_at(200.0, 12.0, 15.0)
        .with_distortion(distortion_centred_on([1000.0, 800.0]))
        .to_fits()
        .expect("header builds")
        .with_image_size(2000, 1600)
        .with_inverse_sip(2000, 1600)
}

fn cards_of(bytes: &[u8]) -> Vec<String> {
    let text = String::from_utf8(bytes.to_vec()).expect("ASCII header");
    let mut cards = Vec::new();
    for start in (0..text.len()).step_by(80) {
        let card = &text[start..start + 80];
        if card.starts_with("END     ") {
            break;
        }
        cards.push(card.to_string());
    }
    cards
}

fn keyword_of(card: &str) -> &str {
    card[..8].trim_end()
}

#[test]
fn embedding_leaves_the_image_data_alone() {
    let data: Vec<u8> = (0..5000u32).map(|value| (value % 251) as u8).collect();
    let source = synthetic_fits(
        &[
            "SIMPLE  =                    T",
            "BITPIX  =                    8",
            "NAXIS   =                    2",
            "NAXIS1  =                  100",
            "NAXIS2  =                   50",
        ],
        &data,
    );

    let updated = solved_header()
        .insert_into_fits_bytes(&source)
        .expect("insertion succeeds");

    assert_eq!(updated.len() % 2880, 0, "not a whole number of blocks");
    // The data begins in the block after the one holding END, wherever the
    // added keywords have pushed that to.
    let end_at = (0..updated.len())
        .step_by(80)
        .find(|start| updated[*start..*start + 8] == *b"END     ")
        .expect("END card");
    let payload = &updated[(end_at / 2880 + 1) * 2880..];
    assert!(
        payload.starts_with(&data),
        "the image data did not survive the rewrite"
    );
}

/// A stale keyword left behind would be read alongside the new solution and
/// contradict it, which is worse than either alone.
#[test]
fn embedding_clears_out_a_previous_solution() {
    let source = synthetic_fits(
        &[
            "SIMPLE  =                    T",
            "BITPIX  =                    8",
            "NAXIS   =                    0",
            "CTYPE1  = 'RA---TAN'",
            "CRVAL1  =                 12.5",
            "CRVAL2  =                 -3.5",
            "CRPIX1  =                500.0",
            "CDELT1  =              -0.0003",
            "CROTA2  =                 17.0",
            "PC1_1   =                  1.0",
            "A_ORDER =                    2",
            "A_2_0   =             1.23E-06",
            "EQUINOX =               2000.0",
            "INSTRUME= 'Some Camera'",
            "OBJECT  = 'M42'",
        ],
        &[],
    );

    let updated = solved_header()
        .insert_into_fits_bytes(&source)
        .expect("insertion succeeds");
    let cards = cards_of(&updated);
    let keywords: Vec<&str> = cards.iter().map(|card| keyword_of(card)).collect();

    for stale in ["CDELT1", "CROTA2", "PC1_1", "EQUINOX"] {
        assert!(!keywords.contains(&stale), "{stale} was left behind");
    }
    // The old second-order fit must not linger beside a new third-order one.
    assert_eq!(
        keywords.iter().filter(|k| **k == "A_ORDER").count(),
        1,
        "A_ORDER appears more than once"
    );
    assert!(
        !cards.iter().any(|card| card.contains("1.23E-06")),
        "an old SIP coefficient survived"
    );
    assert!(
        !cards.iter().any(|card| card.contains("12.5")),
        "the old CRVAL1 survived"
    );

    // Everything that was not about pointing stays exactly as it was.
    for kept in ["INSTRUME", "OBJECT", "SIMPLE", "BITPIX", "NAXIS"] {
        assert!(keywords.contains(&kept), "{kept} was lost");
    }
    assert_eq!(
        keywords.iter().filter(|k| **k == "CRVAL1").count(),
        1,
        "CRVAL1 appears more than once"
    );
}

#[test]
fn embedding_keeps_the_frames_own_observation_time() {
    let source = synthetic_fits(
        &[
            "SIMPLE  =                    T",
            "BITPIX  =                    8",
            "NAXIS   =                    0",
            "DATE-OBS= '2025-11-17T17:51:27.733376'",
        ],
        &[],
    );

    let updated = solved_header()
        .with_date_obs("2020-01-01T00:00:00.000")
        .insert_into_fits_bytes(&source)
        .expect("insertion succeeds");
    let cards = cards_of(&updated);

    assert_eq!(
        cards
            .iter()
            .filter(|card| keyword_of(card) == "DATE-OBS")
            .count(),
        1,
        "DATE-OBS was duplicated"
    );
    assert!(
        cards.iter().any(|card| card.contains("733376")),
        "the frame's own DATE-OBS was overwritten"
    );
}

/// A frame with a date but no modified Julian date should gain the one it
/// lacks, rather than being skipped because the other was there.
#[test]
fn embedding_adds_a_missing_julian_date() {
    let source = synthetic_fits(
        &[
            "SIMPLE  =                    T",
            "BITPIX  =                    8",
            "NAXIS   =                    0",
            "DATE-OBS= '2025-11-17T17:51:27.733376'",
        ],
        &[],
    );

    let updated = solved_header()
        .with_date_obs("2020-01-01T00:00:00.000")
        .with_mjd_obs(60996.744)
        .insert_into_fits_bytes(&source)
        .expect("insertion succeeds");

    assert!(
        cards_of(&updated)
            .iter()
            .any(|card| keyword_of(card) == "MJD-OBS"),
        "MJD-OBS was not added"
    );
}

#[test]
fn something_that_is_not_a_fits_file_is_refused() {
    assert!(
        solved_header()
            .insert_into_fits_bytes(b"not a fits file")
            .is_err()
    );
    // Well-formed enough to start, but with no END card to find.
    let truncated = vec![b' '; 2880 * 2];
    let mut truncated = truncated;
    truncated[..6].copy_from_slice(b"SIMPLE");
    assert!(solved_header().insert_into_fits_bytes(&truncated).is_err());
}

#[test]
fn embedding_writes_the_frame_atomically() {
    let directory = std::env::temp_dir().join("lost-in-space-embed-test");
    std::fs::create_dir_all(&directory).expect("temp directory");
    let frame = directory.join("frame.fit");

    let source = synthetic_fits(
        &[
            "SIMPLE  =                    T",
            "BITPIX  =                    8",
            "NAXIS   =                    0",
            "OBJECT  = 'M42'",
        ],
        &[],
    );
    std::fs::write(&frame, &source).expect("frame written");

    // Source and destination the same file: the frame is rewritten in place.
    solved_header()
        .insert_into_fits(&frame, &frame)
        .expect("insertion succeeds");

    let updated = std::fs::read(&frame).expect("frame reads back");
    let keywords: Vec<String> = cards_of(&updated)
        .iter()
        .map(|card| keyword_of(card).to_string())
        .collect();
    assert!(keywords.contains(&"CRVAL1".to_string()));
    assert!(keywords.contains(&"OBJECT".to_string()));
    assert!(
        !directory.join("frame.wcs-tmp").exists(),
        "the temporary file was left behind"
    );

    std::fs::remove_dir_all(&directory).ok();
}
