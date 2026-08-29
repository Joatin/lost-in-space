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
