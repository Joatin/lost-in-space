//! Writing a solved [`Wcs`] out as FITS keywords.
//!
//! A solution that lives only in memory is of no use to the rest of an imaging
//! pipeline. The universal interchange format for "where this frame points" is
//! a set of FITS header keywords, which DS9, astropy, Aladin, Siril and
//! PixInsight all read. This module turns a [`Wcs`] into them.
//!
//! The output is the standard gnomonic form -- `CRVAL`, `CRPIX`, a `CD` matrix
//! and, when a distortion was fitted, SIP polynomial terms:
//!
//! ```text
//! CTYPE1  = 'RA---TAN-SIP'
//! CRVAL1  =  <tangent point, degrees>
//! CRPIX1  =  <pixel it lands on, one-based>
//! CD1_1   =  <degrees of sky per pixel>
//! A_2_0   =  <distortion, in pixels>
//! ```
//!
//! # The three conversions this has to get right
//!
//! **Pixel numbering.** FITS calls the centre of the first pixel `1.0`; our
//! centroids call it `0.0`. `CRPIX` carries the offset.
//!
//! **The tangent-plane basis.** [`Wcs`] measures its tangent plane against an
//! arbitrary orthonormal basis, which above about 64 degrees of declination is
//! *not* the east/north pair FITS expects -- it is flipped and turned. The
//! affine map is rotated into true east/north before becoming a `CD` matrix.
//! Skipping this yields a header that is self-consistent, passes a round trip
//! against itself, and is wrong on the sky for every field near a pole.
//!
//! **The SIP normalisation.** [`Distortion`] divides its pixel offsets by a
//! scale to keep the fit conditioned, and centres them on a reference pixel of
//! its choosing. SIP has no divisor and insists the polynomial be centred on
//! `CRPIX`, so the coefficients are rescaled and, if the two references differ,
//! re-expanded about `CRPIX`.
//!
//! # What is not written
//!
//! The `AP`/`BP` inverse SIP coefficients. [`Distortion`] inverts by iteration
//! rather than by polynomial, so there is nothing to copy out; readers that
//! need the inverse invert the forward terms themselves, as astropy does.

use std::fmt;
use std::path::Path;

use super::distortion::Distortion;
use super::wcs::Wcs;

/// One FITS header card.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Card {
    pub keyword: String,
    /// Already formatted, including any quotes for a string value.
    pub value: String,
    pub comment: String,
}

impl Card {
    fn new(keyword: impl Into<String>, value: String, comment: impl Into<String>) -> Self {
        Self {
            keyword: keyword.into(),
            value,
            comment: comment.into(),
        }
    }

    fn number(keyword: impl Into<String>, value: f64, comment: impl Into<String>) -> Self {
        Self::new(keyword, format_number(value), comment)
    }

    /// A keyword FITS requires to be an integer.
    ///
    /// The structural ones -- `NAXIS`, `BITPIX`, `WCSAXES`, the SIP orders --
    /// are read as integers, and a reader given `2.0` where it wants `2` fails
    /// outright rather than rounding.
    fn integer(keyword: impl Into<String>, value: i64, comment: impl Into<String>) -> Self {
        Self::new(keyword, value.to_string(), comment)
    }

    fn text(keyword: impl Into<String>, value: &str, comment: impl Into<String>) -> Self {
        // FITS quotes strings with single quotes, doubling any inside, and pads
        // the shortest ones out to eight characters.
        let escaped = value.replace('\'', "''");
        Self::new(keyword, format!("'{escaped:<8}'"), comment)
    }

    /// This card as its 80-column FITS line.
    pub fn to_card_string(&self) -> String {
        // A comment card has no value and no equals sign; its text runs from
        // column nine to the end.
        if self.keyword == "HISTORY" || self.keyword == "COMMENT" {
            let mut line = format!("{:<8}{}", self.keyword, self.comment);
            line.truncate(80);
            return format!("{line:<80}");
        }

        let mut line = format!("{:<8}= {:>20}", self.keyword, self.value);
        if !self.comment.is_empty() {
            line.push_str(" / ");
            line.push_str(&self.comment);
        }
        line.truncate(80);
        format!("{line:<80}")
    }
}

/// Formats a number so it reads back as exactly the same `f64`.
///
/// Rust's shortest round-tripping form is what a hand-written header looks like
/// (`79.532184315`, not `7.95321843150000E+01`), but it never uses an exponent,
/// so a very small coefficient would run to hundreds of digits. Those get
/// exponent form instead.
fn format_number(value: f64) -> String {
    if !value.is_finite() {
        return "0.0".to_string();
    }
    let magnitude = value.abs();
    if value != 0.0 && !(1e-4..1e16).contains(&magnitude) {
        return format!("{value:E}");
    }
    let plain = format!("{value}");
    // FITS distinguishes an integer from a float, and a WCS value is a float.
    if plain.contains(['.', 'E', 'e']) {
        plain
    } else {
        format!("{plain}.0")
    }
}

/// The SIP distortion terms for one axis.
///
/// Each entry is `((p, q), coefficient)` for the term
/// `coefficient * u^p * v^q`, where `u`, `v` are pixel offsets from `CRPIX`.
pub type SipAxis = Vec<((u32, u32), f64)>;

/// A [`Wcs`] expressed as FITS keywords.
///
/// Build one with [`Wcs::to_fits`], add whatever metadata is to hand, then
/// [`FitsWcs::cards`] for the keywords or [`FitsWcs::write_sidecar`] for a
/// `.wcs` file.
#[derive(Debug, Clone, PartialEq)]
pub struct FitsWcs {
    /// `CRVAL1`, `CRVAL2`: the tangent point, in degrees.
    pub reference_sky: [f64; 2],
    /// `CRPIX1`, `CRPIX2`: the pixel it lands on, **one-based**.
    pub reference_pixel: [f64; 2],
    /// `CD1_1`, `CD1_2`; `CD2_1`, `CD2_2`: degrees of sky per pixel.
    pub cd: [[f64; 2]; 2],
    /// `A_ORDER`/`B_ORDER` and the `A_p_q`/`B_p_q` terms, in pixels.
    pub sip: Option<(usize, SipAxis, SipAxis)>,
    /// `IMAGEW`/`IMAGEH`, so a reader knows what the solution covers.
    pub image_size: Option<(u32, u32)>,
    /// `CRDER1`/`CRDER2`: the solution's own uncertainty, in degrees.
    pub coordinate_error_degrees: Option<f64>,
    /// `DATE-OBS`, copied through from the frame if it had one.
    pub date_obs: Option<String>,
    /// `HISTORY` lines recording how the solution was arrived at.
    pub history: Vec<String>,
}

impl FitsWcs {
    /// Records the image this solution belongs to.
    pub fn with_image_size(mut self, width: u32, height: u32) -> Self {
        self.image_size = Some((width, height));
        self
    }

    /// Records the solution's residual, in arcseconds.
    pub fn with_residual_arcsec(mut self, arcsec: f64) -> Self {
        self.coordinate_error_degrees = Some(arcsec / 3600.0);
        self
    }

    /// Records the frame's observation time.
    pub fn with_date_obs(mut self, date_obs: impl Into<String>) -> Self {
        self.date_obs = Some(date_obs.into());
        self
    }

    /// Adds a `HISTORY` line.
    pub fn with_history(mut self, line: impl Into<String>) -> Self {
        self.history.push(line.into());
        self
    }

    /// The keywords, in the order they should be written.
    pub fn cards(&self) -> Vec<Card> {
        let projection = if self.sip.is_some() { "-SIP" } else { "" };
        let mut cards = vec![
            Card::integer("WCSAXES", 2, "number of world coordinate axes"),
            Card::text(
                "CTYPE1",
                &format!("RA---TAN{projection}"),
                "gnomonic projection",
            ),
            Card::text(
                "CTYPE2",
                &format!("DEC--TAN{projection}"),
                "gnomonic projection",
            ),
            Card::text("CUNIT1", "deg", "axis unit"),
            Card::text("CUNIT2", "deg", "axis unit"),
            Card::number(
                "CRVAL1",
                self.reference_sky[0],
                "RA of reference point, deg",
            ),
            Card::number(
                "CRVAL2",
                self.reference_sky[1],
                "Dec of reference point, deg",
            ),
            Card::number(
                "CRPIX1",
                self.reference_pixel[0],
                "reference pixel, one-based",
            ),
            Card::number(
                "CRPIX2",
                self.reference_pixel[1],
                "reference pixel, one-based",
            ),
            Card::number("CD1_1", self.cd[0][0], "deg per pixel"),
            Card::number("CD1_2", self.cd[0][1], "deg per pixel"),
            Card::number("CD2_1", self.cd[1][0], "deg per pixel"),
            Card::number("CD2_2", self.cd[1][1], "deg per pixel"),
            Card::text("RADESYS", "ICRS", "Gaia DR3 reference frame"),
        ];

        if let Some((order, a, b)) = &self.sip {
            cards.push(Card::integer(
                "A_ORDER",
                *order as i64,
                "SIP polynomial order, x axis",
            ));
            for ((p, q), coefficient) in a {
                cards.push(Card::number(format!("A_{p}_{q}"), *coefficient, ""));
            }
            cards.push(Card::integer(
                "B_ORDER",
                *order as i64,
                "SIP polynomial order, y axis",
            ));
            for ((p, q), coefficient) in b {
                cards.push(Card::number(format!("B_{p}_{q}"), *coefficient, ""));
            }
        }

        if let Some(error) = self.coordinate_error_degrees {
            cards.push(Card::number("CRDER1", error, "RA uncertainty, deg"));
            cards.push(Card::number("CRDER2", error, "Dec uncertainty, deg"));
        }
        if let Some((width, height)) = self.image_size {
            cards.push(Card::integer(
                "IMAGEW",
                i64::from(width),
                "image width, pixels",
            ));
            cards.push(Card::integer(
                "IMAGEH",
                i64::from(height),
                "image height, pixels",
            ));
        }
        if let Some(date) = &self.date_obs {
            cards.push(Card::text("DATE-OBS", date, "start of exposure"));
        }
        for line in &self.history {
            cards.push(Card::new("HISTORY", String::new(), line.clone()));
        }

        cards
    }

    /// The cards as FITS header text: 80-column lines, no terminator.
    pub fn to_header_string(&self) -> String {
        self.cards()
            .iter()
            .map(Card::to_card_string)
            .collect::<Vec<_>>()
            .concat()
    }

    /// Writes a header-only FITS file holding just this solution.
    ///
    /// This is the `.wcs` sidecar astrometry.net produces, and it is read the
    /// same way: the frame stays untouched and the solution travels beside it.
    pub fn write_sidecar(&self, path: &Path) -> crate::Result<()> {
        std::fs::write(path, self.sidecar_bytes())?;
        Ok(())
    }

    /// The bytes [`FitsWcs::write_sidecar`] would write.
    pub fn sidecar_bytes(&self) -> Vec<u8> {
        let mut header = String::new();
        for card in [
            Card::new("SIMPLE", "T".to_string(), "conforms to FITS standard"),
            Card::integer("BITPIX", 8, "no data"),
            Card::integer("NAXIS", 0, "no data"),
        ] {
            header.push_str(&card.to_card_string());
        }
        header.push_str(&self.to_header_string());
        header.push_str(&format!("{:<80}", "END"));

        // A FITS file is a whole number of 2880-byte blocks.
        let padding = (2880 - header.len() % 2880) % 2880;
        header.push_str(&" ".repeat(padding));
        header.into_bytes()
    }
}

impl fmt::Display for FitsWcs {
    /// The cards one per line, for reading rather than for writing to a file.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        for card in self.cards() {
            writeln!(formatter, "{}", card.to_card_string().trim_end())?;
        }
        Ok(())
    }
}

impl Wcs {
    /// This solution as FITS keywords, ready to write into a header.
    ///
    /// `None` if the affine map is singular, which a real solution never is.
    pub fn to_fits(&self) -> Option<FitsWcs> {
        let (x_coefficients, y_coefficients) = self.linear();
        let [ax, bx, cx] = x_coefficients;
        let [ay, by, cy] = y_coefficients;

        // CRPIX is wherever the tangent plane's origin falls, which is the
        // pixel the affine map sends to (0, 0).
        let determinant = ax * by - bx * ay;
        if determinant == 0.0 || !determinant.is_finite() {
            return None;
        }
        let x0 = (bx * cy - cx * by) / determinant;
        let y0 = (cx * ay - ax * cy) / determinant;

        let centre = self.tangent_point();
        let ra = centre[1].atan2(centre[0]);
        let dec = centre[2].clamp(-1.0, 1.0).asin();

        // Rotate the affine map out of `Wcs`'s own tangent-plane basis and into
        // the east/north one FITS assumes. The two agree over most of the sky
        // and differ near the poles; see this module's notes.
        let rotation = to_east_north(self, ra)?;
        let linear = [[ax, bx], [ay, by]];
        let mut cd = [[0.0f64; 2]; 2];
        for row in 0..2 {
            for column in 0..2 {
                cd[row][column] = (rotation[row][0] * linear[0][column]
                    + rotation[row][1] * linear[1][column])
                    .to_degrees();
            }
        }

        Some(FitsWcs {
            reference_sky: [ra.to_degrees().rem_euclid(360.0), dec.to_degrees()],
            reference_pixel: [x0 + 1.0, y0 + 1.0],
            cd,
            sip: self.distortion().and_then(|model| sip_terms(model, x0, y0)),
            image_size: None,
            coordinate_error_degrees: None,
            date_obs: None,
            history: Vec::new(),
        })
    }
}

/// The rotation taking this WCS's tangent-plane basis to FITS's east/north.
///
/// Both are orthonormal bases of the same plane, so this is a plain 2x2
/// rotation (or reflection) built from how far each of ours leans along each of
/// theirs.
fn to_east_north(wcs: &Wcs, ra: f64) -> Option<[[f64; 2]; 2]> {
    let (sin_ra, cos_ra) = ra.sin_cos();
    let east = [-sin_ra, cos_ra, 0.0];
    let centre = wcs.tangent_point();
    let north = [
        centre[1] * east[2] - centre[2] * east[1],
        centre[2] * east[0] - centre[0] * east[2],
        centre[0] * east[1] - centre[1] * east[0],
    ];

    // A unit step along our xi, seen in their basis, and likewise for eta.
    let (ours_east, ours_north) = wcs.tangent_basis();
    let matrix = [
        [dot(ours_east, east), dot(ours_north, east)],
        [dot(ours_east, north), dot(ours_north, north)],
    ];
    let determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0];
    determinant.abs().is_finite().then_some(matrix)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Converts a [`Distortion`] into SIP `A`/`B` terms about `(x0, y0)`.
///
/// Two things change. SIP has no normalising divisor, so each coefficient
/// absorbs one factor of the scale per degree. And SIP measures its offsets
/// from `CRPIX` rather than from the model's own reference, so when those
/// differ the polynomial is re-expanded about the new centre -- the binomial
/// shift below, which is exact and leaves the degree unchanged.
fn sip_terms(model: &Distortion, x0: f64, y0: f64) -> Option<(usize, SipAxis, SipAxis)> {
    if model.is_identity() {
        return None;
    }

    let scale = model.scale();
    let reference = model.reference();
    // How far the new centre sits from the old, in the model's own units.
    //
    // The solver anchors the tangent point on the same pixel the distortion is
    // centred on, so this is normally exactly zero. Rounding it to zero when it
    // is a fraction of a nanopixel keeps the shift below from leaving a dust of
    // 1e-31 coefficients in the header.
    let negligible = 1e-9;
    let shift_x = shift_of(x0 - reference[0], scale, negligible);
    let shift_y = shift_of(y0 - reference[1], scale, negligible);

    let order = model.order();
    let mut a = vec![0.0f64; (order + 1) * (order + 1)];
    let mut b = a.clone();
    let index = |p: usize, q: usize| p * (order + 1) + q;

    for ((p, q), x_coefficient, y_coefficient) in model.coefficients() {
        let (p, q) = (p as usize, q as usize);
        for i in 0..=p {
            for j in 0..=q {
                // The u^i v^j part of a_pq * (u/s + shift_x)^p * (v/s + shift_y)^q.
                let weight = binomial(p, i) as f64
                    * binomial(q, j) as f64
                    * shift_x.powi((p - i) as i32)
                    * shift_y.powi((q - j) as i32)
                    / scale.powi((i + j) as i32);
                a[index(i, j)] += x_coefficient * weight;
                b[index(i, j)] += y_coefficient * weight;
            }
        }
    }

    let collect = |coefficients: &[f64]| -> SipAxis {
        let mut terms = Vec::new();
        for p in 0..=order {
            for q in 0..=order {
                if p + q > order {
                    continue;
                }
                let coefficient = coefficients[index(p, q)];
                // A term the shift did not create and the fit did not want is
                // noise in the header; the zeroth and first orders only appear
                // at all when the two reference pixels differ.
                if coefficient != 0.0 {
                    terms.push(((p as u32, q as u32), coefficient));
                }
            }
        }
        terms
    };

    let (a, b) = (collect(&a), collect(&b));
    (!a.is_empty() || !b.is_empty()).then_some((order, a, b))
}

/// A re-expansion shift, in the model's units, or zero if it is not worth doing.
fn shift_of(pixels: f64, scale: f64, negligible: f64) -> f64 {
    if pixels.abs() < negligible {
        0.0
    } else {
        pixels / scale
    }
}

fn binomial(n: usize, k: usize) -> u64 {
    let mut result = 1u64;
    for step in 0..k.min(n - k) {
        result = result * (n - step) as u64 / (step as u64 + 1);
    }
    result
}
