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
//! # The inverse terms
//!
//! SIP also carries `AP`/`BP`, a polynomial approximation of the inverse, used
//! by anything going from sky to pixel. [`Distortion`] inverts by iteration and
//! so has none to copy out, and they are fitted instead -- see
//! [`FitsWcs::with_inverse_sip`], which the solver applies for you. Unlike the
//! forward terms these do carry constant and linear parts, which the convention
//! expects of them.

use std::fmt;
use std::path::Path;

use crate::primitives::linear_system::solve_symmetric;

use super::distortion::Distortion;
use super::wcs::Wcs;

/// One FITS header card.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Card {
    /// The keyword, at most eight characters, as it appears in columns 1-8.
    pub keyword: String,
    /// Already formatted, including any quotes for a string value.
    pub value: String,
    /// The text after the value, or empty. Trimmed to fit the 80-column card.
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
    /// `AP_ORDER`/`BP_ORDER` and the `AP_p_q`/`BP_p_q` inverse terms.
    pub inverse_sip: Option<(usize, SipAxis, SipAxis)>,
    /// `IMAGEW`/`IMAGEH`, so a reader knows what the solution covers.
    pub image_size: Option<(u32, u32)>,
    /// `CRDER1`/`CRDER2`: the solution's own uncertainty, in degrees.
    pub coordinate_error_degrees: Option<f64>,
    /// `DATE-OBS`, copied through from the frame if it had one.
    pub date_obs: Option<String>,
    /// `MJD-OBS`: the same moment as a modified Julian date.
    ///
    /// Readers derive it from `DATE-OBS` when it is missing, and say so;
    /// writing it saves them the guess.
    pub mjd_obs: Option<f64>,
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

    /// Records the same moment as a modified Julian date.
    pub fn with_mjd_obs(mut self, mjd: f64) -> Self {
        self.mjd_obs = Some(mjd);
        self
    }

    /// Fits the `AP`/`BP` terms that take an undistorted pixel back to a
    /// measured one, over an image of this size.
    ///
    /// The forward terms alone describe the distortion completely, and a reader
    /// that wants the inverse can iterate them -- astropy does, and says so in
    /// a warning every time. Supplying the inverse silences that and saves the
    /// iteration, which matters for anything projecting a whole catalogue.
    ///
    /// A no-op when there is no distortion to invert. The fit spans the image,
    /// so it is accurate over the frame and says nothing about points outside
    /// it.
    pub fn with_inverse_sip(mut self, width: u32, height: u32) -> Self {
        self.inverse_sip = self.fit_inverse_sip(width, height);
        self
    }

    /// The largest error in the fitted inverse over the image, in pixels.
    ///
    /// Zero when there is no distortion. Worth checking rather than assuming:
    /// a polynomial inverse of a polynomial is an approximation, and how good
    /// one depends on how strong the distortion is.
    pub fn inverse_sip_error(&self, width: u32, height: u32) -> f64 {
        let (Some((_, a, b)), Some((_, ap, bp))) = (&self.sip, &self.inverse_sip) else {
            return 0.0;
        };

        let mut worst: f64 = 0.0;
        for (u, v) in self.sample_grid(width, height) {
            // Forward to the undistorted offsets, back through the inverse.
            let ideal_u = u + polynomial(a, u, v);
            let ideal_v = v + polynomial(b, u, v);
            let back_u = ideal_u + polynomial(ap, ideal_u, ideal_v);
            let back_v = ideal_v + polynomial(bp, ideal_u, ideal_v);
            worst = worst.max((back_u - u).hypot(back_v - v));
        }
        worst
    }

    /// Pixel offsets from `CRPIX` on a grid spanning the image.
    fn sample_grid(&self, width: u32, height: u32) -> Vec<(f64, f64)> {
        const STEPS: usize = 24;
        let (width, height) = (f64::from(width), f64::from(height));
        (0..=STEPS)
            .flat_map(move |i| {
                (0..=STEPS).map(move |j| {
                    (
                        (width - 1.0) * i as f64 / STEPS as f64 + 1.0 - self.reference_pixel[0],
                        (height - 1.0) * j as f64 / STEPS as f64 + 1.0 - self.reference_pixel[1],
                    )
                })
            })
            .collect()
    }

    fn fit_inverse_sip(&self, width: u32, height: u32) -> Option<(usize, SipAxis, SipAxis)> {
        let (order, a, b) = self.sip.as_ref()?;
        let order = *order;

        // Every term up to the forward order. The inverse of a polynomial is
        // not a polynomial, so this is a fit rather than a rearrangement -- and
        // unlike the forward terms it wants its constant and linear parts,
        // which is where the bulk of the correction sits.
        let exponents: Vec<(u32, u32)> = (0..=order)
            .flat_map(|p| (0..=order).map(move |q| (p as u32, q as u32)))
            .filter(|(p, q)| (p + q) as usize <= order)
            .collect();
        let terms = exponents.len();

        let mut normal = vec![vec![0.0f64; terms]; terms];
        let mut rhs_x = vec![0.0f64; terms];
        let mut rhs_y = vec![0.0f64; terms];
        let mut row = vec![0.0f64; terms];

        for (u, v) in self.sample_grid(width, height) {
            // The undistorted offsets this measured pixel maps to. Fitting the
            // way back from those is exactly what AP and BP describe.
            let ideal_u = u + polynomial(a, u, v);
            let ideal_v = v + polynomial(b, u, v);

            for (slot, (p, q)) in exponents.iter().enumerate() {
                row[slot] = ideal_u.powi(*p as i32) * ideal_v.powi(*q as i32);
            }
            for i in 0..terms {
                for j in 0..terms {
                    normal[i][j] += row[i] * row[j];
                }
                rhs_x[i] += row[i] * (u - ideal_u);
                rhs_y[i] += row[i] * (v - ideal_v);
            }
        }

        let solved_x = solve_symmetric(&normal, &rhs_x)?;
        let solved_y = solve_symmetric(&normal, &rhs_y)?;

        let collect = |solved: &[f64]| -> SipAxis {
            exponents
                .iter()
                .zip(solved)
                .filter(|(_, coefficient)| **coefficient != 0.0)
                .map(|(exponents, coefficient)| (*exponents, *coefficient))
                .collect()
        };
        Some((order, collect(&solved_x), collect(&solved_y)))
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

        if let Some((order, ap, bp)) = &self.inverse_sip {
            cards.push(Card::integer(
                "AP_ORDER",
                *order as i64,
                "SIP inverse order, x axis",
            ));
            for ((p, q), coefficient) in ap {
                cards.push(Card::number(format!("AP_{p}_{q}"), *coefficient, ""));
            }
            cards.push(Card::integer(
                "BP_ORDER",
                *order as i64,
                "SIP inverse order, y axis",
            ));
            for ((p, q), coefficient) in bp {
                cards.push(Card::number(format!("BP_{p}_{q}"), *coefficient, ""));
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
        if let Some(mjd) = self.mjd_obs {
            cards.push(Card::number("MJD-OBS", mjd, "start of exposure, MJD"));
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
            inverse_sip: None,
            image_size: None,
            coordinate_error_degrees: None,
            date_obs: None,
            mjd_obs: None,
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

/// Evaluates one axis's SIP polynomial.
fn polynomial(terms: &SipAxis, u: f64, v: f64) -> f64 {
    terms
        .iter()
        .map(|((p, q), coefficient)| coefficient * u.powi(*p as i32) * v.powi(*q as i32))
        .sum()
}

fn binomial(n: usize, k: usize) -> u64 {
    let mut result = 1u64;
    for step in 0..k.min(n - k) {
        result = result * (n - step) as u64 / (step as u64 + 1);
    }
    result
}

/// Keywords describing where a frame points, which a new solution replaces.
///
/// Anything left behind would be read alongside ours and contradict it. The
/// alternative conventions matter as much as the one being written: a stale
/// `CDELT`, `PC` or `CROTA` next to a fresh `CD` matrix is exactly the kind of
/// half-updated header that produces a plausible wrong answer.
const REPLACED_KEYWORDS: &[&str] = &[
    "WCSAXES", "CTYPE", "CRVAL", "CRPIX", "CUNIT", "CDELT", "CROTA", "CD1_", "CD2_", "PC1_",
    "PC2_", "CRDER", "RADESYS", "RADECSYS", "EQUINOX", "LONPOLE", "LATPOLE", "IMAGEW", "IMAGEH",
    "A_ORDER", "B_ORDER", "AP_ORDE", "BP_ORDE", "A_DMAX", "B_DMAX",
];

/// Whether a header card is one this solution supersedes.
fn is_replaced(keyword: &str) -> bool {
    // The SIP coefficients themselves: `A_2_0`, `BP_1_1` and so on. Matching by
    // shape rather than by listing them, since which exist depends on the order
    // the previous solver chose.
    let sip_coefficient = |name: &str| {
        let Some(rest) = name
            .strip_prefix("AP_")
            .or_else(|| name.strip_prefix("BP_"))
            .or_else(|| name.strip_prefix("A_"))
            .or_else(|| name.strip_prefix("B_"))
        else {
            return false;
        };
        let mut parts = rest.split('_');
        matches!(
            (parts.next(), parts.next(), parts.next()),
            (Some(p), Some(q), None)
                if !p.is_empty()
                    && !q.is_empty()
                    && p.bytes().all(|b| b.is_ascii_digit())
                    && q.bytes().all(|b| b.is_ascii_digit())
        )
    };

    REPLACED_KEYWORDS.contains(&keyword)
        || sip_coefficient(keyword)
        // CTYPE1, CRVAL2 and the rest: a listed stem plus an axis number.
        || REPLACED_KEYWORDS.iter().any(|stem| {
            keyword
                .strip_prefix(stem)
                .is_some_and(|rest| !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit()))
        })
}

impl FitsWcs {
    /// Writes `source` to `destination` with this solution in its header.
    ///
    /// The image data is copied through untouched; only the primary header
    /// changes. Any keywords describing a previous solution are dropped first,
    /// so the result cannot end up half-updated -- a stale `CROTA` beside a
    /// fresh `CD` matrix is worse than either alone.
    ///
    /// `destination` may be `source`, in which case the frame is replaced once
    /// the new one is complete, never partially overwritten in place.
    ///
    /// Prefer [`FitsWcs::write_sidecar`] where a `.wcs` file will do. This
    /// rewrites the whole file, which for a frame of any size is real work, and
    /// it is the original that is at stake if anything goes wrong.
    pub fn insert_into_fits(&self, source: &Path, destination: &Path) -> crate::Result<()> {
        let original = std::fs::read(source)?;
        let updated = self.insert_into_fits_bytes(&original)?;

        // Write beside the destination and rename over it, so a frame is either
        // the old one or the new one and never a half-written mixture -- which
        // matters most in the case this is meant to support, where the two
        // paths are the same file.
        let temporary = destination.with_extension("wcs-tmp");
        std::fs::write(&temporary, updated)?;
        std::fs::rename(&temporary, destination)?;
        Ok(())
    }

    /// [`FitsWcs::insert_into_fits`], on bytes already in hand.
    pub fn insert_into_fits_bytes(&self, original: &[u8]) -> crate::Result<Vec<u8>> {
        const BLOCK: usize = 2880;
        const CARD: usize = 80;

        if original.len() < BLOCK || !original.starts_with(b"SIMPLE") {
            return Err(crate::Error::NotAFitsFile);
        }

        // The primary header runs in whole blocks up to and including the one
        // holding END.
        let mut kept: Vec<String> = Vec::new();
        let mut end = None;
        // Only whole blocks: a truncated file must be refused, not read off
        // the end of.
        'blocks: for block in (0..original.len().saturating_sub(BLOCK - 1)).step_by(BLOCK) {
            for start in (block..block + BLOCK).step_by(CARD) {
                let card = std::str::from_utf8(&original[start..start + CARD])
                    .map_err(|_| crate::Error::NotAFitsFile)?;
                let keyword = card[..8].trim_end();
                if keyword == "END" {
                    end = Some(block + BLOCK);
                    break 'blocks;
                }
                if !is_replaced(keyword) {
                    kept.push(card.to_string());
                }
            }
        }
        let Some(data_starts_at) = end else {
            return Err(crate::Error::NotAFitsFile);
        };

        // The frame's own timekeeping stays as it is: ours was usually copied
        // from it, and two DATE-OBS cards in one header is worse than either.
        // Each keyword is judged on its own -- a frame carrying DATE-OBS but no
        // MJD-OBS should still gain the one it lacks.
        let already_present =
            |keyword: &str| kept.iter().any(|card| card[..8].trim_end() == keyword);

        let mut header: String = kept.concat();
        for card in self.cards() {
            let duplicate = matches!(card.keyword.as_str(), "DATE-OBS" | "MJD-OBS")
                && already_present(&card.keyword);
            if duplicate {
                continue;
            }
            header.push_str(&card.to_card_string());
        }
        header.push_str(&format!("{:<80}", "END"));
        let padding = (BLOCK - header.len() % BLOCK) % BLOCK;
        header.push_str(&" ".repeat(padding));

        let mut updated = header.into_bytes();
        updated.extend_from_slice(&original[data_starts_at..]);
        Ok(updated)
    }
}
