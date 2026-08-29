use latlong::{RaDec, TangentPosition};

/// One star as a catalogue gives it.
///
/// The form the index builder reads. For solving, stars come from the
/// memory-mapped [`crate::index::StarTable`] instead, which stores them as
/// unit vectors and needs no conversion per query.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
pub struct CatalogStar {
    /// The catalogue's own identifier, such as a Gaia source id.
    pub id: i64,
    /// Where the star is.
    pub ra_dec: RaDec<f64>,
    /// Gaia G magnitude, or whatever band the catalogue records.
    pub magnitude: f32,
    /// Mean magnitude in Gaia's blue photometer band, where the catalogue has
    /// one.
    ///
    /// `None` for a good share of faint sources: BP and RP are measured from a
    /// low-resolution spectrum, which Gaia does not always have. Kept absent
    /// rather than zeroed, since a magnitude of zero reads as a very bright
    /// star and would be believed.
    #[serde(default)]
    pub bp_magnitude: Option<f32>,
    /// Mean magnitude in Gaia's red photometer band, where the catalogue has
    /// one.
    #[serde(default)]
    pub rp_magnitude: Option<f32>,
}

impl CatalogStar {
    /// The star's `BP - RP` colour index, where both magnitudes are known.
    ///
    /// The usual stand-in for temperature: small and negative is a hot blue
    /// star, large and positive a cool red one. `None` when either magnitude is
    /// missing, which is the honest answer -- there is no colour to report
    /// rather than a colour of zero.
    pub fn bp_rp(&self) -> Option<f32> {
        Some(self.bp_magnitude? - self.rp_magnitude?)
    }

    /// Compute angular distance between two RA/Dec points
    pub fn angular_distance(&self, center_ra_dec: RaDec<f64>) -> f64 {
        let delta_ra_dec = self.ra_dec - center_ra_dec;
        let sin_ddec = (delta_ra_dec.dec.radians() / 2.0).sin();
        let sin_dra = (delta_ra_dec.ra.radians() / 2.0).sin();
        2.0 * ((sin_ddec * sin_ddec
            + self.ra_dec.dec.cos() * center_ra_dec.dec.cos() * sin_dra * sin_dra)
            .sqrt()
            .asin())
    }

    /// Gnomonic projection: RA/Dec → tangent plane (x, y)
    pub fn gnomonic_project(&self, center_ra_dec: RaDec<f64>) -> Option<TangentPosition<f64>> {
        let delta_ra = self.ra_dec.ra - center_ra_dec.ra;
        let sin_dec = self.ra_dec.dec.sin();
        let cos_dec = self.ra_dec.dec.cos();
        let sin_center = center_ra_dec.dec.sin();
        let cos_center = center_ra_dec.dec.cos();

        let denom = sin_dec * sin_center + cos_dec * cos_center * delta_ra.cos();
        if denom <= 0.0 {
            return None; // behind tangent plane
        }

        let x = cos_dec * delta_ra.sin() / denom;
        let y = (cos_center * sin_dec - sin_center * cos_dec * delta_ra.cos()) / denom;

        Some(TangentPosition { x, y })
    }
}

// impl Star for CatalogStar {
//     fn projected_point(&self, origin: &Self) -> Option<Point> {
//         self.gnomonic_project(origin.ra, origin.dec)
//     }
// }

impl From<CatalogStar> for [f64; 2] {
    fn from(value: CatalogStar) -> Self {
        [value.ra_dec.ra.radians(), value.ra_dec.dec.radians()]
    }
}

impl From<&CatalogStar> for [f64; 2] {
    fn from(value: &CatalogStar) -> Self {
        [value.ra_dec.ra.radians(), value.ra_dec.dec.radians()]
    }
}

impl From<&&CatalogStar> for [f64; 2] {
    fn from(value: &&CatalogStar) -> Self {
        [value.ra_dec.ra.radians(), value.ra_dec.dec.radians()]
    }
}

impl CatalogStar {
    /// This star's direction as a unit vector.
    ///
    /// The form to do geometry in: dot and cross products have no special cases
    /// at the poles and nothing to wrap at right ascension zero, both of which
    /// are easy to get wrong working in angles.
    pub fn unit_vector(&self) -> [f64; 3] {
        let (sin_ra, cos_ra) = self.ra_dec.ra.radians().sin_cos();
        let (sin_dec, cos_dec) = self.ra_dec.dec.radians().sin_cos();
        [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec]
    }
}
