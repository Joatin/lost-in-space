use crate::catalog::catalog_star::CatalogStar;
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use latlong::RaDec;
#[cfg(feature = "fits")]
use latlong::{Declination, RightAscension};
#[cfg(feature = "fits")]
use log::info;
use std::sync::Arc;

/// A star catalogue held in memory, searchable by position.
///
/// What the index builder reads a catalogue into. For solving, use the
/// memory-mapped [`crate::index::StarTable`]: it holds the same stars sorted
/// by HEALPix cell, so a cone is a slice rather than a tree walk, and it does
/// not need the whole catalogue resident.
///
/// Cloning is cheap -- the stars and their index are shared.
#[derive(Debug, Clone)]
pub struct StarCatalog {
    name: String,
    stars: Arc<Vec<CatalogStar>>,
    /// Indexed by unit vector rather than by angle.
    ///
    /// A tree over (right ascension, declination) treats those as flat
    /// coordinates: it has no idea that right ascension wraps at zero, and it
    /// treats a degree of it as the same distance everywhere when near the pole
    /// a degree is almost nothing. Unit vectors have neither problem, and
    /// straight-line distance between them rises with the angle between them,
    /// so nearness means the same thing to the tree as it does on the sky.
    tree: Arc<ImmutableKdTree<f64, 3>>,
}

#[cfg(feature = "fits")]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
struct GaiaCatalogEntry {
    pub source_id: i64,
    pub ra: f64,
    pub dec: f64,
    pub phot_g_mean_mag: f32,
    /// Absent from tables that were not written with photometry, and from
    /// individual rows Gaia has no usable spectrum for.
    #[serde(default)]
    pub phot_bp_mean_mag: Option<f32>,
    #[serde(default)]
    pub phot_rp_mean_mag: Option<f32>,
}

impl StarCatalog {
    /// Builds a catalogue from stars in any order, indexing them by position.
    ///
    /// The stars are sorted brightest first, so their positions in
    /// [`StarCatalog::stars`] are a brightness ranking.
    pub fn new(name: &str, mut stars: Vec<CatalogStar>) -> Self {
        stars.sort_by(|star1, star2| star1.magnitude.total_cmp(&star2.magnitude));
        let slice = stars
            .iter()
            .map(CatalogStar::unit_vector)
            .collect::<Vec<_>>();
        let tree = ImmutableKdTree::new_from_slice(&slice);
        Self {
            name: name.to_string(),
            stars: Arc::new(stars),
            tree: Arc::new(tree),
        }
    }

    /// The star at a position in the catalogue, or `None` past the end.
    pub fn star(&self, index: usize) -> Option<&CatalogStar> {
        self.stars.get(index)
    }

    /// Every star, brightest first.
    pub fn stars_iter(&self) -> impl Iterator<Item = &CatalogStar> {
        self.stars.iter()
    }

    /// Every star, brightest first.
    pub fn stars(&self) -> &[CatalogStar] {
        &self.stars
    }

    /// How many stars the catalogue holds.
    pub fn len(&self) -> usize {
        self.stars.len()
    }

    /// Whether the catalogue holds no stars.
    pub fn is_empty(&self) -> bool {
        self.stars.is_empty()
    }

    /// What this catalogue was called when it was loaded.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Reads a Gaia catalogue from a FITS binary table.
    ///
    /// Expects `source_id`, `ra`, `dec` and `phot_g_mean_mag` columns in the
    /// first extension. Positions only -- the asset carries no proper motions,
    /// so a catalogue read this way cannot be propagated to another epoch.
    #[cfg(feature = "fits")]
    pub fn open_gaia_fits(path: &std::path::Path) -> crate::Result<Self> {
        use fits_io::Fits;
        use fits_io::hdu::BinTableHDU;

        let fits = fits_io::fs::FsFits::open(path).map_err(crate::Error::FitsIoError)?;

        // A Gaia catalogue lives in an extension; a file without one is some
        // other kind of FITS, and saying so beats panicking on it.
        let Some(data_hdu) = fits.extension_hdu(0) else {
            return Err(crate::Error::NoCatalogTable);
        };
        if let fits_io::hdu::ExtensionHDU::BinTable(data_hdu) = data_hdu {
            let entries: Vec<GaiaCatalogEntry> =
                data_hdu.read_rows().map_err(crate::Error::FitsIoError)?;

            let mut stars: Vec<CatalogStar> = entries
                .into_iter()
                .map(|entry| CatalogStar {
                    id: entry.source_id,
                    bp_magnitude: entry.phot_bp_mean_mag,
                    rp_magnitude: entry.phot_rp_mean_mag,
                    ra_dec: RaDec {
                        ra: RightAscension::from_degrees(entry.ra),
                        dec: Declination::from_degrees(entry.dec),
                    },
                    magnitude: entry.phot_g_mean_mag,
                })
                .collect();

            stars.sort_by(|star1, star2| star1.magnitude.total_cmp(&star2.magnitude));

            info!("Loaded Gaia dr3 catalog. {} stars found", stars.len());
            let catalog = StarCatalog::new("gaia_dr3_catalog", stars);

            Ok(catalog)
        } else {
            Err(crate::Error::NoCatalogTable)
        }
    }

    /// Every star within `radius` **radians** of a position.
    ///
    /// For anything performance-sensitive, prefer the memory-mapped
    /// [`crate::index::StarTable`], which slices a HEALPix-sorted table instead
    /// of walking a tree.
    pub fn stars_within(&self, ra_dec: RaDec<f64>, radius: f64) -> Vec<(usize, &CatalogStar)> {
        if radius <= 0.0 {
            return Vec::new();
        }

        // The straight-line distance between two unit vectors an angle apart:
        // searching by it is exactly searching by angle, since one rises with
        // the other.
        let chord = 2.0 * (radius.min(std::f64::consts::PI) / 2.0).sin();

        self.tree
            .within::<SquaredEuclidean>(&Self::direction(ra_dec), chord * chord)
            .into_iter()
            .map(|hit| (hit.item as usize, &self.stars[hit.item as usize]))
            .collect()
    }

    fn direction(ra_dec: RaDec<f64>) -> [f64; 3] {
        let (sin_ra, cos_ra) = ra_dec.ra.radians().sin_cos();
        let (sin_dec, cos_dec) = ra_dec.dec.radians().sin_cos();
        [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec]
    }

    /// The star nearest a position.
    pub fn find_nearest_star(&self, ra_dec: RaDec<f64>) -> &CatalogStar {
        let nearest = self
            .tree
            .nearest_one::<SquaredEuclidean>(&Self::direction(ra_dec));
        &self.stars[nearest.item as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use latlong::{Declination, RightAscension};

    fn sample_stars() -> Vec<CatalogStar> {
        vec![
            CatalogStar {
                ra_dec: RaDec {
                    ra: RightAscension::from_degrees(10.0),
                    dec: Declination::from_degrees(-5.0),
                },
                id: 1,
                magnitude: 10.0,
                bp_magnitude: None,
                rp_magnitude: None,
            },
            CatalogStar {
                ra_dec: RaDec {
                    ra: RightAscension::from_degrees(20.0),
                    dec: Declination::from_degrees(0.0),
                },
                id: 2,
                magnitude: 10.0,
                bp_magnitude: None,
                rp_magnitude: None,
            },
            CatalogStar {
                ra_dec: RaDec {
                    ra: RightAscension::from_degrees(30.0),
                    dec: Declination::from_degrees(15.0),
                },
                id: 3,
                magnitude: 10.0,
                bp_magnitude: None,
                rp_magnitude: None,
            },
        ]
    }

    #[test]
    fn new_catalog_has_correct_name_and_len() {
        let stars = sample_stars();
        let catalog = StarCatalog::new("test_catalog", stars.clone());

        assert_eq!(catalog.len(), stars.len());
    }

    #[test]
    fn star_returns_correct_element() {
        let stars = sample_stars();
        let catalog = StarCatalog::new("test_catalog", stars.clone());

        let star = catalog.star(1).unwrap();
        assert_eq!(star, &stars[1]);
    }

    #[test]
    fn star_out_of_bounds_returns_none() {
        let stars = sample_stars();
        let catalog = StarCatalog::new("test_catalog", stars);

        assert!(catalog.star(100).is_none());
    }

    #[test]
    fn stars_iterator_yields_all_stars_in_order() {
        let stars = sample_stars();
        let catalog = StarCatalog::new("test_catalog", stars.clone());

        let collected: Vec<_> = catalog.stars_iter().cloned().collect();
        assert_eq!(collected, stars);
    }

    #[test]
    fn empty_catalog_works() {
        let catalog = StarCatalog::new("empty", Vec::new());

        assert_eq!(catalog.len(), 0);
        assert!(catalog.star(0).is_none());
        assert_eq!(catalog.stars_iter().count(), 0);
    }

    fn star_at(ra: f64, dec: f64, id: i64) -> CatalogStar {
        CatalogStar {
            ra_dec: RaDec {
                ra: RightAscension::from_degrees(ra),
                dec: Declination::from_degrees(dec),
            },
            id,
            magnitude: 10.0,
            bp_magnitude: None,
            rp_magnitude: None,
        }
    }

    fn at(ra: f64, dec: f64) -> RaDec<f64> {
        RaDec {
            ra: RightAscension::from_degrees(ra),
            dec: Declination::from_degrees(dec),
        }
    }

    /// Right ascension wraps at zero, and a search across that seam must not
    /// notice. Indexing by angle rather than direction missed these entirely.
    #[test]
    fn finds_stars_across_the_right_ascension_seam() {
        let catalog = StarCatalog::new(
            "seam",
            vec![
                star_at(359.5, 0.0, 1),
                star_at(0.5, 0.0, 2),
                star_at(180.0, 0.0, 3),
            ],
        );

        let found = catalog.stars_within(at(0.0, 0.0), 2.0f64.to_radians());
        let mut ids: Vec<i64> = found.iter().map(|(_, star)| star.id).collect();
        ids.sort_unstable();
        assert_eq!(ids, vec![1, 2], "the seam split the search");
    }

    /// Near a pole, a degree of right ascension is almost no distance at all.
    /// Treating it as a full degree makes a search there wildly wrong.
    #[test]
    fn searches_correctly_near_the_pole() {
        let catalog = StarCatalog::new(
            "pole",
            vec![
                // A degree apart in right ascension at 89.9 degrees north is
                // under two arcseconds of real separation.
                star_at(0.0, 89.9, 1),
                star_at(90.0, 89.9, 2),
                star_at(180.0, 89.9, 3),
                star_at(0.0, 80.0, 4),
            ],
        );

        let found = catalog.stars_within(at(0.0, 89.9), 1.0f64.to_radians());
        let mut ids: Vec<i64> = found.iter().map(|(_, star)| star.id).collect();
        ids.sort_unstable();
        assert_eq!(
            ids,
            vec![1, 2, 3],
            "stars around the pole should all be near"
        );
    }

    /// The search must agree with a brute-force scan, everywhere.
    #[test]
    fn agrees_with_a_brute_force_search() {
        use rand::{Rng, SeedableRng, rngs::StdRng};
        let mut rng = StdRng::seed_from_u64(11);

        let stars: Vec<CatalogStar> = (0..2000)
            .map(|id| {
                star_at(
                    rng.random_range(0.0..360.0),
                    rng.random_range(-1.0f64..1.0).asin().to_degrees(),
                    id,
                )
            })
            .collect();
        let catalog = StarCatalog::new("random", stars.clone());

        for _ in 0..50 {
            let centre = at(
                rng.random_range(0.0..360.0),
                rng.random_range(-1.0f64..1.0).asin().to_degrees(),
            );
            let radius = rng.random_range(0.01..0.5);

            let mut found: Vec<i64> = catalog
                .stars_within(centre, radius)
                .iter()
                .map(|(_, star)| star.id)
                .collect();
            found.sort_unstable();

            let mut expected: Vec<i64> = stars
                .iter()
                .filter(|star| {
                    realpix::angular_distance(star.unit_vector(), StarCatalog::direction(centre))
                        <= radius
                })
                .map(|star| star.id)
                .collect();
            expected.sort_unstable();

            assert_eq!(found, expected);
        }
    }

    #[test]
    fn finds_the_nearest_star_across_the_seam() {
        let catalog = StarCatalog::new("seam", vec![star_at(359.9, 0.0, 1), star_at(90.0, 0.0, 2)]);
        assert_eq!(catalog.find_nearest_star(at(0.05, 0.0)).id, 1);
    }

    #[test]
    fn a_colour_needs_both_magnitudes() {
        let mut star = star_at(0.0, 0.0, 1);
        assert_eq!(star.bp_rp(), None, "a star with neither has no colour");

        star.bp_magnitude = Some(2.4691198);
        assert_eq!(star.bp_rp(), None, "one magnitude is not a colour");

        star.rp_magnitude = Some(2.1307526);
        let colour = star.bp_rp().expect("both magnitudes give a colour");
        assert!((colour - 0.3383672).abs() < 1e-6, "colour was {colour}");
    }

    /// A missing magnitude is `None` rather than NaN partly for this: serde_json
    /// writes NaN as `null` and then refuses to read it back, so a catalogue
    /// with NaN in it would not survive a round trip through JSON.
    #[test]
    fn a_star_survives_a_round_trip_through_json() {
        let mut star = star_at(12.5, -3.25, 7);
        star.bp_magnitude = Some(2.47);

        let text = serde_json::to_string(&star).expect("serialises");
        let back: CatalogStar = serde_json::from_str(&text).expect("deserialises");
        assert_eq!(back, star);
        assert_eq!(back.rp_magnitude, None);
    }

    /// Catalogues written before there was anywhere to put colour must still
    /// read, without it.
    #[test]
    fn a_star_without_colour_fields_still_reads() {
        // The shape a catalogue written before the colour fields existed has:
        // the same JSON, with those two keys simply absent.
        let mut object: serde_json::Value =
            serde_json::to_value(star_at(12.5, -3.25, 7)).expect("serialises");
        let map = object.as_object_mut().expect("an object");
        map.remove("bp_magnitude");
        map.remove("rp_magnitude");

        let star: CatalogStar = serde_json::from_value(object).expect("deserialises");
        assert_eq!(star.id, 7);
        assert_eq!(star.bp_magnitude, None);
        assert_eq!(star.rp_magnitude, None);
    }

    #[test]
    fn catalog_name_is_preserved() {
        let catalog = StarCatalog::new("hipparcos", Vec::new());
        assert_eq!(catalog.name(), "hipparcos");
    }
}
