use crate::catalog::catalog_star::CatalogStar;
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use latlong::{Declination, RaDec, RightAscension};
use log::info;
use std::sync::Arc;

#[derive(Debug, Clone)]
pub struct StarCatalog {
    name: String,
    stars: Arc<Vec<CatalogStar>>,
    tree: Arc<ImmutableKdTree<f64, 2>>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
struct GaiaCatalogEntry {
    pub source_id: i64,
    pub ra: f64,
    pub dec: f64,
    pub phot_g_mean_mag: f32,
}

impl StarCatalog {
    pub fn new(name: &str, mut stars: Vec<CatalogStar>) -> Self {
        stars.sort_by(|star1, star2| star1.magnitude.total_cmp(&star2.magnitude));
        let slice = stars
            .iter()
            .map(|star| [star.ra_dec.ra.radians(), star.ra_dec.dec.radians()])
            .collect::<Vec<_>>();
        let tree = ImmutableKdTree::new_from_slice(&slice);
        Self {
            name: name.to_string(),
            stars: Arc::new(stars),
            tree: Arc::new(tree),
        }
    }

    pub fn star(&self, index: usize) -> Option<&CatalogStar> {
        self.stars.get(index)
    }

    pub fn stars_iter(&self) -> impl Iterator<Item = &CatalogStar> {
        self.stars.iter()
    }
    pub fn stars(&self) -> &[CatalogStar] {
        &self.stars
    }

    pub fn len(&self) -> usize {
        self.stars.len()
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    #[cfg(feature = "fits")]
    pub fn open_gaia_fits(path: &std::path::Path) -> crate::Result<Self> {
        use fits_io::Fits;
        use fits_io::hdu::BinTableHDU;

        let fits =
            fits_io::fs::FsFits::open(path).map_err(|e| crate::Error::FitsIoError(e.into()))?;

        let data_hdu = fits.extension_hdu(0).unwrap();
        if let fits_io::hdu::ExtensionHDU::BinTable(data_hdu) = data_hdu {
            let entries: Vec<GaiaCatalogEntry> = data_hdu
                .read_rows()
                .map_err(|e| crate::Error::FitsIoError(e.into()))?;

            let mut stars: Vec<CatalogStar> = entries
                .into_iter()
                .map(|entry| CatalogStar {
                    id: entry.source_id,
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
            Err(crate::Error::FitsIoError(
                "First extension must be a bin table".into(),
            ))
        }
    }

    pub fn stars_within(&self, ra_dec: RaDec<f64>, radius: f64) -> Vec<(usize, &CatalogStar)> {
        let nearest = self.tree.within::<SquaredEuclidean>(
            &[ra_dec.ra.radians(), ra_dec.dec.radians()],
            radius.to_radians(),
        );
        let stars = nearest
            .into_iter()
            .map(|i| (i.item as usize, &self.stars[i.item as usize]))
            .collect::<Vec<_>>();

        stars
            .into_iter()
            .filter_map(|(index, star)| {
                if star.angular_distance(ra_dec) < radius.to_radians() {
                    Some((index, star))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>()
    }

    pub fn find_nearest_star(&self, ra_dec: RaDec<f64>) -> &CatalogStar {
        let nearest = self
            .tree
            .nearest_one::<SquaredEuclidean>(&[ra_dec.ra.radians(), ra_dec.dec.radians()]);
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
            },
            CatalogStar {
                ra_dec: RaDec {
                    ra: RightAscension::from_degrees(20.0),
                    dec: Declination::from_degrees(0.0),
                },
                id: 2,
                magnitude: 10.0,
            },
            CatalogStar {
                ra_dec: RaDec {
                    ra: RightAscension::from_degrees(30.0),
                    dec: Declination::from_degrees(15.0),
                },
                id: 3,
                magnitude: 10.0,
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

    #[test]
    fn catalog_name_is_preserved() {
        let catalog = StarCatalog::new("hipparcos", Vec::new());
        assert_eq!(catalog.name(), "hipparcos");
    }
}
