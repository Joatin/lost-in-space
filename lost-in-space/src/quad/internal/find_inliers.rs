use crate::catalog::{CatalogStar, StarCatalog};
use crate::primitives::Centroid;
use crate::quad::internal::ra_dec_to_tangent::ra_dec_to_tangent;
use crate::quad::transform::Transform;
use latlong::RaDec;

pub fn find_inliers(
    star_catalog: &StarCatalog,
    centroids: &[Centroid],
    transform: &Transform,
    radius_px: f64,
    ra_dec0: RaDec<f64>,
) -> Vec<(Centroid, CatalogStar)> {
    // pixel → radians
    let radius_rad = radius_px * transform.scale;
    let r2 = radius_rad * radius_rad;

    let mut inliers = Vec::new();

    for c in centroids {
        let transformed_centroid = transform.apply_centroid(c);
        let ra_dec = transform.centroid_to_radec(c, ra_dec0);
        let star = star_catalog.find_nearest_star(ra_dec);

        // catalog star → tangent plane
        if let Some(point) = ra_dec_to_tangent(star.ra_dec, ra_dec0) {
            let dx = transformed_centroid.x - point.x;
            let dy = transformed_centroid.y - point.y;

            if (dx * dx + dy * dy).sqrt() <= r2 {
                inliers.push((c.clone(), star.clone()));
            }
        }
    }

    inliers
}
