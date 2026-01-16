use latlong::RaDec;

use crate::catalog::StarCatalog;
use crate::primitives::Centroid;
use crate::quad::transform::Transform;

pub fn compute_final_rms(
    star_catalog: &StarCatalog,
    centroids: &[Centroid],
    transform: &Transform,
    ra_dec: RaDec<f64>,
) -> f64 {
    let mut error = 0.0;
    let mut count = 0;

    for c in centroids {
        let tc_ra_dec = transform.centroid_to_radec(c, ra_dec);
        let ps = star_catalog.find_nearest_star(tc_ra_dec);

        let d = tc_ra_dec - ps.ra_dec;
        let d2 = d.ra.radians() * d.ra.radians() + d.dec.radians() * d.dec.radians();

        if d2 < 1.0 {
            error += d2;
            count += 1;
        }
    }

    if count == 0 {
        f64::INFINITY
    } else {
        (error / count as f64).sqrt()
    }
}
