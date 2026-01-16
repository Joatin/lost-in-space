use crate::catalog::StarCatalog;
use crate::primitives::Centroid;
use crate::quad::internal::compute_final_rms::compute_final_rms;
use crate::quad::internal::find_inliers::find_inliers;
use crate::quad::internal::refit_transform::refit_transform;
use crate::quad::transform::Transform;
use latlong::RaDec;

const RADII: &[f64] = &[12.0, 6.0, 3.0, 1.5, 0.8];
const MAX_RANSAC_ITER: usize = 30;
const MIN_INLIERS: usize = 20;

pub fn verify_candidate_adaptive(
    star_catalog: &StarCatalog,
    centroids: &[Centroid],
    initial: &Transform,
    ra_dec: RaDec<f64>,
) -> Option<(Transform, usize, f64)> {
    let centroids = &centroids[0..centroids.len().min(5000)];

    let mut transform = initial.clone();
    let mut last_inliers = 0;

    for &radius in RADII {
        let mut best: Option<(Transform, usize, f64)> = None;

        for _ in 0..MAX_RANSAC_ITER {
            let inliers = find_inliers(star_catalog, centroids, &transform, radius, ra_dec);

            if inliers.len() < MIN_INLIERS {
                continue;
            }

            let Some(refined) = refit_transform(&inliers, ra_dec) else {
                continue;
            };

            let mut error = 0.0;
            for (c, p) in &inliers {
                let tc_ra_dec = refined.centroid_to_radec(c, ra_dec);
                let dx = tc_ra_dec.ra - p.ra_dec.ra;
                let dy = tc_ra_dec.dec - p.ra_dec.dec;
                error += dx.radians() * dx.radians() + dy.radians() * dy.radians();
            }

            let rms = (error / inliers.len() as f64).sqrt();

            match &best {
                Some((_, n, e)) => {
                    if inliers.len() > *n || (inliers.len() == *n && rms < *e) {
                        best = Some((refined, inliers.len(), rms));
                    }
                }
                None => best = Some((refined, inliers.len(), rms)),
            }
        }

        let Some((best_transform, inliers, rms)) = best else {
            return None;
        };

        // 🔑 Critical adaptive rule
        if last_inliers > 0 && inliers < (last_inliers as f64 * 0.6) as usize {
            return None;
        }

        transform = best_transform;
        last_inliers = inliers;
        // Optional early exit
        if rms < 0.5 && inliers > 50 {
            break;
        }
    }

    Some((
        transform.clone(),
        last_inliers,
        compute_final_rms(star_catalog, centroids, &transform, ra_dec),
    ))
}
