use crate::catalog::CatalogStar;
use crate::primitives::Centroid;
use crate::quad::internal::ra_dec_to_tangent::ra_dec_to_tangent;
use crate::quad::transform::Transform;
use latlong::{RaDec, TangentPosition};

pub fn refit_transform(
    inliers: &[(Centroid, CatalogStar)],
    ra_dec0: RaDec<f64>,
) -> Option<Transform> {
    if inliers.len() < 4 {
        return None;
    }

    // ------------------------------------------------------------
    // 1. Convert catalog stars → tangent plane
    // ------------------------------------------------------------
    let mut img_pts = Vec::with_capacity(inliers.len());
    let mut sky_pts = Vec::with_capacity(inliers.len());

    for (c, s) in inliers {
        img_pts.push((c.position.x, c.position.y));

        if let Some(position) = ra_dec_to_tangent(s.ra_dec, ra_dec0) {
            sky_pts.push(position);
        }
    }

    let n = img_pts.len() as f64;

    // ------------------------------------------------------------
    // 2. Compute centroids
    // ------------------------------------------------------------
    let mx = img_pts.iter().map(|p| p.0).sum::<f64>() / n;
    let my = img_pts.iter().map(|p| p.1).sum::<f64>() / n;
    let rx = sky_pts.iter().map(|p| p.x).sum::<f64>() / n;
    let ry = sky_pts.iter().map(|p| p.y).sum::<f64>() / n;

    // ------------------------------------------------------------
    // 3. Solve similarity transform (Umeyama-style)
    // ------------------------------------------------------------
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syx = 0.0;
    let mut syy = 0.0;
    let mut denom = 0.0;

    for ((ix, iy), TangentPosition { x: rxp, y: ryp }) in img_pts.iter().zip(sky_pts.iter()) {
        let dx = ix - mx;
        let dy = iy - my;
        let ex = rxp - rx;
        let ey = ryp - ry;

        sxx += dx * ex;
        sxy += dx * ey;
        syx += dy * ex;
        syy += dy * ey;

        denom += dx * dx + dy * dy;
    }

    if denom < 1e-12 {
        return None;
    }

    let theta = (sxy - syx).atan2(sxx + syy);
    let cos_t = theta.cos();
    let sin_t = theta.sin();

    let scale = ((sxx + syy).hypot(sxy - syx)) / denom;

    let tx = rx - scale * (cos_t * mx - sin_t * my);
    let ty = ry - scale * (sin_t * mx + cos_t * my);

    Some(Transform {
        scale,
        cos_t,
        sin_t,
        translate_x: tx,
        translate_y: ty,
    })
}
