use crate::quad::Transform;
use crate::quad::internal::CentroidMatch;

pub fn refine_transform(inliers: &[&CentroidMatch]) -> Option<Transform> {
    if inliers.len() < 3 {
        return None;
    }

    let n = inliers.len() as f64;

    let mx = inliers.iter().map(|m| m.centroid_a.position.x).sum::<f64>() / n;
    let my = inliers.iter().map(|m| m.centroid_a.position.y).sum::<f64>() / n;
    let nx = inliers.iter().map(|m| m.centroid_b.position.x).sum::<f64>() / n;
    let ny = inliers.iter().map(|m| m.centroid_b.position.y).sum::<f64>() / n;

    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syx = 0.0;
    let mut syy = 0.0;
    let mut denom = 0.0;

    for m in inliers {
        let ax = m.centroid_a.position.x - mx;
        let ay = m.centroid_a.position.y - my;
        let bx = m.centroid_b.position.x - nx;
        let by = m.centroid_b.position.y - ny;

        sxx += ax * bx;
        sxy += ax * by;
        syx += ay * bx;
        syy += ay * by;

        denom += ax * ax + ay * ay;
    }

    if denom < 1e-6 {
        return None;
    }

    let theta = (sxy - syx).atan2(sxx + syy);
    let scale = ((sxx + syy).hypot(sxy - syx)) / denom;

    let cos_t = theta.cos();
    let sin_t = theta.sin();

    Some(Transform {
        scale,
        cos_t,
        sin_t,
        translate_x: nx - scale * (cos_t * mx - sin_t * my),
        translate_y: ny - scale * (sin_t * mx + cos_t * my),
    })
}
