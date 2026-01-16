use latlong::{RaDec, TangentPosition};

pub fn ra_dec_to_tangent(ra_dec: RaDec<f64>, ra_dec0: RaDec<f64>) -> Option<TangentPosition<f64>> {
    let ra = ra_dec.ra.radians();
    let dec = ra_dec.dec.radians();
    let ra0 = ra_dec0.ra.radians();
    let dec0 = ra_dec0.dec.radians();

    let dra = ra - ra0;

    let sin_dec = dec.sin();
    let cos_dec = dec.cos();
    let sin_dec0 = dec0.sin();
    let cos_dec0 = dec0.cos();

    let cos_c = sin_dec0 * sin_dec + cos_dec0 * cos_dec * dra.cos();

    // Point is behind the tangent plane
    if cos_c <= 0.0 {
        return None;
    }

    let x = cos_dec * dra.sin() / cos_c;
    let y = (cos_dec0 * sin_dec - sin_dec0 * cos_dec * dra.cos()) / cos_c;

    Some(TangentPosition { x, y })
}
