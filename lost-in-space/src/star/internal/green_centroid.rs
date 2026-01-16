use crate::primitives::Centroid;
use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::is_green::IsGreen;
use image::{ImageBuffer, Luma};
use latlong::TangentPosition;

pub fn green_centroid<T: IsGreen + Send + Sync>(
    image: &ImageBuffer<Luma<f64>, Vec<f64>>,
    bg_map: &BackgroundMap,
    x0: u32,
    y0: u32,
    radius: usize,
    pattern: T,
) -> Option<Centroid> {
    let width = image.width();
    let height = image.height();

    let mut sum_w = 0.0;
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut sum_xx = 0.0;
    let mut sum_yy = 0.0;

    for dy in -(radius as isize)..=(radius as isize) {
        for dx in -(radius as isize)..=(radius as isize) {
            let x = x0 as isize + dx;
            let y = y0 as isize + dy;

            if x < 0 || y < 0 || x >= width as isize || y >= height as isize {
                continue;
            }

            let x = x as u32;
            let y = y as u32;

            if !pattern.is_green(x, y) {
                continue;
            }

            let v = image.get_pixel(x, y)[0] - bg_map.at(x, y);
            if v <= 0.0 {
                continue;
            }

            let xf = x as f64;
            let yf = y as f64;

            sum_w += v;
            sum_x += v * xf;
            sum_y += v * yf;
            sum_xx += v * xf * xf;
            sum_yy += v * yf * yf;
        }
    }

    if sum_w <= 0.0 {
        return None;
    }

    let cx = sum_x / sum_w;
    let cy = sum_y / sum_w;

    // Reject insane centroids
    if (cx - x0 as f64).abs() > radius as f64 || (cy - y0 as f64).abs() > radius as f64 {
        return None;
    }

    // ------------------------------------------------------------
    // Second moments → FWHM (Gaussian assumption)
    // ------------------------------------------------------------
    let var_x = sum_xx / sum_w - cx * cx;
    let var_y = sum_yy / sum_w - cy * cy;

    if var_x <= 0.0 || var_y <= 0.0 {
        return None;
    }

    let sigma = ((var_x + var_y) * 0.5).sqrt();
    let fwhm = 2.355 * sigma;

    Some(Centroid {
        position: TangentPosition { x: cx, y: cy },
        flux: sum_w,
        fwhm,
    })
}
