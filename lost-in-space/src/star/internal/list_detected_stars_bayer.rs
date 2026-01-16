use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::detection::Detection;
use crate::star::internal::is_green::IsGreen;
use image::{ImageBuffer, Luma};
use rayon::iter::ParallelIterator;

const SATURATION: f64 = 0.90;
const DETECT_SIGMA: f64 = 40.0; // detection threshold
const NBR: [(i32, i32); 8] = [
    (-1, -1),
    (0, -1),
    (1, -1),
    (-1, 0),
    (1, 0),
    (-1, 1),
    (0, 1),
    (1, 1),
];

pub fn list_detected_stars_bayer<T: IsGreen + Send + Sync>(
    image: &ImageBuffer<Luma<f64>, Vec<f64>>,
    bg_map: &BackgroundMap,
    bayer_pattern: T,
) -> Vec<Detection> {
    image
        .par_enumerate_pixels()
        .filter_map(|(x, y, pixel)| {
            if !bayer_pattern.is_green(x, y) {
                return None;
            }

            let value = pixel[0];

            if value >= SATURATION {
                return None;
            };

            let signal = value - bg_map.at(x, y);

            if signal <= 0.0 {
                return None;
            }

            let snr = signal / bg_map.sigma_at(x, y).max(1e-6);
            if snr < DETECT_SIGMA {
                return None;
            }

            let mut is_peak = true;
            for (dx, dy) in NBR {
                let nx = x as i32 + dx;
                let ny = y as i32 + dy;

                if nx < 0 || ny < 0 || nx >= image.width() as i32 || ny >= image.height() as i32 {
                    continue;
                }

                let nx = nx as u32;
                let ny = ny as u32;

                if !bayer_pattern.is_green(nx, ny) {
                    continue;
                }

                if image.get_pixel(nx, ny)[0] >= value {
                    is_peak = false;
                    break;
                }
            }

            if is_peak {
                Some(Detection { x, y, snr })
            } else {
                None
            }
        })
        .collect::<Vec<Detection>>()
}
