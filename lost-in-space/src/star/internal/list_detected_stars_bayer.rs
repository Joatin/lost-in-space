use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::detection::Detection;
use crate::star::internal::is_green::IsGreen;
use image::{ImageBuffer, Luma};
use rayon::iter::ParallelIterator;

/// Above this the sensor has clipped and the pixel carries no usable value.
pub const SATURATION: f64 = 0.90;

/// Detection threshold, in units of the local background noise.
///
/// A star has to stand this far above the sky to be counted. Set high, the
/// detector returns only a handful of stars per frame -- and a plate solver
/// needs the catalogue's stars, not merely some stars, so a threshold that
/// discards four fifths of the field is the difference between solving and not.
const DETECT_SIGMA: f64 = 15.0;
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

            // A saturated core is still a star, and usually one of the
            // brightest in the frame -- exactly the ones an index is built
            // from. Its position comes from the unsaturated wings instead of
            // being thrown away; see `green_centroid`.
            // One interpolation for both, since the map is sampled here for
            // every pixel of the frame.
            let background = bg_map.sample(x, y);
            let signal = value - background.bg;

            if signal <= 0.0 {
                return None;
            }

            let snr = signal / background.sigma.max(1e-6);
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

                // Strictly greater, so a flat saturated core still yields a
                // peak; the plateau's duplicates are collapsed afterwards by
                // `suppress_close_detections`.
                if image.get_pixel(nx, ny)[0] > value {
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
