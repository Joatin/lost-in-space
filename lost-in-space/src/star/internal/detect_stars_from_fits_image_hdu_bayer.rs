use crate::star::DetectedStars;
use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::green_centroid::green_centroid;
use crate::star::internal::list_detected_stars_bayer::list_detected_stars_bayer;
use crate::star::internal::suppress_close_detections::suppress_close_detections;
use fits_io::header::BayerPattern;
use image::{ImageBuffer, Luma};
use rayon::iter::IntoParallelRefIterator;
use rayon::iter::ParallelIterator;

const MIN_SEPARATION: u32 = 3;
const CENTROID_RADIUS: usize = 5;

pub fn detect_stars_from_fits_image_hdu_bayer(
    image: ImageBuffer<Luma<f64>, Vec<f64>>,
    bayer_pattern: BayerPattern,
) -> crate::Result<DetectedStars> {
    let background_map = BackgroundMap::build_from_bayer(&image, 64, 0.5, Some(bayer_pattern));

    let mut detections = list_detected_stars_bayer(&image, &background_map, bayer_pattern);
    suppress_close_detections(&mut detections, MIN_SEPARATION);

    let mut centroids = detections
        .par_iter()
        .filter_map(|detection| {
            green_centroid(
                &image,
                &background_map,
                detection.x,
                detection.y,
                CENTROID_RADIUS,
                bayer_pattern,
            )
        })
        .collect::<Vec<_>>();

    centroids.sort_by(|c_1, c_2| c_2.fwhm.partial_cmp(&c_1.fwhm).unwrap());

    let average_fwhm = centroids.iter().map(|i| i.fwhm).sum::<f64>() / centroids.len() as f64;

    Ok(DetectedStars {
        centroids,
        average_fwhm,
        image_width: image.width(),
        image_height: image.height(),
    })
}
