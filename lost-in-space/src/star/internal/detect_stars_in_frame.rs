use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::bayer_centroid::bayer_centroid;
use crate::star::internal::is_green::{BayerChannel, IsGreen};
use crate::star::internal::list_detected_stars_bayer::list_detected_stars_bayer;
use crate::star::internal::suppress_close_detections::suppress_close_detections;
use crate::star::{DetectedStars, DetectionOptions};
use image::{ImageBuffer, Luma};
use rayon::iter::IntoParallelRefIterator;
use rayon::iter::ParallelIterator;

/// Detections closer than this are treated as one star.
///
/// Stars here are several pixels across, and a saturated core is flat, so one
/// bright star can peak at several pixels at once. Three pixels is narrower
/// than the stars themselves and leaves those duplicates in the list -- where,
/// being bright, they crowd the top of the brightness ordering that everything
/// downstream relies on.
const MIN_SEPARATION: u32 = 8;
const CENTROID_RADIUS: usize = 5;

/// Finds and measures the stars in a frame.
///
/// Generic over the sensor layout, so a Bayer mosaic and a monochrome sensor
/// share one implementation: the layout only decides which pixels carry which
/// colour, and a mono sensor answers "all of them, one colour".
pub fn detect_stars_in_frame<T: IsGreen + BayerChannel + Copy + Send + Sync>(
    image: ImageBuffer<Luma<f64>, Vec<f64>>,
    layout: T,
    options: DetectionOptions,
) -> crate::Result<DetectedStars> {
    let background_map = BackgroundMap::build_from_bayer(&image, 64, 0.5, Some(layout));

    let mut detections = list_detected_stars_bayer(&image, &background_map, layout);
    suppress_close_detections(&mut detections, MIN_SEPARATION);

    let mut centroids = detections
        .par_iter()
        .filter_map(|detection| {
            bayer_centroid(
                &image,
                &background_map,
                detection.x,
                detection.y,
                CENTROID_RADIUS,
                layout,
                options.profile,
            )
        })
        .collect::<Vec<_>>();

    // Brightest first. FWHM was used for this, but it measures a star's width,
    // not its brightness -- and among many faint detections the widest are
    // bloated noise rather than the brightest stars. Every consumer here wants
    // brightness order, so sort by flux.
    centroids.sort_by(|c_1, c_2| c_2.flux.total_cmp(&c_1.flux));

    let average_fwhm = centroids.iter().map(|i| i.fwhm).sum::<f64>() / centroids.len() as f64;

    Ok(DetectedStars {
        centroids,
        average_fwhm,
        image_width: image.width(),
        image_height: image.height(),
    })
}
