use crate::primitives::Centroid;
use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::bayer_centroid::bayer_centroid;
use crate::star::internal::detection::Detection;
use crate::star::internal::frame::Frame;
use crate::star::internal::is_green::{BayerChannel, IsGreen};
use crate::star::internal::list_detected_stars_bayer::list_detected_stars_bayer;
use crate::star::internal::merge_duplicate_centroids::merge_duplicate_centroids;
use crate::star::internal::suppress_close_detections::suppress_close_detections;
use crate::star::{DetectedStars, DetectionOptions, ProfileFit};
use rayon::iter::{IndexedParallelIterator, IntoParallelRefIterator, ParallelIterator};

/// Detections closer than this are treated as one star.
///
/// Stars here are several pixels across, and a saturated core is flat, so one
/// bright star can peak at several pixels at once. Three pixels is narrower
/// than the stars themselves and leaves those duplicates in the list -- where,
/// being bright, they crowd the top of the brightness ordering that everything
/// downstream relies on.
const MIN_SEPARATION: u32 = 8;
const CENTROID_RADIUS: usize = 5;
/// Fitted centroids closer than this are one star measured twice.
///
/// Peaks are suppressed at `MIN_SEPARATION`, but a big saturated star peaks
/// further apart than that and every peak's fit lands on the same centre. Half
/// the suppression distance: two real stars that close would have been one
/// peak to begin with.
const MERGE_RADIUS: f64 = 4.0;

/// Finds and measures the stars in a frame.
///
/// Generic over the sensor layout, so a Bayer mosaic and a monochrome sensor
/// share one implementation: the layout only decides which pixels carry which
/// colour, and a mono sensor answers "all of them, one colour".
pub fn detect_stars_in_frame<F: Frame, T: IsGreen + BayerChannel + Copy + Send + Sync>(
    image: &F,
    layout: T,
    options: DetectionOptions,
) -> crate::Result<DetectedStars> {
    let background_map = BackgroundMap::build_from_bayer(image, 64, 0.5, Some(layout));

    let mut detections = list_detected_stars_bayer(image, &background_map, layout);
    suppress_close_detections(&mut detections, MIN_SEPARATION);

    // Every star gets a moments measurement first. It costs a hundredth of a
    // profile fit and yields the aperture flux, which is what the brightest
    // stars are chosen by when only some of them get the full fit. Choosing
    // them by detection signal to noise was tried and misses the point: the
    // peak pixel of every clipped star is the clipping level, so the ranking
    // cannot tell the frame's brightest stars apart from its merely saturated
    // ones, and those are exactly the ones a coarse quad is built from.
    let measure = |detection: &Detection, profile: ProfileFit| {
        bayer_centroid(
            image,
            &background_map,
            detection.x,
            detection.y,
            CENTROID_RADIUS,
            layout,
            profile,
        )
    };
    let located: Vec<(usize, Centroid)> = detections
        .par_iter()
        .enumerate()
        .filter_map(|(index, detection)| {
            measure(detection, ProfileFit::Moments).map(|centroid| (index, centroid))
        })
        .collect();

    let mut centroids: Vec<Centroid> = match options.profile {
        ProfileFit::Moments if options.shape_sample.is_none() => {
            located.into_iter().map(|(_, centroid)| centroid).collect()
        }
        profile => {
            let full = match options.shape_sample {
                Some(sample) if profile != ProfileFit::Full => sample,
                _ => 0,
            };
            let mut by_brightness = located;
            by_brightness.sort_by(|a, b| b.1.flux.total_cmp(&a.1.flux));
            by_brightness
                .par_iter()
                .enumerate()
                .filter_map(|(rank, (index, moments))| {
                    let wanted = if rank < full {
                        ProfileFit::Full
                    } else {
                        profile
                    };
                    if wanted == ProfileFit::Moments {
                        return Some(moments.clone());
                    }
                    measure(&detections[*index], wanted)
                })
                .collect()
        }
    };

    // Brightest first. FWHM was used for this, but it measures a star's width,
    // not its brightness -- and among many faint detections the widest are
    // bloated noise rather than the brightest stars. Every consumer here wants
    // brightness order, so sort by flux.
    centroids.sort_by(|c_1, c_2| c_2.flux.total_cmp(&c_1.flux));
    merge_duplicate_centroids(&mut centroids, MERGE_RADIUS);

    let average_fwhm = centroids.iter().map(|i| i.fwhm).sum::<f64>() / centroids.len() as f64;

    Ok(DetectedStars {
        centroids,
        average_fwhm,
        image_width: image.width(),
        image_height: image.height(),
    })
}
