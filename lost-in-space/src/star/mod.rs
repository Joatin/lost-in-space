//! Functions for detecting stars in images.

mod detect_stars_from_image;

#[cfg(feature = "fits")]
mod detect_stars_from_fits_image_hdu;
mod detected_stars;
mod detection_options;
mod internal;

pub use self::detect_stars_from_image::{detect_stars_from_image, detect_stars_from_image_with};
pub use self::detected_stars::DetectedStars;
pub use self::detection_options::{DetectionOptions, ProfileFit};

#[cfg(feature = "fits")]
pub use self::detect_stars_from_fits_image_hdu::{
    detect_stars_from_fits_image_hdu, detect_stars_from_fits_image_hdu_with,
};

/// Normalised value at and above which a pixel has clipped.
pub use self::internal::SATURATION;
