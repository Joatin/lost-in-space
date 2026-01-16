//! Functions for detecting stars in images.

mod detect_stars_from_image;

#[cfg(feature = "fits")]
mod detect_stars_from_fits_image_hdu;
mod detected_stars;
mod internal;

pub use self::detect_stars_from_image::detect_stars_from_image;
pub use self::detected_stars::DetectedStars;

#[cfg(feature = "fits")]
pub use self::detect_stars_from_fits_image_hdu::detect_stars_from_fits_image_hdu;
