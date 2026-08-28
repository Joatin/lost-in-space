#[cfg(feature = "fits")]
mod detect_stars_from_fits_image_hdu_grayscale;

#[cfg(feature = "fits")]
mod detect_stars_from_fits_image_hdu_bayer;

#[cfg(feature = "fits")]
mod is_green;

mod background_map;
mod background_tile;
mod detection;
#[cfg(feature = "fits")]
mod list_detected_stars_bayer;
mod suppress_close_detections;

#[cfg(feature = "fits")]
mod psf;

#[cfg(feature = "fits")]
mod bayer_centroid;

#[cfg(feature = "fits")]
pub(super) use self::detect_stars_from_fits_image_hdu_grayscale::detect_stars_from_fits_image_hdu_grayscale;

#[cfg(feature = "fits")]
pub(super) use self::detect_stars_from_fits_image_hdu_bayer::detect_stars_from_fits_image_hdu_bayer;

#[cfg(feature = "fits")]
pub use self::list_detected_stars_bayer::SATURATION;
