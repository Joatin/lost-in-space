use crate::star::internal::detect_stars_in_frame;
use crate::star::internal::is_green::Mono;
use crate::star::{DetectedStars, DetectionOptions};
use fits_io::hdu::ImageHDU;

/// Detects stars from a FITS (Flexible Image Transport System) image HDU (Header Data Unit).
///
/// This function processes the provided FITS image HDU and detects stars in the image. The method
/// automatically determines whether the FITS image contains grayscale or Bayer-patterned data
/// and uses the appropriate processing method accordingly.
///
/// # Generic Parameters
/// * `T`: A type that implements the `ImageHDU` trait, representing the FITS image HDU to be processed.
///
/// # Arguments
/// * `hdu`: A reference to an object of type `T` that represents the FITS image HDU containing the image data.
///
/// # Returns
/// A `Result` containing `DetectedStars` if the star detection process is successful, or an error of type `crate::Error` in case of failure.
///
/// # Errors
/// This function will return an error in the following scenarios:
/// * If the FITS HDU does not contain any readable image data (`crate::Error::NoImageInFitsFile`).
/// * If there is an issue reading the image from the FITS HDU (`crate::Error::FitsIoError`).
///
/// # Example
/// ```rust
/// use lost_in_space::star::detect_stars_from_fits_image_hdu;
/// use lost_in_space::star::DetectedStars;
/// use fits_io::hdu::ImageHDU;
///
/// fn process_fits_image<T: ImageHDU>(hdu: T) -> lost_in_space::Result<DetectedStars> {
///     detect_stars_from_fits_image_hdu(&hdu)
/// }
/// ```
pub fn detect_stars_from_fits_image_hdu<T: ImageHDU>(hdu: &T) -> crate::Result<DetectedStars> {
    detect_stars_from_fits_image_hdu_with(hdu, DetectionOptions::default())
}

/// [`detect_stars_from_fits_image_hdu`], choosing how much effort to spend
/// measuring each star. See [`crate::star::ProfileFit`].
pub fn detect_stars_from_fits_image_hdu_with<T: ImageHDU>(
    hdu: &T,
    options: DetectionOptions,
) -> crate::Result<DetectedStars> {
    if let Some(image) = hdu
        .read_image(0)
        .map_err(|e| crate::Error::FitsIoError(e))?
    {
        // A frame either names its colour filter array or has none, and a
        // monochrome sensor is just the case where every pixel is usable.
        match image.bayer_pattern() {
            Some(pattern) => detect_stars_in_frame(image.normalized(), *pattern, options),
            None => detect_stars_in_frame(image.normalized(), Mono, options),
        }
    } else {
        Err(crate::Error::NoImageInFitsFile)
    }
}
