use crate::star::internal::detect_stars_in_frame;
use crate::star::internal::frame::FitsFrame;
use crate::star::internal::is_green::Mono;
use crate::star::{DetectedStars, DetectionOptions};
use fits_io::hdu::ImageHDU;
use fits_io::image::{Image, ImageData};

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
    let Some(image) = hdu.read_image(0).map_err(crate::Error::FitsIoError)? else {
        return Err(crate::Error::NoImageInFitsFile);
    };

    // Measured in the type the file stores, normalised pixel by pixel as it is
    // read, rather than expanded into an `f64` copy of the whole frame first.
    match &image {
        Image::F64(data) => measure(data, options),
        Image::F32(data) => measure(data, options),
        Image::I32(data) => measure(data, options),
        Image::I16(data) => measure(data, options),
        Image::U8(data) => measure(data, options),
    }
}

fn measure<T: image::Primitive + Sync>(
    data: &ImageData<T>,
    options: DetectionOptions,
) -> crate::Result<DetectedStars> {
    let frame = FitsFrame::new(data);

    // A frame either names its colour filter array or has none, and a
    // monochrome sensor is just the case where every pixel is usable.
    match data.bayer_pattern() {
        Some(pattern) => detect_stars_in_frame(&frame, *pattern, options),
        None => detect_stars_in_frame(&frame, Mono, options),
    }
}
