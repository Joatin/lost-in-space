use crate::star::{DetectedStars, DetectionOptions};
use image::DynamicImage;

/// Finds and measures the stars in an ordinary image.
///
/// For frames that are not FITS -- a PNG or TIFF export, or anything already
/// decoded. The image is reduced to luminance, which is what star detection
/// works on in any case, and measured by the same path a monochrome FITS frame
/// takes.
///
/// A FITS frame should go through [`detect_stars_from_fits_image_hdu`] instead:
/// it keeps the sensor's own bit depth and colour filter layout, both of which
/// an exported image has usually thrown away.
///
/// [`detect_stars_from_fits_image_hdu`]: crate::star::detect_stars_from_fits_image_hdu
pub fn detect_stars_from_image(image: &DynamicImage) -> crate::Result<DetectedStars> {
    detect_stars_from_image_with(image, DetectionOptions::default())
}

/// [`detect_stars_from_image`], choosing how much effort to spend on each star.
pub fn detect_stars_from_image_with(
    image: &DynamicImage,
    options: DetectionOptions,
) -> crate::Result<DetectedStars> {
    use crate::star::internal::detect_stars_in_frame;
    use crate::star::internal::is_green::Mono;
    use image::{ImageBuffer, Luma};

    // Normalised luminance, matching what a FITS frame is reduced to, so
    // thresholds and the saturation level mean the same thing either way.
    let luma = image.to_luma32f();
    let (width, height) = (luma.width(), luma.height());
    let values: Vec<f64> = luma.into_raw().into_iter().map(f64::from).collect();
    let frame: ImageBuffer<Luma<f64>, Vec<f64>> =
        ImageBuffer::from_raw(width, height, values).ok_or(crate::Error::InvalidImageSize)?;

    detect_stars_in_frame(frame, Mono, options)
}
