use crate::star::DetectedStars;
use image::{ImageBuffer, Luma};

pub fn detect_stars_from_fits_image_hdu_grayscale(
    _image: ImageBuffer<Luma<f64>, Vec<f64>>,
) -> crate::Result<DetectedStars> {
    todo!()
}
