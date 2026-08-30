use crate::primitives::Centroid;
use image::{DynamicImage, Rgb, RgbImage};
use imageproc::drawing::draw_filled_circle_mut;
use imageproc::drawing::draw_hollow_circle_mut;
use std::path::Path;

/// A structure that represents the results of star detection in an astronomical image.
///
/// The `DetectedStars` structure contains information about the detected stars in an image,
/// including their centroids, the average full width at half maximum (FWHM) of the stars,
/// and the dimensions of the image.
///
/// # Fields
/// - `centroids`:
///   A vector of `Centroid` structures representing the detected star positions in the image.
///   Each centroid contains the coordinates and possibly other data pertaining to a detected star.
///
/// - `average_fwhm`:
///   The average full width at half maximum (FWHM) of the detected stars. This is a measure of
///   the spread or "sharpness" of the detected stars, where lower values indicate sharper stars.
///
/// - `image_width`:
///   The width of the image in pixels. This represents the horizontal resolution of the
///   astronomical image that was analyzed.
///
/// - `image_height`:
///   The height of the image in pixels. This represents the vertical resolution of the
///   astronomical image that was analyzed.
///
/// # Example
/// ```
/// use lost_in_space::star::DetectedStars;
/// use lost_in_space::primitives::Centroid;
/// use lost_in_space::primitives::PixelPosition;
///
/// let detected_stars = DetectedStars {
///     centroids: vec![Centroid {
/// position: PixelPosition { x: 1.5, y: 2.3 },
/// flux: 15.0,
/// fwhm: 3.2,
/// elongation: 1.0,
/// position_angle: 0.0,
/// saturated: false,
/// position_uncertainty: 0.1,}],
///     average_fwhm: 2.5,
///     image_width: 1024,
///     image_height: 768,
/// };
///
/// println!("{:?}", detected_stars);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct DetectedStars {
    /// Every star found, brightest first.
    pub centroids: Vec<Centroid>,
    /// Mean star size across the frame, in pixels.
    ///
    /// A rough measure of focus and seeing, and what sets the match radius
    /// when frames are compared to each other.
    pub average_fwhm: f64,
    /// Width of the frame these were measured in, in pixels.
    pub image_width: u32,
    /// Height of the frame these were measured in, in pixels.
    pub image_height: u32,
}

impl DetectedStars {
    /// Saves a star-plotted image to the specified path. The image can optionally include
    /// a background image, and allow thresholds to customize star highlighting.
    ///
    /// # Parameters
    ///
    /// - `path`: The file path where the star-plotted image will be saved. This must implement
    ///   the `AsRef<Path>` trait.
    /// - `threshold`: An optional threshold value deciding how many stars (sorted by index)
    ///   will be marked with a specific color. Stars with an index below the threshold are
    ///   colored differently than stars above the threshold. If `None`, no threshold is applied.
    /// - `background_image`: An optional background image of type `RgbImage` on which the star
    ///   markers will be overlaid. If `None`, a new blank image is created with the dimensions
    ///   defined by `self.image_width` and `self.image_height`.
    ///
    /// # Behavior
    ///
    /// - If `background_image` is provided, its aspect ratio is compared to the aspect ratio
    ///   of the instance's `self.image_width` and `self.image_height`. If they do not match,
    ///   an error of type `crate::Error::InvalidImageAspectRatio` is returned.
    /// - When iterating through the `self.centroids`:
    ///     - If the index is below the `threshold` (if provided), the star marker is colored
    ///       green (`Rgb([0, 201, 81])`).
    ///     - If the index is above the `threshold`, the star marker is colored purple
    ///       (`Rgb([200, 0, 222])`) on the background image, or white (`Rgb([255, 255, 255])`)
    ///       on a blank image.
    /// - Marked stars are drawn as hollow or filled circles, depending on whether a background
    ///   image is provided:
    ///     - Hollow circles are used when overlaying on a `background_image`.
    ///     - Filled circles are used when no background image is provided.
    ///
    /// - The resulting image is saved to the provided `path` using the `DynamicImage::save`
    ///   method.
    ///
    /// # Returns
    ///
    /// - `Ok(())` if the image was saved successfully.
    /// - `Err` if an error occurs while saving the image or if the input parameters are invalid.
    ///
    /// # Errors
    ///
    /// The function will return an error in the following cases:
    /// - `crate::Error::InvalidImageAspectRatio`: When the aspect ratio of the provided
    ///   `background_image` does not match the aspect ratio of the image dimensions specified
    ///   by `self.image_width` and `self.image_height`.
    /// - Other errors related to file saving via `DynamicImage::save`.
    pub fn save_star_plotted_image(
        &self,
        path: &Path,
        threshold: Option<usize>,
        background_image: Option<RgbImage>,
    ) -> crate::Result<()> {
        let image = if let Some(mut image) = background_image {
            let aspect_ratio = self.image_width as f64 / self.image_height as f64;
            let image_aspect_ratio = image.width() as f64 / image.height() as f64;
            if aspect_ratio != image_aspect_ratio {
                return Err(crate::Error::InvalidImageAspectRatio);
            }

            let scale = image.width() as f64 / self.image_width as f64;

            for (index, centroid) in self.centroids.iter().enumerate() {
                let color = if index < threshold.unwrap_or(0) {
                    Rgb([0, 201, 81])
                } else {
                    Rgb([200, 0, 222])
                };
                draw_hollow_circle_mut(
                    &mut image,
                    (
                        (centroid.position.x * scale) as i32,
                        (centroid.position.y * scale) as i32,
                    ),
                    (centroid.flux * scale) as i32,
                    color,
                );
            }

            image
        } else {
            let mut image = RgbImage::new(self.image_width, self.image_height);
            for (index, centroid) in self.centroids.iter().enumerate() {
                let color = if index < threshold.unwrap_or(0) {
                    Rgb([0, 201, 81])
                } else {
                    Rgb([255, 255, 255])
                };
                draw_filled_circle_mut(
                    &mut image,
                    (centroid.position.x as i32, centroid.position.y as i32),
                    centroid.flux as i32,
                    color,
                );
            }

            image
        };

        let dynamic_image = DynamicImage::ImageRgb8(image);

        dynamic_image.save(path)?;

        Ok(())
    }
}
