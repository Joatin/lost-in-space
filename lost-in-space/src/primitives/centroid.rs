use super::PixelPosition;

/// A struct representing the properties of a centroid in a dataset.
///
/// The `Centroid` struct encapsulates the properties of a centroid, including its position,
/// flux, and full width at half maximum (FWHM). This structure is commonly used in scientific
/// or image processing applications to describe features, such as peaks, in data.
///
/// # Fields
///
/// * `position` (`TangentPosition<f64>`):
///   Represents the position of the centroid in a coordinate system. The `TangentPosition`
///   is a generic type that holds the x and y coordinates (or other specialized coordinate data)
///   of the centroid.
///
/// * `flux` (`f64`):
///   The total flux (integrated strength or intensity) of the centroid. This value typically
///   represents the sum of the data values at the centroid, often used in astrophysics
///   or imaging contexts to indicate brightness or signal strength.
///
/// * `fwhm` (`f64`):
///   The full width at half maximum (FWHM) value of the centroid. This scalar quantifies
///   the spread or width of the data feature corresponding to the centroid, often used
///   for Gaussian profiles or similar distributions.
///
/// # Example
///
/// ```
/// use lost_in_space::primitives::Centroid;
/// use lost_in_space::primitives::PixelPosition;
///
/// // Create a new Centroid instance.
/// let centroid = Centroid {
///     position: PixelPosition { x: 1.5, y: 2.3 },
///     flux: 15.0,
///     fwhm: 3.2,
///     elongation: 1.0,
///     position_angle: 0.0,
///     saturated: false,
///     position_uncertainty: 0.1,
/// };
///
/// // Access centroid properties.
/// println!("Position: {:?}", centroid.position);
/// println!("Flux: {}", centroid.flux);
/// println!("FWHM: {}", centroid.fwhm);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Centroid {
    /// Where the star sits, in pixels, to sub-pixel precision.
    pub position: PixelPosition,
    /// Total brightness, in whatever units the frame carries: the
    /// background-subtracted sum over the star's aperture, with clipped pixels
    /// counted at the clipping level.
    ///
    /// Not calibrated against anything, so it means nothing on its own -- but
    /// it orders the stars in a frame by brightness, which is what picks the
    /// ones worth building quads from. It is the same sum whichever profile
    /// the star was measured with, so stars measured differently still order
    /// together.
    pub flux: f64,
    /// Full width at half maximum, in pixels: how big the star looks.
    pub fwhm: f64,
    /// Ratio of the star's major axis to its minor axis; 1.0 is round.
    ///
    /// Falls out of the profile fit for free, and is the number that says
    /// whether the mount was tracking properly: round stars mean it was,
    /// stretched ones mean it was not.
    pub elongation: f64,
    /// Direction of the major axis, in radians within `0..pi`.
    ///
    /// Meaningless for a round star. Where a whole frame's stars share an
    /// angle, that is the direction the image drifted during the exposure.
    pub position_angle: f64,
    /// Whether the star's core clipped, so its peak pixels carry no value.
    pub saturated: bool,
    /// Standard error of this position, in pixels.
    ///
    /// Comes from the curvature of the profile fit at its solution, so it
    /// accounts for everything that made the star hard to locate: faintness,
    /// a clipped core, too few pixels. An astrometric fit can then weight each
    /// star by how much it deserves to be believed instead of sorting stars
    /// into trusted and untrusted by some threshold.
    pub position_uncertainty: f64,
}

impl From<Centroid> for [f64; 2] {
    fn from(value: Centroid) -> Self {
        [value.position.x, value.position.y]
    }
}

impl From<&Centroid> for [f64; 2] {
    fn from(value: &Centroid) -> Self {
        [value.position.x, value.position.y]
    }
}
