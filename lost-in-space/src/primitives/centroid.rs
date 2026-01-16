use latlong::TangentPosition;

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
/// use latlong::TangentPosition;
///
/// // Create a new Centroid instance.
/// let centroid = Centroid {
///     position: TangentPosition { x: 1.5, y: 2.3 },
///     flux: 15.0,
///     fwhm: 3.2,
/// };
///
/// // Access centroid properties.
/// println!("Position: {:?}", centroid.position);
/// println!("Flux: {}", centroid.flux);
/// println!("FWHM: {}", centroid.fwhm);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Centroid {
    pub position: TangentPosition<f64>,
    pub flux: f64,
    pub fwhm: f64,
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
