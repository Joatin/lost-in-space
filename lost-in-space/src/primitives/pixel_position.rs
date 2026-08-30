/// A position in an image, in pixels.
///
/// Distinct from `latlong::TangentPosition`, which this crate uses for the
/// gnomonic tangent plane. The two are both a pair of `f64`s and neither the
/// compiler nor a reader can tell them apart by shape, but confusing them is a
/// factor of the plate scale -- thousands, for a typical camera. Having a
/// separate type means the mistake does not compile.
///
/// Pixel coordinates here are zero-based, with `(0.0, 0.0)` the centre of the
/// first pixel. FITS numbers the same pixel `(1.0, 1.0)`, which is why writing
/// a WCS adds one; see [`crate::solve::FitsWcs`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct PixelPosition {
    /// Distance across the frame, in pixels.
    pub x: f64,
    /// Distance down the frame, in pixels.
    pub y: f64,
}

impl PixelPosition {
    /// A position at `(x, y)`.
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// The distance to another position, in pixels.
    pub fn distance_to(&self, other: Self) -> f64 {
        (self.x - other.x).hypot(self.y - other.y)
    }
}

impl From<PixelPosition> for [f64; 2] {
    fn from(value: PixelPosition) -> Self {
        [value.x, value.y]
    }
}

impl From<[f64; 2]> for PixelPosition {
    fn from(value: [f64; 2]) -> Self {
        Self {
            x: value[0],
            y: value[1],
        }
    }
}
