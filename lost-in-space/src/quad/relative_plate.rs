use crate::quad::Transform;

/// A plate that has been solved relative to another plate.
#[derive(Debug, Clone)]
pub struct RelativePlate {
    /// Mean star size in the frame, in pixels.
    pub average_fwhm: f64,
    /// Width of the frame this was solved against, in pixels.
    pub image_width: u32,
    /// Height of the frame this was solved against, in pixels.
    pub image_height: u32,

    /// How to map the reference frame's pixels onto this one's.
    pub transform: Transform,
}
