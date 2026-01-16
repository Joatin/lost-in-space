use crate::quad::Transform;

/// A plate that has been solved relative to another plate.
#[derive(Debug, Clone)]
pub struct RelativePlate {
    pub average_fwhm: f64,
    pub image_width: u32,
    pub image_height: u32,

    pub transform: Transform,
}
