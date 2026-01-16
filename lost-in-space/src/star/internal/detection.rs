/// A detected star in the image
#[derive(Debug, Clone)]
pub struct Detection {
    pub x: u32,
    pub y: u32,

    /// Signal to noise ratio
    pub snr: f64,
}
