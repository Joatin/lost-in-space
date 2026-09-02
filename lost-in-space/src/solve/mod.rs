//! Blind plate solving: turning an image into a position on the sky.

mod distortion;
mod fits_header;
mod image_quads;
mod solver;
mod wcs;

pub use self::distortion::{Distortion, MAX_ORDER};
pub use self::fits_header::{Card, FitsWcs, SipAxis};
pub use self::image_quads::{
    ImageQuad, ImageQuadOptions, ImageQuadSource, build_image_quads, select_stars,
};
pub use self::solver::{ScaleHint, Solution, SolveOptions, solve};
pub use self::wcs::Wcs;
