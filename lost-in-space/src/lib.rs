#![cfg_attr(nightly, feature(doc_cfg))]
//! A library for detecting and analyzing astronomical sources in images.
//!
//! # Examples
//! ```no_run
//! use lost_in_space::plate_solve;
//! use lost_in_space::quad::generate_quads_from_detected_stars;
//! use lost_in_space::star::detect_stars_from_image;
//!  use image::DynamicImage;
//!
//! fn main() -> lost_in_space::Result<()> {
//!     let image = DynamicImage::new_rgb8(1024, 768);
//!     let detected_stars = detect_stars_from_image(&image)?;
//!
//!     let unresolved_plate = generate_quads_from_detected_stars(detected_stars)?;
//!
//!     plate_solve(&unresolved_plate)?;
//!
//!     Ok(())
//! }
//! ```

pub mod catalog;
mod error;
pub mod index;
mod plate_solve;
pub mod primitives;
pub mod quad;
mod result;
pub mod solve;
pub mod star;

pub use self::error::Error;
pub use self::plate_solve::plate_solve;
#[doc(inline)]
pub use self::quad::plate_solve_relative;
pub use self::result::Result;
