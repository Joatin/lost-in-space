#![cfg_attr(nightly, feature(doc_cfg))]
#![warn(missing_docs)]
//! Blind plate solving: work out where an image of the night sky points, from
//! the star pattern alone.
//!
//! Solving needs a [sky index](index), which is built from a star catalogue
//! rather than shipped with the crate -- see `docs/indexes.md`.
//!
//! ```no_run
//! use std::path::Path;
//!
//! use lost_in_space::index::SkyIndex;
//! use lost_in_space::solve::{SolveOptions, solve};
//! use lost_in_space::star::detect_stars_from_image;
//!
//! # fn main() -> lost_in_space::Result<()> {
//! let index = SkyIndex::open(Path::new("/path/to/index-g12"))?;
//!
//! let image = image::open("frame.png").unwrap();
//! let stars = detect_stars_from_image(&image)?;
//! let solution = solve(&index, &stars, &SolveOptions::default())?;
//!
//! println!("centre {} {}", solution.ra_degrees, solution.dec_degrees);
//!
//! // The solution maps any pixel to the sky, and back.
//! let direction = solution.wcs.pixel_to_sky(512.0, 384.0);
//! # let _ = direction;
//! # Ok(())
//! # }
//! ```
//!
//! FITS frames should go through [`star::detect_stars_from_fits_image_hdu`]
//! instead, which keeps the sensor's bit depth and colour filter layout. It is
//! behind the `fits` feature.
//!
//! Frames can also be matched against each other without reference to the sky,
//! for stacking: see [`plate_solve_relative`].

/// Reading star catalogues, as the index builder does.
pub mod catalog;
mod error;
pub mod index;
/// Small shared types: measured stars, and the linear algebra behind the fits.
pub mod primitives;
/// Matching frames to each other by star pattern, without reference to the sky.
pub mod quad;
mod result;
pub mod solve;
pub mod star;

pub use self::error::Error;
#[doc(inline)]
pub use self::quad::plate_solve_relative;
pub use self::result::Result;
