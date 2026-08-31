# Changelog

## 0.2.0 — unreleased

Everything below is new since 0.1.0, which predates the index format, the
solver, and most of the crate.

### Breaking

- **The sky index format is version 2, and version 1 files are refused.** Star
  records carry a `BP - RP` colour, which fits in four bytes the record already
  spent on alignment, so an index is no larger than before. Existing indexes
  must be rebuilt or re-fetched; the CLI names the file and the reason rather
  than reporting that no index was found.
- `Centroid::position` is a `PixelPosition` rather than a
  `latlong::TangentPosition`. It always held pixels, and a type whose name says
  tangent plane invited a mistake worth a factor of the plate scale.
- `UnresolvedPlate::quad_tree` is private. It exposed a `kiddo` structure that
  nothing outside its module read, which tied this crate's public API to that
  dependency's version.
- `Solution::quads_tried` counts the whole search rather than what one thread
  saw, so it varies a little between runs.
- **`fits-io` is 0.2.** Its `ImageHDU` trait is a parameter of
  `detect_stars_from_fits_image_hdu`, so a crate that hands one over has to
  move to 0.2 alongside this one. Nothing this crate calls changed shape; the
  new version reads compressed images, writes them, and edits headers.

### Added

- **Blind plate solving** against a HEALPix sky index: position, orientation,
  plate scale and parity from the star pattern alone.
- **FITS WCS output.** `Wcs::to_fits` gives the keywords, `write_sidecar` a
  `.wcs` file, and `insert_into_fits` a copy of the frame carrying its own
  header. Gnomonic `CRVAL`/`CRPIX`/`CD`, with SIP `A`/`B` and `AP`/`BP` when a
  distortion was fitted. Verified against astropy.
- **Optical distortion**, fitted and reported as a polynomial model that can be
  applied to other frames from the same optics.
- **Colour.** Gaia `BP - RP` on every matched star, and
  `catalog::read_gaia_csv` for reading catalogue chunks directly, including the
  individual BP and RP magnitudes the index does not keep.
- **Published index series** and `lost-in-space index fetch`.
- Monochrome sensors and ordinary images, not only Bayer FITS frames.
- Relative solving at any rotation, including across a meridian flip.
- `lost-in-space-cli`, so the binary can be installed from crates.io.

### Fixed

- `StarCatalog`'s search indexed positions as flat angles, so it missed
  everything across the right-ascension seam and was badly wrong near the
  poles. It indexes by unit vector now.
- Both `From<&CatalogStar> for [f64; 2]` impls returned right ascension in
  place of declination.
- Two panics on reachable paths: a NaN signal-to-noise while sorting
  detections, and an out-of-range reference index in `plate_solve_relative`.

### Performance

- The index search runs in parallel, in batches that double so an early answer
  wastes little and a deep search still fills the machine. Three times faster
  on the slowest frame measured, returning the same solution as the serial
  search.
- Star detection dropped its green-only Moffat stage: 1.5 times faster *and*
  more accurate, because seeding the three-colour fit from the elliptical
  Gaussian starts it somewhere better than the best green-only profile does.
- The Moffat profile is computed with `exp` and `ln` rather than `powf`, and
  its jacobian shares one logarithm across three uses.
- A solve refuses an index far too deep for the field rather than grinding
  through it, which had been measured at over four minutes against a third of
  a second for the right index.

## 0.1.0 — 2026-01-16

First release.
