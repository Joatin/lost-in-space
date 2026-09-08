# Changelog

## 0.2.0 — 2026-09-08

Everything below is new since 0.1.0, which predates the index format, the
solver, and most of the crate.

### Breaking

- **The sky index format is version 3, and earlier files are refused.** A star
  record is 20 bytes rather than 32: the direction is three `f32` where it was
  three `f64`. A unit vector's components lie in `[-1, 1]`, where an `f32`
  resolves them to about a hundredth of an arcsecond -- some thirty times finer
  than the 0.28" to 0.43" residuals measured against real frames, so no solve
  can tell the difference. Version 2 added the `BP - RP` colour every matched
  star comes back with. Existing indexes must be rebuilt or re-fetched; the CLI
  names the file and the reason rather than reporting that no index was found.
- `Star::xyz` is a method rather than a field, returning the stored direction
  widened to `[f64; 3]`. The narrower storage is not part of the API, so a
  future change of precision need not be another breaking one.
- `Centroid::position` is a `PixelPosition` rather than a
  `latlong::TangentPosition`. It always held pixels, and a type whose name says
  tangent plane invited a mistake worth a factor of the plate scale.
- `UnresolvedPlate::quad_tree` is private. It exposed a `kiddo` structure that
  nothing outside its module read, which tied this crate's public API to that
  dependency's version.
- `Solution::quads_tried` counts the whole search rather than what one thread
  saw, so it varies a little between runs.
- `Centroid::flux` is the background-subtracted aperture sum for every profile,
  where the fitted profiles used to report their own integral. The field exists
  to order a frame's stars the way the catalogue does, and the aperture sum does
  that better -- one frame's solve went from 289 quads tried to 15 -- and it is
  the same quantity whichever profile a star was measured with, so a frame
  measured with several profiles still orders as one.
- `DetectionOptions` has grown `shape_sample`, so a struct literal needs
  `..Default::default()`. `UnresolvedPlate::centroids` is brightest first.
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
- **Published index series** and `lost-in-space index fetch`. **The whole series
  is published now, `g16` included.** It compresses to 3.0 GiB, over the 2 GiB
  a release asset can hold, so `index pack` cuts an archive into numbered parts
  and `index fetch` joins them back as it downloads -- the parts are slices of
  one compressed stream, so they are concatenated before zstd sees them and
  nothing but the unpacked index ever touches the disk. `g16` used to be listed
  as "build it locally" for want of this.
- **`lost-in-space index pack`** turns a built index into the assets it is
  published as: it verifies the index, compresses it, splits it if it must, and
  prints the manifest entry describing what it wrote, so the sizes the CLI
  quotes cannot drift from the files that were uploaded.
- Monochrome sensors and ordinary images, not only Bayer FITS frames.
- Relative solving at any rotation, including across a meridian flip.
- `lost-in-space-cli`, the `lost-in-space` binary. It lives in this repository
  rather than on crates.io for now, so it is installed from the git URL.

### Fixed

- `StarCatalog`'s search indexed positions as flat angles, so it missed
  everything across the right-ascension seam and was badly wrong near the
  poles. It indexes by unit vector now.
- Both `From<&CatalogStar> for [f64; 2]` impls returned right ascension in
  place of declination.
- Two panics on reachable paths: a NaN signal-to-noise while sorting
  detections, and an out-of-range reference index in `plate_solve_relative`.

### Performance

- **A blind solve of a 33-megapixel frame takes about 0.25 s** end to end, with
  or without the optics in the header, where it took 2 to 2.7 s. Three changes
  share most of the credit:
  - Image quads are produced as the search consumes them (`ImageQuadSource`),
    coarsest scale first. Every solve used to build two million and try a few
    hundred: a quarter of a second and a couple of hundred megabytes, gone.
  - Detection reads the frame in the type the file stores it, normalising each
    pixel as it goes, instead of expanding it into an `f64` copy first; the
    background map takes its medians by selection rather than sorting; and
    `DetectionOptions::for_solving`, which the CLI now uses, gives the
    brightest hundred stars the full elliptical fit and the rest a circular
    Gaussian. Detection went from 1.3 to 1.8 s per frame to 0.17 to 0.25 s at
    the same residual to within a few hundredths of an arcsecond.
    A moments-only faint tail was tried and dropped: forty milliseconds saved
    for a factor of three in the residual.
  - Centroids that land within four pixels of a brighter one are merged. A big
    saturated star peaks at both edges of its flat core, further apart than the
    peak suppression reaches, and every peak's fit converged on the same
    centre -- fifty to seventy stars per frame listed twice. The search tried
    3, 7 and 65 quads on the three test frames afterwards, against 289, 14 and
    5258 before.
- **A relative solve takes a third of a millisecond** after detection, where it
  took 95 ms. Quads come from the brightest three hundred stars of each frame,
  candidates are judged on the brightest five hundred against a tree of the
  other frame's brightest fifteen hundred, and a candidate that passes is
  refitted once more on those same five hundred. An unrelated pair is rejected in
  under a millisecond. The duplicate centroids above were most of the old cost:
  both frames carried the same ones, and their degenerate quads matched each
  other by shape at random, two hundred times before the true match. The
  reference frame of a batch now gets the identity outright rather than being
  matched against itself.
- The final refit uses the five hundred stars a candidate was judged on, rather
  than three thousand against a fresh tree of nine thousand. **1.06 ms to
  0.33 ms**, and the answer is *better*: measured over every one of the 10724
  stars the two test frames share, not over the stars the fit was given, it
  registers them at 0.749 px rms where the larger fit managed 0.775 px. Four
  parameters are already over-determined by five hundred stars, so the faint
  thousands beyond them added no constraint worth having -- only their poorer
  centroids, which pulled the fit about.
- Three smaller cuts, each a fifth to a half of its stage: the peak scan
  dismisses sky pixels against a per-tile floor before interpolating the
  background map; the background gather steps straight along the green sites
  rather than testing the layout at every pixel; and the distortion fit only
  re-projects the catalogue field when its edge correction has moved by more
  than a quarter of a pixel since the last time, rather than on every pass.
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
