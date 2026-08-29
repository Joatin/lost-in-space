[![Cargo Build & Test](https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml/badge.svg)](https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml)

# Lost in Space

Blind plate solving in Rust. Give it an image of the night sky and it tells you
where that image points — no starting guess, no orientation, no scale.

```sh
$ lost-in-space solve frame.fit
frame.fit: 6984x4660 px, 11313 stars detected
solved against index-g12 in 394ms
  centre        80.08529  33.96265
  field         5.167 x 3.448°
  plate scale   2.6634"/px
  roll          -87.993°
  mirrored      false
  matched       2458 stars (98.0 expected by chance)
  residual      0.363" rms over 205 fitted stars
  distortion    up to 4.98 px at the frame edge
```

## What it does

- **Blind solving.** Recovers position, orientation, plate scale and parity from
  the star pattern alone.
- **Relative solving.** Matches frames against each other, for stacking, without
  reference to the sky — including across a meridian flip, or between different
  nights and different optics.
- **Optical distortion.** Fits and reports a polynomial lens model, and hands it
  back so it can be applied to other data from the same optics.
- **Star detection and photometry.** Profile fitting across all colours of a
  Bayer mosaic, with saturated cores handled rather than discarded. Monochrome
  sensors and ordinary images work too.
- Pure Rust, parallel via [`rayon`](https://crates.io/crates/rayon), no runtime
  dependencies beyond the index files.

## Accuracy

On frames from a 247 mm lens and a Canon EOS 90D, solved blind:

| | |
|---|---|
| residual | **0.26" – 0.47"** rms, about 0.15 px |
| matched stars | ~2500, against ~100 expected by chance |
| time | ~0.4 s with the header's optics, a few seconds fully blind |

The distortion model measures the same lens across frames pointed at different
parts of the sky — 4.9 to 5.0 px at the frame edge — which is the check that it
describes the optics rather than the particular stars it was fitted to.

## Getting started

Solving needs a sky index — too large to ship in the crate, so it is downloaded:

```sh
cargo install --path cli
lost-in-space index fetch g12        # 193 MiB, verified after unpacking
lost-in-space solve frame.fit        # finds the index automatically
lost-in-space solve frame.fit --wcs  # and writes frame.wcs beside it
```

Which index you need follows from your optics, and **deeper is not better**: an
index built past what your camera detects is made of stars it cannot see, and it
is far slower on a wide field. Use the shallowest one that covers you.

| your field    | index | download |
|---------------|-------|----------|
| 2.5° - 117°   | `g12` | 193 MiB  |
| 1.2° - 5°     | `g14` | 914 MiB  |
| 0.6° - 2.5°   | `g16` | build it |

Indexes can also be built from scratch — the catalogue fetcher and builder are
included. See [docs/indexes.md](docs/indexes.md).

## As a library

```toml
[dependencies]
lost-in-space = { version = "0.1", features = ["fits"] }
```

```rust
use std::path::Path;

use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{solve, SolveOptions};
use lost_in_space::star::detect_stars_from_fits_image_hdu;

let index = SkyIndex::open(Path::new("/path/to/index-g12"))?;
let stars = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
let solution = solve(&index, &stars, &SolveOptions::default())?;

println!("{} {}", solution.ra_degrees, solution.dec_degrees);
let sky = solution.wcs.pixel_to_sky(100.0, 250.0);   // any pixel, any time
```

### Writing the solution out

A solution is only useful to the rest of a pipeline once it is written in the
form everything else reads — FITS WCS keywords:

```rust
let header = solution.to_fits(stars.image_width, stars.image_height).unwrap();

header.write_sidecar(Path::new("frame.wcs"))?;          // a .wcs sidecar
header.insert_into_fits(frame, Path::new("solved.fit"))?;  // or into a frame
for card in header.cards() { /* or place the keywords yourself */ }
```

The output is a gnomonic `CRVAL`/`CRPIX`/`CD` solution, with SIP `A`/`B` terms
when a distortion was fitted and `AP`/`BP` for the inverse, and reads correctly
in astropy, DS9, Aladin and anything else that speaks WCS.

`insert_into_fits` copies the frame with the solution in its own header. The
image data is untouched and keywords unrelated to pointing are kept, but any
describing a *previous* solution are dropped -- a stale `CROTA` beside a fresh
`CD` matrix is worse than either alone. Passing the source path as the
destination rewrites the frame, and it is replaced only once the new file is
complete. From the command line that is `--wcs` and `--embed`:

```sh
lost-in-space solve frame.fit --wcs           # writes frame.wcs
lost-in-space solve frame.fit --embed out.fit # a copy carrying its own WCS
```

`detect_stars_from_fits_image_hdu` handles both Bayer and monochrome frames.
For anything already decoded -- a PNG or TIFF export -- use
`detect_stars_from_image`, which needs no FITS support at all; the `fits`
feature only adds FITS reading.

## How it works

An index divides the sky with [HEALPix](https://github.com/Joatin/realpix) and
stores, for every region and several angular scales, the shapes made by groups
of four stars. Each shape is reduced to four numbers that do not change when the
image is rotated, scaled or moved, so the same four stars produce the same code
whatever the camera did.

Solving builds the same codes from the image and looks them up. A match is only
a hypothesis: it is turned into a full WCS and tested by projecting every
catalogue star in the implied field and counting how many land on a detection.
The number expected *by chance* is computed from the detection density, and a
solve is accepted only when the real count beats it by a wide margin **and** the
matched stars sit in a tight knot rather than scattered across the match radius.
That second test is what stops a wrong hypothesis at the wrong scale from
collecting enough coincidences to look convincing.

## Status

Blind and relative solving both work and are covered by 198 tests, including
end-to-end solves of real frames and simulated ones across a range of field
sizes, mirrored optics, saturated stars and missing detections.

Field sizes from 0.6° to 117° solve, given the right index; the measured
per-index ranges are in [docs/indexes.md](docs/indexes.md). Below about 0.3°
nothing solves, and the limit is the catalogue rather than the code — a G<16 cut
puts only sixty stars in a third of a degree.

Where solving fails it refuses rather than guessing. That is deliberate and
tested: a wrong answer that reports success is worse than no answer.

## Contributing

Contributions are welcome! Please open issues or pull requests on GitHub.

#### License

<sup>
Licensed under either of <a href="LICENSE-APACHE">Apache License, Version
2.0</a> or <a href="LICENSE-MIT">MIT license</a> at your option.
</sup>

<br>

<sub>
Unless you explicitly state otherwise, any contribution intentionally submitted
for inclusion in this crate by you, as defined in the Apache-2.0 license, shall
be dual licensed as above, without any additional terms or conditions.
</sub>
