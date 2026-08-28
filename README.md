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
  reference to the sky.
- **Optical distortion.** Fits and reports a polynomial lens model, and hands it
  back so it can be applied to other data from the same optics.
- **Star detection and photometry.** Profile fitting across all colours of a
  Bayer mosaic, with saturated cores handled rather than discarded.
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

Solving needs a sky index. Indexes are large derived data, so they are built
rather than shipped:

```sh
python3 tools/fetch_gaia.py          # Gaia DR3 from the GAVO mirror, ~3 h, 2.8 GB
cargo run --release -p index-builder -- \
    --catalogue ~/.cache/lost-in-space/gaia-dr3-g16 \
    --out       ~/.cache/lost-in-space/index-g12 \
    --max-magnitude 12               # ~45 s, 252 MB
```

Then:

```sh
lost-in-space index list             # what is installed, and what it covers
lost-in-space solve frame.fit        # finds the index automatically
```

Which index you need follows from your optics, and deeper is not automatically
better — an index built far past what your camera detects produces quads made of
stars it cannot see. See [docs/indexes.md](docs/indexes.md).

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

The `fits` feature adds FITS reading. Without it the library works from
[`image`](https://crates.io/crates/image) buffers and pre-detected star lists.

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

Blind and relative solving both work and are covered by 154 tests, including
end-to-end solves of real frames and simulated ones across a range of field
sizes, mirrored optics, saturated stars and missing detections.

Verified from about 1° to 100° of field. Narrower fields need a deeper index and
are not yet verified — see [docs/indexes.md](docs/indexes.md). Prebuilt indexes
are not yet hosted anywhere; for now, build them locally.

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
