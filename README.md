<p align="center">
  <img src="https://raw.githubusercontent.com/Joatin/lost-in-space/main/assets/brand/logo.svg" alt="lost-in-space" width="620">
</p>

<p align="center">
  <a href="https://crates.io/crates/lost-in-space"><img src="https://img.shields.io/crates/v/lost-in-space.svg" alt="crates.io"></a>
  <a href="https://docs.rs/lost-in-space"><img src="https://docs.rs/lost-in-space/badge.svg" alt="docs.rs"></a>
  <a href="https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml"><img src="https://github.com/Joatin/lost-in-space/actions/workflows/ci.yaml/badge.svg" alt="build"></a>
  <img src="https://img.shields.io/badge/rustc-1.88+-blue.svg" alt="minimum rustc 1.88">
  <img src="https://img.shields.io/badge/license-MIT%2FApache--2.0-blue.svg" alt="license">
</p>

Give it an image of the night sky and it tells you where that image points — no
starting guess, no orientation, no scale. Then it writes the answer as FITS WCS
keywords, so the rest of your pipeline can read it.

```sh
$ lost-in-space solve frame.fit
frame.fit: 6984x4660 px, 11248 stars detected
solved against index-g12 in 24.3ms
  centre        80.08530  33.96265
  mount said    80.51898  33.97922  (0.360° away)
  field         5.167 x 3.448°
  plate scale   2.6633"/px
  roll          -87.986°
  mirrored      false
  matched       2459 stars (97.5 expected by chance)
  residual      0.425" rms over 206 fitted stars
  distortion    up to 5.21 px at the frame edge
```

## What it does

- **Blind solving.** Recovers position, orientation, plate scale and parity from
  the star pattern alone.
- **Relative solving.** Matches frames against each other, for stacking, without
  reference to the sky — including across a meridian flip, or between different
  nights and different optics.
- **Optical distortion.** Fits and reports a polynomial lens model, and hands it
  back so it can be applied to other data from the same optics.
- **WCS output.** Writes the solution as FITS keywords — a `.wcs` sidecar or
  into the frame's own header — so astropy, DS9, Aladin and the rest can read
  it.
- **Star detection and photometry.** Profile fitting across all colours of a
  Bayer mosaic, with saturated cores handled rather than discarded. Monochrome
  sensors and ordinary images work too.
- **Colour.** Each matched star comes back with its Gaia `BP - RP`, carried in
  the index. Catalogue chunks can also be read directly, for the individual BP
  and RP magnitudes.
- Pure Rust, parallel via [`rayon`](https://crates.io/crates/rayon), no runtime
  dependencies beyond the index files.

## Accuracy

On frames from a 247 mm lens and a Canon EOS 90D, solved blind:

| | |
|---|---|
| residual | **0.28" – 0.43"** rms, 0.11 – 0.16 px |
| matched stars | 2200 – 2500, against ~100 – 130 expected by chance |
| time | about 0.25 s end to end, with or without the header's optics |

The distortion model measures the same lens across frames pointed at different
parts of the sky — 4.90 to 5.20 px at the frame edge — which is the check that it
describes the optics rather than the particular stars it was fitted to.

## Getting started

Solving needs a sky index — too large to ship in the crate, so it is downloaded:

```sh
cargo install --git https://github.com/Joatin/lost-in-space lost-in-space-cli
lost-in-space index fetch g12        # 155 MiB, verified after unpacking
lost-in-space solve frame.fit        # finds the index automatically
lost-in-space solve frame.fit --wcs  # and writes frame.wcs beside it
```

Which index you need follows from your optics, and **deeper is not better**: an
index built past what your camera detects is made of stars it cannot see, and it
is far slower on a wide field. Use the shallowest one that covers you.

| your field    | index | download |
|---------------|-------|----------|
| 2.5° - 117°   | `g12` | 155 MiB  |
| 1.2° - 5°     | `g14` | 723 MiB  |
| 0.6° - 2.5°   | `g16` | 3.0 GiB  |

These are measured ranges, not geometric ones. `lost-in-space index list` prints
what an index's layers *reach*, which is wider at both ends — every index holds
a coarse layer spanning most of the sky, so all of them look able to serve any
field. Reaching is not solving. Below its range an index puts too few stars in
the frame to verify a match; above it, every hypothesis is checked against tens
of thousands of catalogue stars, and a solve that takes a third of a second
against the right index has been measured at over four minutes against one four
magnitudes too deep.

Given a scale hint, solving refuses that second case outright rather than
grinding — see `SolveOptions::max_stars_in_field` to raise or lift the limit.

Indexes can also be built from scratch. The catalogue fetcher and the builder
live in this repository rather than on crates.io, since they are only useful
together — clone it and see [docs/indexes.md](docs/indexes.md).

## As a library

```toml
[dependencies]
lost-in-space = { version = "0.2", features = ["fits"] }
```

The `fits` feature adds FITS reading. Without it the crate still detects stars
in ordinary images and solves them, with no FITS dependency at all.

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
For anything already decoded — a PNG or TIFF export — use
`detect_stars_from_image`.

### Colour, and reading the catalogue

The index carries each star's `BP - RP` colour, so a solve hands it back for
every matched star:

```rust
for star in &solution.matched {
    println!("{} at {:?}, G {:.2}, BP-RP {:?}", star.id, star.pixel, star.magnitude, star.colour);
}
```

Colour is four of the twenty bytes a star record spends — about 310 MB on a
G<16 table. Worth it: the alternative is re-reading the catalogue chunk a star
came from, which costs a great deal more than that.

For anything the index does not keep — the individual BP and RP magnitudes,
proper motions — read the catalogue chunks directly:

```rust
use lost_in_space::catalog::read_gaia_csv;

for star in read_gaia_csv(BufReader::new(GzDecoder::new(File::open(chunk)?)))? {
    if let (Some(bp), Some(rp)) = (star.bp_mag, star.rp_mag) {
        println!("{} is {:.3} in BP - RP", star.id, bp - rp);
    }
}
```

It takes any `BufRead`, so the caller chooses the decompression and the crate
carries no compression dependency. Columns are matched by name, so chunks
fetched before a column existed still read — without it, rather than wrongly.

BP and RP are `Option<f32>`: Gaia has no usable spectrum for some sources, and a
missing magnitude that became zero would read as an extraordinarily bright star.
At the G<16 cut about 99.5% of stars carry both.

Full API documentation is on [docs.rs](https://docs.rs/lost-in-space).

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

Blind and relative solving both work and are covered by 222 tests, including
end-to-end solves of real frames and simulated ones across a range of field
sizes, mirrored optics, saturated stars and missing detections.

Field sizes from 0.6° to 117° solve, given the right index; the measured
per-index ranges are in [docs/indexes.md](docs/indexes.md). Below about 0.3°
nothing solves, and the limit is the catalogue rather than the code — a G<16 cut
puts only sixty stars in a third of a degree.

Where solving fails it refuses rather than guessing. That is deliberate and
tested: a wrong answer that reports success is worse than no answer.

## Contributing

Contributions are welcome — please open an issue or a pull request.

The repository is a workspace: `lost-in-space` is the library, `cli` the
command-line tool, and `index-builder` turns a catalogue into an index.
`cargo test --all-features` runs everything, though the tests that solve real
frames need the Gaia catalogue described in
[docs/indexes.md](docs/indexes.md) and skip without it.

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
