# Sky indexes

Solving an image blind means matching star patterns against a precomputed index
of the whole sky. The index is large, derived data: it is built from a star
catalogue, not shipped inside the crate, and it is rebuildable in minutes.

## Which index you need

An index serves a range of **field sizes**, and which one you want follows from
your optics rather than from your camera. The field is
`sensor width / focal length`, in radians:

| focal length | sensor      | field | index |
|--------------|-------------|-------|-------|
| 14 mm        | full frame  | 76°   | `g12` |
| 50 mm        | full frame  | 39°   | `g12` |
| 247 mm       | APS-C       | 5.2°  | `g12` |
| 500 mm       | APS-C       | 2.6°  | `g12` |
| 1000 mm      | APS-C       | 1.3°  | `g12` |
| 2000 mm      | APS-C       | 0.64° | `g12` |
| 2000 mm      | 1/2.8" chip | 0.16° | `g14` |

`lost-in-space index list` prints what each installed index covers, and
`lost-in-space solve` picks among them automatically.

## The series

Each index is a magnitude cut of Gaia DR3, with positions propagated to a common
epoch. The cut is what sets the deepest layer, and therefore the narrowest field
the index can serve.

| index | magnitude | stars  | quads  | layers reach  | size   |
|-------|-----------|--------|--------|---------------|--------|
| `g12` | G < 12    | 3.1 M  | 4.2 M  | 0.46° - 117°  | 252 MB |
| `g14` | G < 14    | 16.8 M | 16.8 M | 0.23° - 117°  | 1.1 GB |
| `g16` | G < 16    | 76 M   | ~67 M  | 0.11° - 117°  | ~5 GB  |

`g12` covers essentially every amateur setup and is the one to install if you
install only one. The deeper indexes exist for long focal lengths on small
sensors, and cost an order of magnitude in size for each step.

### What "layers reach" means, and what is actually verified

The range above is the span of *quad sizes* the index holds. It is a necessary
condition, not a sufficient one: an index also has to put enough stars in the
frame, and toward the narrow end that becomes the binding constraint. `g14`
holds about 400 stars per square degree, which is a hundred stars in a one
degree field and only a dozen in a third of a degree.

Measured, by simulating frames from the index's own stars and solving them blind
(`examples/simulate_and_solve.rs`):

| field | `g12`        | `g14`        |
|-------|--------------|--------------|
| 5°    | solves       | solves       |
| 2.5°  | solves       | solves       |
| 1.2°  | solves       | solves       |
| 0.6°  | -            | not verified |
| 0.3°  | -            | too few stars |

Real frames of 5.2° solve against `g12` in about half a second, matching some
2500 catalogue stars with a residual under half an arcsecond.

The narrow end is **unverified rather than known-bad**. The simulation detects
only a subset of the index's own stars, which is realistic for a wide field --
where a camera sees roughly what the index holds -- but pessimistic for a narrow
one, where a long focal length reaches several magnitudes deeper than `g14` and
would detect essentially all of them. Confirming it needs either a real
narrow-field frame or a deeper index to simulate from.

### Why deeper is not simply better

An index describes stars at a particular density, and a camera can only match
stars it actually detects. Building the index from a catalogue much deeper than
the camera reaches produces quads made of stars the camera cannot see: a G<16
index tested against a 5° frame from a 247 mm lens yielded **0 usable quads out
of 4784**, because every one of them used stars fainter than that setup records.

So the magnitude cut is matched to the field size, not maximised. Use the
shallowest index that covers your field.

## Building one

The catalogue is fetched from the GAVO mirror of Gaia DR3 -- around three hours
and 2.8 GB, resumable, and only needed once:

```sh
python3 tools/fetch_gaia.py            # -> ~/.cache/lost-in-space/gaia-dr3-g16
```

Then build whichever cuts you want:

```sh
index-builder --catalogue ~/.cache/lost-in-space/gaia-dr3-g16 \
              --out      ~/.cache/lost-in-space/index-g12 \
              --max-magnitude 12
```

Building `g12` takes about a minute; `g14` about three. Every build verifies
itself against the checksums it writes, so a half-written index is caught at
build time rather than years later as a solve that quietly fails.

Useful flags:

- `--max-magnitude` — the cut, and so the narrowest field served
- `--epoch` — Julian year to propagate proper motions to (default 2026.0)
- `--depths` — build only these layers, for a smaller index over a narrower
  range of field sizes
- `--near RA DEC RADIUS` — restrict to a cone, for quick experiments

## Where they live

`lost-in-space` looks for indexes in, in order:

1. the `--index` argument
2. `$LOST_IN_SPACE_INDEXES`
3. `$XDG_CACHE_HOME/lost-in-space`, or `~/.cache/lost-in-space`

Any directory containing a `stars.lis` is an index; a directory *of* such
directories is an index store, and all of them are considered.

## What is in one

```
index-g12/
  stars.lis        every star, sorted by HEALPix cell, for verifying a match
  quads-d01.lis    one quad layer per scale, coarsest first
  ...
  quads-d06.lis
```

Both file types are memory-mapped and used in place -- there is no load step, so
opening a five gigabyte index costs the same as opening a small one. Each quad
layer records a checksum of the star table it was built against and refuses to
open beside a different one, because quads name stars by row number: mismatched
files would not fail, they would solve to the wrong part of the sky.
