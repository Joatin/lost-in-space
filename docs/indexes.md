# Sky indexes

Solving an image blind means matching star patterns against a precomputed index
of the whole sky. The index is large, derived data: it is built from a star
catalogue, not shipped inside the crate, and it is rebuildable in minutes.

## Getting one

```sh
lost-in-space index available     # what exists
lost-in-space index fetch g12     # download and verify it
lost-in-space index list          # what is installed
```

`lost-in-space solve` then finds them itself.

## Which index you need

Which index follows from your optics. The field is `sensor width / focal
length`, in radians:

| focal length | sensor      | field | index |
|--------------|-------------|-------|-------|
| 14 mm        | full frame  | 76°   | `g12` |
| 50 mm        | full frame  | 39°   | `g12` |
| 247 mm       | APS-C       | 5.2°  | `g12` |
| 500 mm       | APS-C       | 2.6°  | `g12` |
| 1000 mm      | APS-C       | 1.3°  | `g14` |
| 2000 mm      | APS-C       | 0.64° | `g16` |

## The series

Each index is a magnitude cut of Gaia DR3, propagated to epoch J2026.0.

| index | magnitude | stars  | quads  | fields solved | download | installed |
|-------|-----------|--------|--------|---------------|----------|-----------|
| `g12` | G < 12    | 3.1 M  | 4.2 M  | 2.5° - 117°   | 155 MiB  | 217 MB    |
| `g14` | G < 14    | 16.8 M | 16.8 M | 1.2° - 5°     | 723 MiB  | 972 MB    |
| `g16` | G < 16    | 78 M   | 66 M   | 0.6° - 2.5°   | 3.0 GiB  | 4.0 GB    |

All three are published, `g16` included. It is larger than the 2 GiB a release
asset can hold, so it is split across numbered parts that `index fetch` joins
back on the way in — see [Publishing one](#publishing-one).

### Use the shallowest index that covers your field

Deeper is not better, in two separate ways.

An index built past what your camera detects is made of quads whose stars it
cannot see. A `g16` index tested against a 5° frame from a 247 mm lens yielded
**0 usable quads out of 4784** for exactly that reason.

And a deep index is slow on a wide field, because every candidate is verified
against every catalogue star in the implied field. At 5° that is some sixty
thousand stars per candidate: `g16` did not finish a five degree frame in ten
minutes, where `g12` solves one in half a second.

### The ranges are measured, not derived

An index's layers reach narrower than the range quoted. What binds first is how
many stars it puts in the frame -- solving wants a couple of hundred, and falls
off below that well before the geometry runs out. Measured by simulating frames
from each index's own stars and solving them blind, three pointings each
(`examples/simulate_and_solve.rs`):

| field | stars in frame | `g12` | `g14` | `g16` |
|-------|----------------|-------|-------|-------|
| 5.0°  | 789 / - / -    | 3/3   | -     | slow  |
| 2.5°  | 202 / 998 / -  | 3/3   | 3/3   | slow  |
| 1.2°  | 47 / 229 / 955 | 1/3   | 3/3   | 3/3   |
| 0.6°  | 11 / 57 / 248  | 0/3   | 0/3   | 3/3   |
| 0.3°  | - / 12 / 61    | -     | 0/3   | 1/3   |
| 0.15° | - / - / 14     | -     | -     | 0/3   |

Nothing solves below about 0.3°, and the reason is the catalogue rather than the
code: a G<16 cut puts only sixty stars in a 0.3° field. Going deeper means
distributing a substantially larger catalogue.

No failure in any of these runs was a wrong answer -- every one was an honest
refusal, which is the behaviour that matters.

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

On ten cores, `g12` takes 36 seconds, `g14` 85, and `g16` a little over six
minutes. Every build verifies itself against the checksums it writes, so a
half-written index is caught at build time rather than years later as a solve
that quietly fails.

Useful flags:

- `--max-magnitude` — the cut, and so the narrowest field served
- `--epoch` — Julian year to propagate proper motions to (default 2026.0)
- `--depths` — build only these layers, for a smaller index over a narrower
  range of field sizes
- `--near RA DEC RADIUS` — restrict to a cone, for quick experiments

## Publishing one

An index is published as a `.tar.zst` release asset. GitHub caps a single asset
at 2 GiB, and the deepest index is larger than that compressed, so `index pack`
cuts anything over the limit into numbered parts:

```sh
lost-in-space index pack ~/.cache/lost-in-space/index-g16 --out ./assets
```

It verifies the index first — a damaged file, or a directory holding files from
two different builds, is caught here rather than by whoever downloads it — then
writes the assets and prints the manifest entry describing them:

```
Verifying index-g16
Packing 4143 MB at zstd level 19
  index-g16.tar.zst.part00  1536 MB
  index-g16.tar.zst.part01  1536 MB
  index-g16.tar.zst.part02    13 MB
```

Upload every part to the release, then put the printed `download_bytes`,
`installed_bytes` and `parts` into `PUBLISHED` in
`lost-in-space/src/index/manifest.rs`. The part count is not cosmetic: it is how
`index fetch` knows how many requests to make.

**Cut the release tag before pointing the code at it.** `DEFAULT_BASE_URL` is
tagged by index format — `indexes-v3` for this one — and a build whose tag has
no assets behind it turns the first command in the README into a 404.

### Doing it by hand

The parts are consecutive slices of one compressed stream rather than archives
in their own right, so they have to be joined before anything decompresses
them. They are named to sort into the order they join in:

```sh
cat index-g16.tar.zst.part* | zstd -d | tar x -C ~/.cache/lost-in-space
```

A single-part index keeps the plain `index-g12.tar.zst` name, with no part
suffix to think about.

## What the chunks hold

`fetch_gaia.py` asks Gaia for the columns an index needs, plus the two
photometry bands:

| column | used for |
|---|---|
| `source_id` | the identifier a solved star can be looked up by |
| `ra`, `dec` | position at J2016.0 |
| `phot_g_mean_mag` | the magnitude the index is cut and thinned by |
| `pmra`, `pmdec` | proper motion, propagated to `--epoch` |
| `phot_bp_mean_mag`, `phot_rp_mean_mag` | colour |

The index stores position, G magnitude and the `BP - RP` colour, in a twenty
byte record: three `f32` for the direction, one for the magnitude, one for the
colour. A solve returns the colour on every matched star.

The individual BP and RP magnitudes are not kept, only their difference. For
those, read a catalogue chunk directly through
[`read_gaia_csv`](https://docs.rs/lost-in-space/latest/lost_in_space/catalog/fn.read_gaia_csv.html):

```rust
for star in read_gaia_csv(BufReader::new(GzDecoder::new(File::open(chunk)?)))? {
    if let (Some(bp), Some(rp)) = (star.bp_mag, star.rp_mag) {
        // BP - RP is the usual stand-in for temperature.
    }
}
```

Gaia leaves BP and RP empty for a fair share of faint sources — they need a
usable low-resolution spectrum, which is not always there — so both are
`Option<f32>`. A missing one stays missing rather than becoming zero, which
would read as an extraordinarily bright star.

Chunks are matched by column *name*, so a directory holding a mixture fetched
before and after the photometry columns were added reads correctly; the older
ones simply carry no colour. Re-fetching is the only way to add colour to
chunks already on disk, and that means downloading the catalogue again.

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
