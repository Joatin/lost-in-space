//! The global star table: every catalogue star, ordered for spatial slicing.
//!
//! # Why the ordering matters
//!
//! Stars are sorted by their HEALPix NESTED index. NESTED numbering is
//! hierarchical, so the children of a cell occupy a contiguous run of indices
//! at every deeper order. One sort therefore makes *every* cell at *every*
//! depth a contiguous slice of one array -- no per-depth hashing, no per-layer
//! rebuild, and a cone search that resolves to a handful of `memcpy`-shaped
//! reads. It is the single decision the index's speed rests on.
//!
//! Within a cell, stars are ordered brightest first, so thinning a cell down to
//! its brightest few is a prefix of the slice rather than a sort.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use memmap2::Mmap;
use rayon::prelude::*;
use realpix::{Vec3, nested};

use super::format::{FORMAT_VERSION, STAR_MAGIC, Star, StarTableHeader};
use crate::Error;

/// Records are cast in place out of the mapping, so each section has to begin
/// on a boundary its element type can be read from. Two places need it: the
/// `u32` offset table has an odd length, and the 20-byte [`Star`] record leaves
/// the `u64` identifiers that follow it on a 4-byte boundary whenever the star
/// count is odd. Either would be a panic in `cast_slice` rather than a wrong
/// answer, but only on the tables that happen to land badly.
const SECTION_ALIGN: usize = 8;

const fn align_up(offset: usize) -> usize {
    offset.next_multiple_of(SECTION_ALIGN)
}

/// Milliarcseconds per year, expressed in radians per year.
const MAS_PER_YEAR: f64 = std::f64::consts::PI / (180.0 * 3_600_000.0);

/// A star as it arrives from the catalogue, before any processing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RawStar {
    /// Catalogue identifier, kept so a solved star can be looked up again.
    pub id: u64,
    /// Right ascension at the catalogue's own epoch, in degrees.
    pub ra_deg: f64,
    /// Declination at the catalogue's own epoch, in degrees.
    pub dec_deg: f64,
    /// Gaia G magnitude.
    pub mag: f32,
    /// Proper motion in right ascension, already multiplied by `cos(dec)`,
    /// in milliarcseconds per year. Zero when the catalogue has no value.
    pub pm_ra_cos_dec: f32,
    /// Proper motion in declination, in milliarcseconds per year.
    pub pm_dec: f32,
    /// Mean magnitude in Gaia's blue photometer band, if the catalogue has one.
    ///
    /// `None` for a good share of faint sources: BP and RP need a spectrum, and
    /// Gaia does not always have a usable one. Absent rather than zero, because
    /// a magnitude of zero is a very bright star and would be believed.
    pub bp_mag: Option<f32>,
    /// Mean magnitude in Gaia's red photometer band, if the catalogue has one.
    pub rp_mag: Option<f32>,
}

/// How to build a star table.
#[derive(Debug, Clone, Copy)]
pub struct StarTableOptions {
    /// HEALPix order the cell offset table is built at.
    ///
    /// Sets the granularity of a cone search: order 8 gives 0.23-degree cells,
    /// which is a good match for the fields this index targets, and an offset
    /// table of only 3 MB.
    pub order: u8,
    /// Julian year to propagate positions to.
    pub epoch: f64,
    /// Julian year the catalogue's own positions refer to (J2016.0 for Gaia DR3).
    pub catalogue_epoch: f64,
}

impl Default for StarTableOptions {
    fn default() -> Self {
        Self {
            order: 8,
            epoch: 2026.0,
            catalogue_epoch: 2016.0,
        }
    }
}

/// Converts a catalogue position to a unit vector at the requested epoch.
///
/// Proper motion is applied as a displacement in the tangent plane at the
/// star's own position, rather than by adding `pm_ra / cos(dec)` to the right
/// ascension. The tangent-plane form has no singularity at the pole, where the
/// `cos(dec)` division diverges and a fast-moving circumpolar star would
/// otherwise be thrown across the sky.
pub fn position_at_epoch(star: &RawStar, years: f64) -> Vec3 {
    let ra = star.ra_deg.to_radians();
    let dec = star.dec_deg.to_radians();
    let (sin_ra, cos_ra) = ra.sin_cos();
    let (sin_dec, cos_dec) = dec.sin_cos();

    let position = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];

    let east = [-sin_ra, cos_ra, 0.0];
    let north = [-sin_dec * cos_ra, -sin_dec * sin_ra, cos_dec];

    let along_east = f64::from(star.pm_ra_cos_dec) * MAS_PER_YEAR * years;
    let along_north = f64::from(star.pm_dec) * MAS_PER_YEAR * years;

    let moved = [
        position[0] + along_east * east[0] + along_north * north[0],
        position[1] + along_east * east[1] + along_north * north[1],
        position[2] + along_east * east[2] + along_north * north[2],
    ];

    normalise(moved).unwrap_or(position)
}

/// Writes a star table to `path`.
///
/// Peak memory is roughly 36 bytes per star -- about 2.8 GB for a G<16 Gaia
/// subset. The sort is in place, so that is the whole cost; a catalogue large
/// enough to exceed available memory would need chunking into an external
/// merge, which the format already supports since chunks would simply be
/// concatenated in cell order.
pub fn write_star_table(
    stars: Vec<RawStar>,
    options: StarTableOptions,
    path: &Path,
) -> crate::Result<()> {
    let layer = nested::checked_get(options.order).map_err(|_| Error::InvalidIndexOrder)?;
    let years = options.epoch - options.catalogue_epoch;

    // Key each star by cell, then by brightness, so a cell's slice is already
    // ordered for thinning.
    let mut keyed: Vec<(u64, f32, Star, u64)> = stars
        .into_par_iter()
        .map(|raw| {
            let colour = match (raw.bp_mag, raw.rp_mag) {
                (Some(bp), Some(rp)) => Some(bp - rp),
                _ => None,
            };
            let star = Star::with_colour(position_at_epoch(&raw, years), raw.mag, colour);
            // Hash the position as *stored*, not as computed. The two differ by
            // a hundredth of an arcsecond, which is nothing anywhere except at
            // a cell boundary -- and there it would put a star in one cell here
            // and in its neighbour when a reader recomputes the hash from the
            // file. Quad layers assume those agree.
            (layer.hash_vec(star.xyz()), raw.mag, star, raw.id)
        })
        .collect();

    keyed.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));

    let n_cells = layer.n_hash() as usize;
    let mut offsets = vec![0u32; n_cells + 1];
    for (cell, _, _, _) in &keyed {
        offsets[*cell as usize + 1] += 1;
    }
    for index in 0..n_cells {
        offsets[index + 1] += offsets[index];
    }

    // Over the whole catalogue, not the ends of the array: it is sorted by
    // cell first, so its first and last entries say nothing about magnitude.
    let mag_min = keyed
        .par_iter()
        .map(|entry| entry.1)
        .reduce(|| f32::INFINITY, f32::min);
    let mag_max = keyed
        .par_iter()
        .map(|entry| entry.1)
        .reduce(|| f32::NEG_INFINITY, f32::max);

    let star_records: Vec<Star> = keyed.iter().map(|entry| entry.2).collect();
    let ids: Vec<u64> = keyed.iter().map(|entry| entry.3).collect();
    drop(keyed);

    let offsets_bytes: &[u8] = bytemuck::cast_slice(&offsets);
    let padding = vec![0u8; align_up(offsets_bytes.len()) - offsets_bytes.len()];

    // The star records are 20 bytes each, so an odd count leaves the `u64`
    // identifiers four bytes short of their alignment. Pad rather than reorder
    // the sections: identifiers are read only when a caller asks which star it
    // matched, and keeping them last leaves the records contiguous with the
    // offsets that address them.
    let star_bytes: &[u8] = bytemuck::cast_slice(&star_records);
    let id_padding = vec![0u8; align_up(star_bytes.len()) - star_bytes.len()];

    let mut hasher = blake3::Hasher::new();
    hasher.update(offsets_bytes);
    hasher.update(&padding);
    hasher.update(star_bytes);
    hasher.update(&id_padding);
    hasher.update(bytemuck::cast_slice(&ids));

    let header = StarTableHeader {
        magic: STAR_MAGIC,
        version: FORMAT_VERSION,
        order: u32::from(options.order),
        n_stars: star_records.len() as u64,
        epoch: options.epoch,
        mag_min,
        mag_max,
        body_hash: *hasher.finalize().as_bytes(),
        reserved: [0; 56],
    };

    let mut writer = BufWriter::new(File::create(path)?);
    writer.write_all(bytemuck::bytes_of(&header))?;
    writer.write_all(offsets_bytes)?;
    writer.write_all(&padding)?;
    writer.write_all(star_bytes)?;
    writer.write_all(&id_padding)?;
    writer.write_all(bytemuck::cast_slice(&ids))?;
    writer.flush()?;

    Ok(())
}

/// A memory-mapped star table.
pub struct StarTable {
    map: Mmap,
    header: StarTableHeader,
    layer: nested::Layer,
    offsets_at: usize,
    offsets_end: usize,
    stars_at: usize,
    stars_end: usize,
    ids_at: usize,
}

impl StarTable {
    /// Maps the table at `path` without reading it.
    ///
    /// The body checksum is *not* verified here -- it would mean reading every
    /// byte of a multi-gigabyte file on every open. Use [`StarTable::verify`]
    /// when integrity matters, such as after a build or a transfer.
    pub fn open(path: &Path) -> crate::Result<Self> {
        let file = File::open(path)?;
        // SAFETY: the mapping is read-only and the file is not modified while
        // it is mapped. A concurrent writer would be undefined behaviour, which
        // is why builds write to a temporary path and rename.
        let map = unsafe { Mmap::map(&file)? };

        if map.len() < size_of::<StarTableHeader>() {
            return Err(Error::IndexTruncated);
        }
        let header: StarTableHeader = *bytemuck::from_bytes(&map[..size_of::<StarTableHeader>()]);

        if header.magic != STAR_MAGIC {
            return Err(Error::NotAnIndexFile);
        }
        if header.version != FORMAT_VERSION {
            return Err(Error::IndexVersionMismatch {
                found: header.version,
                expected: FORMAT_VERSION,
            });
        }

        let layer =
            nested::checked_get(header.order as u8).map_err(|_| Error::InvalidIndexOrder)?;

        let offsets_at = size_of::<StarTableHeader>();
        let offsets_end = offsets_at + (layer.n_hash() as usize + 1) * size_of::<u32>();
        let stars_at = align_up(offsets_end);
        let stars_end = stars_at + header.n_stars as usize * size_of::<Star>();
        let ids_at = align_up(stars_end);
        let end = ids_at + header.n_stars as usize * size_of::<u64>();

        if map.len() < end {
            return Err(Error::IndexTruncated);
        }

        Ok(Self {
            map,
            header,
            layer,
            offsets_at,
            offsets_end,
            stars_at,
            stars_end,
            ids_at,
        })
    }

    /// The table's on-disk header.
    pub fn header(&self) -> &StarTableHeader {
        &self.header
    }

    /// The HEALPix layer the offset table is built at.
    pub fn layer(&self) -> &nested::Layer {
        &self.layer
    }

    /// How many stars the table holds.
    pub fn len(&self) -> usize {
        self.header.n_stars as usize
    }

    /// Whether the table holds no stars at all.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn offsets(&self) -> &[u32] {
        bytemuck::cast_slice(&self.map[self.offsets_at..self.offsets_end])
    }

    /// The Gaia source identifier of the star at `index`.
    pub fn id(&self, index: usize) -> Option<u64> {
        self.ids().get(index).copied()
    }

    /// The `BP - RP` colour of the star at `index`.
    ///
    /// `None` where Gaia had no usable spectrum for it, which is a little over
    /// half a percent of stars at the G<16 cut. Small and negative is a hot
    /// blue star, large and positive a cool red one.
    pub fn colour(&self, index: usize) -> Option<f32> {
        let colour = self.stars().get(index)?.colour;
        colour.is_finite().then_some(colour)
    }

    /// Every star, ordered by HEALPix cell so a cone is a contiguous slice.
    pub fn stars(&self) -> &[Star] {
        // To `stars_end`, not to `ids_at`: any alignment padding between the
        // two sections is not a whole record and would fail the cast.
        bytemuck::cast_slice(&self.map[self.stars_at..self.stars_end])
    }

    /// Gaia source identifiers, parallel to [`StarTable::stars`].
    pub fn ids(&self) -> &[u64] {
        let end = self.ids_at + self.len() * size_of::<u64>();
        bytemuck::cast_slice(&self.map[self.ids_at..end])
    }

    /// Recomputes the body checksum and compares it with the header.
    pub fn verify(&self) -> crate::Result<()> {
        let mut hasher = blake3::Hasher::new();
        hasher.update(&self.map[self.offsets_at..]);
        if *hasher.finalize().as_bytes() != self.header.body_hash {
            return Err(Error::IndexChecksumMismatch);
        }
        Ok(())
    }

    /// The checksum this table's quad layers must reference.
    pub fn body_hash(&self) -> [u8; 32] {
        self.header.body_hash
    }

    /// The rows holding the stars of `cell`, given at the table's own order.
    pub fn cell_rows(&self, cell: u64) -> std::ops::Range<usize> {
        let offsets = self.offsets();
        let start = offsets[cell as usize] as usize;
        let end = offsets[cell as usize + 1] as usize;
        start..end
    }

    /// The rows holding the stars of `cell` at a coarser `depth`.
    ///
    /// Relies on the NESTED property that a cell's descendants are contiguous,
    /// which is what lets one sorted array serve every layer.
    pub fn rows_at_depth(&self, depth: u8, cell: u64) -> std::ops::Range<usize> {
        debug_assert!(depth <= self.header.order as u8);
        // `children_range` is relative to the layer the cell belongs to, which
        // is the coarse one -- not this table's own.
        let children = nested::get(depth).children_range(cell, self.header.order as u8);
        let offsets = self.offsets();
        offsets[children.start as usize] as usize..offsets[children.end as usize] as usize
    }

    /// Visits every star within `radius` radians of `centre`, stopping early if
    /// the callback returns `false`.
    ///
    /// The allocating [`StarTable::stars_within`] is the convenient form, but a
    /// blind solve runs this tens of thousands of times against hypotheses that
    /// are nearly all wrong, and building a vector of a few thousand stars each
    /// time dominates its cost. Here the caller sees each star as it is found
    /// and can abandon a hopeless hypothesis without the rest being gathered at
    /// all.
    pub fn visit_within(
        &self,
        centre: Vec3,
        radius: f64,
        mut visit: impl FnMut(u32, &Star) -> bool,
    ) {
        let stars = self.stars();
        let offsets = self.offsets();
        let cos_radius = radius.cos();
        let mut stop = false;

        self.layer.cone_coverage(centre, radius, |cells| {
            if stop {
                return;
            }
            let start = offsets[cells.start as usize] as usize;
            let end = offsets[cells.end as usize] as usize;
            for (row, star) in (start..end).zip(&stars[start..end]) {
                let xyz = star.xyz();
                let dot = xyz[0] * centre[0] + xyz[1] * centre[1] + xyz[2] * centre[2];
                if dot >= cos_radius && !visit(row as u32, star) {
                    stop = true;
                    return;
                }
            }
        });
    }

    /// Every star within `radius` radians of `centre`, with its row.
    ///
    /// The HEALPix cover is inclusive, so results are filtered against the true
    /// angular distance before being returned.
    pub fn stars_within(&self, centre: Vec3, radius: f64) -> Vec<(u32, Star)> {
        let stars = self.stars();
        let offsets = self.offsets();
        let cos_radius = radius.cos();

        let mut found = Vec::new();
        self.layer.cone_coverage(centre, radius, |cells| {
            let start = offsets[cells.start as usize] as usize;
            let end = offsets[cells.end as usize] as usize;
            for (row, star) in (start..end).zip(&stars[start..end]) {
                let xyz = star.xyz();
                let dot = xyz[0] * centre[0] + xyz[1] * centre[1] + xyz[2] * centre[2];
                if dot >= cos_radius {
                    found.push((row as u32, *star));
                }
            }
        });
        found
    }
}

fn normalise(v: Vec3) -> Option<Vec3> {
    let length = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if length <= 0.0 || !length.is_finite() {
        return None;
    }
    Some([v[0] / length, v[1] / length, v[2] / length])
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::Rng;
    use rand::SeedableRng;
    use rand::rngs::StdRng;
    use tempfile::tempdir;

    fn random_stars(count: usize, seed: u64) -> Vec<RawStar> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|index| RawStar {
                id: index as u64,
                ra_deg: rng.random_range(0.0..360.0),
                // Uniform on the sphere, so the poles get their fair share.
                dec_deg: rng.random_range(-1.0f64..1.0).asin().to_degrees(),
                mag: rng.random_range(2.0..16.0),
                pm_ra_cos_dec: rng.random_range(-50.0..50.0),
                pm_dec: rng.random_range(-50.0..50.0),
                bp_mag: None,
                rp_mag: None,
            })
            .collect()
    }

    fn build(stars: Vec<RawStar>, order: u8) -> (tempfile::TempDir, StarTable) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("stars.lis");
        let options = StarTableOptions {
            order,
            ..Default::default()
        };
        write_star_table(stars, options, &path).unwrap();
        let table = StarTable::open(&path).unwrap();
        (dir, table)
    }

    #[test]
    fn round_trips_every_star() {
        let stars = random_stars(20_000, 1);
        let (_dir, table) = build(stars.clone(), 5);

        assert_eq!(table.len(), stars.len());
        table.verify().unwrap();

        let mut ids: Vec<u64> = table.ids().to_vec();
        ids.sort_unstable();
        let mut expected: Vec<u64> = stars.iter().map(|star| star.id).collect();
        expected.sort_unstable();
        assert_eq!(ids, expected);
    }

    #[test]
    fn stars_are_grouped_by_cell_and_sorted_by_magnitude() {
        let (_dir, table) = build(random_stars(20_000, 2), 5);
        let layer = table.layer();

        let mut previous_cell = 0;
        for (row, star) in table.stars().iter().enumerate() {
            let cell = layer.hash_vec(star.xyz());
            assert!(cell >= previous_cell, "row {row} breaks cell ordering");
            if cell == previous_cell && row > 0 {
                let earlier = table.stars()[row - 1];
                assert!(
                    earlier.mag <= star.mag,
                    "row {row} breaks magnitude ordering"
                );
            }
            previous_cell = cell;
        }
    }

    /// Stars whose cell changes when the position is rounded must still be
    /// filed under the cell a reader will compute.
    ///
    /// Storing the direction as `f32` moves it by up to a hundredth of an
    /// arcsecond, and a star that sits within that of a cell boundary crosses
    /// it. Nothing about the position is meaningfully wrong afterwards -- but
    /// the offset table says which rows belong to a cell, and a reader
    /// recomputing the hash from the file has to land on the same one, or a
    /// cone search misses a star that is right there and a quad layer names a
    /// row that is not where it was told to look. The builder settles it by
    /// hashing the position it is about to *write*, and this is the test that
    /// says so: it hunts down stars that actually straddle a boundary and then
    /// checks the table filed them the way a reader will read them.
    #[test]
    fn stars_on_a_cell_boundary_are_filed_where_a_reader_will_look() {
        const ORDER: u8 = 5;
        let layer = nested::get(ORDER);

        // A star has to fall within about 1e-7 radians of a boundary for
        // rounding to move it across, and an order 5 cell is some 2e-2 radians
        // across, so this is a few in a million. Search for them rather than
        // hoping: a test that never hits the case it is named for is worse
        // than no test, because it reads as coverage.
        let mut rng = StdRng::seed_from_u64(11);
        let mut straddling = Vec::new();
        for index in 0..3_000_000u64 {
            let ra_deg = rng.random_range(0.0..360.0);
            let dec_deg = rng.random_range(-1.0f64..1.0).asin().to_degrees();

            let raw = RawStar {
                id: index,
                ra_deg,
                dec_deg,
                mag: 10.0,
                pm_ra_cos_dec: 0.0,
                pm_dec: 0.0,
                bp_mag: None,
                rp_mag: None,
            };
            let exact = position_at_epoch(&raw, 0.0);
            if layer.hash_vec(exact) != layer.hash_vec(Star::new(exact, 10.0).xyz()) {
                straddling.push(raw);
                if straddling.len() == 16 {
                    break;
                }
            }
        }

        assert!(
            !straddling.is_empty(),
            "found no star whose cell moves when the position is rounded, so this test proves \
             nothing -- the search is broken, not the format"
        );

        // Bulk the table out so the straddling stars are not the whole of it.
        let found = straddling.len();
        let mut stars = random_stars(5_000, 12);
        stars.extend(straddling);

        let (_dir, table) = build(stars, ORDER);
        for cell in layer.iter() {
            for star in &table.stars()[table.cell_rows(cell)] {
                assert_eq!(
                    layer.hash_vec(star.xyz()),
                    cell,
                    "a star filed under cell {cell} reads back as another cell's, over {found} \
                     known boundary cases"
                );
            }
        }
    }

    #[test]
    fn cell_rows_hold_exactly_that_cell() {
        let (_dir, table) = build(random_stars(20_000, 3), 4);
        let layer = table.layer();

        let mut total = 0;
        for cell in layer.iter() {
            let rows = table.cell_rows(cell);
            total += rows.len();
            for star in &table.stars()[rows] {
                assert_eq!(layer.hash_vec(star.xyz()), cell);
            }
        }
        assert_eq!(total, table.len());
    }

    #[test]
    fn rows_at_a_coarser_depth_hold_exactly_that_cell() {
        let (_dir, table) = build(random_stars(20_000, 4), 6);
        let coarse = nested::get(3);

        for cell in coarse.iter() {
            for star in &table.stars()[table.rows_at_depth(3, cell)] {
                assert_eq!(coarse.hash_vec(star.xyz()), cell);
            }
        }
    }

    /// The cone search must agree exactly with a brute-force scan; a cone that
    /// silently drops stars near a cell boundary is how an index quietly stops
    /// solving parts of the sky.
    #[test]
    fn cone_search_matches_brute_force() {
        let (_dir, table) = build(random_stars(30_000, 5), 6);
        let mut rng = StdRng::seed_from_u64(99);

        for _ in 0..40 {
            let ra: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let dec: f64 = rng.random_range(-1.0f64..1.0).asin();
            let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
            let radius: f64 = rng.random_range(0.005..0.3);

            let mut found: Vec<u32> = table
                .stars_within(centre, radius)
                .into_iter()
                .map(|(row, _)| row)
                .collect();
            found.sort_unstable();

            let cos_radius = radius.cos();
            let mut expected: Vec<u32> = table
                .stars()
                .iter()
                .enumerate()
                .filter(|(_, star)| {
                    star.xyz()[0] * centre[0]
                        + star.xyz()[1] * centre[1]
                        + star.xyz()[2] * centre[2]
                        >= cos_radius
                })
                .map(|(row, _)| row as u32)
                .collect();
            expected.sort_unstable();

            assert_eq!(found, expected, "cone at {centre:?} radius {radius}");
        }
    }

    /// The lazy scan must find exactly what the allocating one does.
    #[test]
    fn visiting_agrees_with_collecting() {
        let (_dir, table) = build(random_stars(30_000, 21), 6);
        let mut rng = StdRng::seed_from_u64(77);

        for _ in 0..30 {
            let ra: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let dec: f64 = rng.random_range(-1.0f64..1.0).asin();
            let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
            let radius: f64 = rng.random_range(0.005..0.3);

            let mut visited = Vec::new();
            table.visit_within(centre, radius, |row, _| {
                visited.push(row);
                true
            });
            visited.sort_unstable();

            let mut collected: Vec<u32> = table
                .stars_within(centre, radius)
                .into_iter()
                .map(|(row, _)| row)
                .collect();
            collected.sort_unstable();

            assert_eq!(visited, collected, "cone at {centre:?} radius {radius}");
        }
    }

    /// Returning `false` must stop the scan, which is the whole point: a solver
    /// abandoning a hopeless hypothesis should not pay to walk the rest of it.
    #[test]
    fn visiting_stops_when_asked() {
        let (_dir, table) = build(random_stars(30_000, 22), 5);
        let centre = [1.0, 0.0, 0.0];
        let radius = 0.5;

        let total = table.stars_within(centre, radius).len();
        assert!(total > 50, "need a busy cone to test early exit");

        let mut seen = 0;
        table.visit_within(centre, radius, |_, _| {
            seen += 1;
            seen < 10
        });
        assert_eq!(seen, 10, "scan continued past the stop");
    }

    /// Poles are where a `cos(dec)` proper-motion correction blows up.
    #[test]
    fn proper_motion_is_stable_at_the_pole() {
        let star = RawStar {
            id: 0,
            ra_deg: 123.0,
            dec_deg: 89.999_999,
            mag: 10.0,
            pm_ra_cos_dec: 4000.0,
            pm_dec: 0.0,
            bp_mag: None,
            rp_mag: None,
        };

        let moved = position_at_epoch(&star, 10.0);
        let length = (moved[0] * moved[0] + moved[1] * moved[1] + moved[2] * moved[2]).sqrt();
        assert!((length - 1.0).abs() < 1e-12, "not a unit vector: {length}");

        // 4 arcsec/yr over 10 years is 40 arcsec, and no more.
        let original = position_at_epoch(
            &RawStar {
                pm_ra_cos_dec: 0.0,
                ..star
            },
            0.0,
        );
        let moved_by = realpix::angular_distance(original, moved).to_degrees() * 3600.0;
        assert!((moved_by - 40.0).abs() < 0.1, "moved {moved_by} arcsec");
    }

    #[test]
    fn proper_motion_moves_the_expected_distance() {
        let star = RawStar {
            id: 0,
            ra_deg: 45.0,
            dec_deg: -12.0,
            mag: 8.0,
            pm_ra_cos_dec: 1000.0,
            pm_dec: -1000.0,
            bp_mag: None,
            rp_mag: None,
        };

        let start = position_at_epoch(&star, 0.0);
        let end = position_at_epoch(&star, 20.0);
        let expected = (1000.0f64 * 1000.0 + 1000.0 * 1000.0).sqrt() * 20.0 / 1000.0;
        let moved = realpix::angular_distance(start, end).to_degrees() * 3600.0;
        assert!(
            (moved - expected).abs() < 0.01,
            "moved {moved}, expected {expected}"
        );
    }

    #[test]
    fn rejects_a_file_that_is_not_an_index() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("nonsense.lis");
        std::fs::write(&path, vec![0u8; 4096]).unwrap();
        assert!(matches!(StarTable::open(&path), Err(Error::NotAnIndexFile)));
    }

    #[test]
    fn rejects_a_truncated_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("short.lis");
        std::fs::write(&path, vec![0u8; 8]).unwrap();
        assert!(matches!(StarTable::open(&path), Err(Error::IndexTruncated)));
    }

    #[test]
    fn detects_a_corrupted_body() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("stars.lis");
        write_star_table(
            random_stars(2_000, 7),
            StarTableOptions {
                order: 4,
                ..Default::default()
            },
            &path,
        )
        .unwrap();

        let mut bytes = std::fs::read(&path).unwrap();
        let last = bytes.len() - 1;
        bytes[last] ^= 0xff;
        std::fs::write(&path, bytes).unwrap();

        let table = StarTable::open(&path).unwrap();
        assert!(matches!(table.verify(), Err(Error::IndexChecksumMismatch)));
    }

    fn raw(id: u64, ra: f64, dec: f64, bp: Option<f32>, rp: Option<f32>) -> RawStar {
        RawStar {
            id,
            ra_deg: ra,
            dec_deg: dec,
            mag: 10.0,
            pm_ra_cos_dec: 0.0,
            pm_dec: 0.0,
            bp_mag: bp,
            rp_mag: rp,
        }
    }

    /// The record is exactly its five words with nothing between them.
    ///
    /// Colour is no longer free, as it was when the position was a `[f64; 3]`
    /// and left four bytes of alignment padding spare: it is now a fifth of the
    /// record, about 310 MB on a G<16 table. Kept anyway -- it is what lets a
    /// solve hand back a temperature for every matched star, and re-reading the
    /// catalogue for it costs a great deal more than 310 MB.
    #[test]
    fn the_record_is_five_words_and_no_padding() {
        assert_eq!(size_of::<Star>(), 20);
    }

    #[test]
    fn colour_survives_a_round_trip_through_the_table() {
        let directory = tempdir().expect("temp dir");
        let path = directory.path().join("stars.lis");

        let stars = vec![
            raw(1, 10.0, 5.0, Some(2.47), Some(2.13)),
            raw(2, 10.1, 5.1, None, None),
            raw(3, 10.2, 5.2, Some(0.5), Some(1.9)),
            // One magnitude without the other is not a colour.
            raw(4, 10.3, 5.3, Some(1.0), None),
        ];
        write_star_table(stars, StarTableOptions::default(), &path).expect("table writes");

        let table = StarTable::open(&path).expect("table opens");
        table.verify().expect("checksums match");
        assert_eq!(table.len(), 4);

        let by_id: std::collections::HashMap<u64, Option<f32>> = (0..table.len())
            .map(|index| (table.id(index).expect("id"), table.colour(index)))
            .collect();

        let colour = by_id[&1].expect("star 1 has a colour");
        assert!((colour - 0.34).abs() < 1e-5, "colour was {colour}");
        assert_eq!(by_id[&2], None, "no photometry is no colour");
        let colour = by_id[&3].expect("star 3 has a colour");
        assert!((colour + 1.4).abs() < 1e-5, "a blue star reads negative");
        assert_eq!(by_id[&4], None, "half a colour is not a colour");
    }

    /// A missing colour must not read back as zero, which is an ordinary
    /// `BP - RP` and would be believed.
    #[test]
    fn a_missing_colour_is_not_zero() {
        let directory = tempdir().expect("temp dir");
        let path = directory.path().join("stars.lis");
        write_star_table(
            vec![raw(1, 0.0, 0.0, None, None)],
            StarTableOptions::default(),
            &path,
        )
        .expect("table writes");

        let table = StarTable::open(&path).expect("table opens");
        assert_eq!(table.colour(0), None);
        assert!(table.stars()[0].colour.is_nan(), "the stored word is NaN");
    }
}
