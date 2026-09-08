//! One scale layer of the quad index: build and lookup.
//!
//! # What a layer is
//!
//! A layer is a HEALPix depth. Its quads have a diameter between half a cell
//! and a whole cell, which is what makes each cell independently buildable: a
//! quad no wider than a cell, whose centre lies in that cell, cannot reach
//! beyond the cell and its eight neighbours. Every cell therefore needs only a
//! nine-cell gather and no coordination with the rest of the sky.
//!
//! Layers overlap in the field sizes they serve by about a factor of three, so
//! a field never falls between two of them.
//!
//! # Uniform coverage
//!
//! Star density varies by orders of magnitude between the galactic plane and
//! the poles. Left alone, a quad builder spends everything it has on the plane
//! and leaves the poles unsolvable. Two mechanisms prevent that:
//!
//! * stars are thinned to the brightest few per *sub-cell* before quads are
//!   built, which spreads the input evenly across the cell;
//! * quads are emitted against a per-sub-cell quota, so a dense corner cannot
//!   consume the cell's whole budget.
//!
//! # Uniqueness
//!
//! A quad is emitted only by the cell containing its centroid. Since the
//! centroid is a property of the four stars and nothing else, every quad has
//! exactly one owner -- no duplicates across cells, and no dedup pass.

use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use rayon::prelude::*;
use realpix::{Vec3, nested};

use super::code::QuadCode;
use super::format::{
    FORMAT_VERSION, MAX_BINS, MIN_BINS, QUAD_MAGIC, QuadCodeValues, QuadLayerHeader, QuadStars,
    bin_axis, bin_count, bin_key, choose_bins,
};
use super::star_table::StarTable;
use crate::Error;

const SECTION_ALIGN: usize = 8;

const fn align_up(offset: usize) -> usize {
    offset.next_multiple_of(SECTION_ALIGN)
}

/// How to build one layer.
#[derive(Debug, Clone, Copy)]
pub struct LayerOptions {
    /// HEALPix depth whose cells the quads are built in.
    pub depth: u8,
    /// Brightest stars kept per sub-cell when thinning.
    pub stars_per_subcell: usize,
    /// Quads emitted per sub-cell before the sub-cell is considered covered.
    pub quads_per_subcell: usize,
    /// Anchor stars to work through per cell.
    pub max_anchors: usize,
    /// How many `B` partners to try for each `A` before moving on.
    ///
    /// Bounds the work per cell: without it a dense cell would explore every
    /// pair, which is the difference between seconds and hours over a whole
    /// sky at depth 8.
    ///
    /// It also sets how much bright-end loss the index can absorb. Partners are
    /// taken in brightness order, so if an image cannot see the brightest `n`
    /// stars, its own choice of `B` is the one ranked `n + 1` -- and the index
    /// contains that pairing only if this reaches past `n`.
    pub partners_per_star: usize,
    /// Stars inside a baseline's circle to draw `C` and `D` from.
    ///
    /// Storing only the brightest pair makes a baseline unusable the moment an
    /// image fails to detect either of them -- and a real image misses roughly
    /// half the catalogue. Recording several combinations per baseline gives
    /// such an image something it can still match, at a proportional cost in
    /// index size.
    pub inner_candidates: usize,
}

impl Default for LayerOptions {
    fn default() -> Self {
        Self {
            depth: 6,
            stars_per_subcell: 12,
            quads_per_subcell: 16,
            max_anchors: 16,
            partners_per_star: 16,
            inner_candidates: 8,
        }
    }
}

/// The quad diameters this layer accepts, in radians.
///
/// The upper bound is the cell width, which is what confines a quad to the
/// nine-cell gather; the lower bound is half of that, so consecutive layers
/// tile the scale axis without a gap.
pub fn scale_bounds(depth: u8) -> (f64, f64) {
    let width = nested::get(depth).cell_area().sqrt();
    (width * 0.5, width)
}

/// The field of view, in radians, this layer is useful for.
///
/// A quad has to fit inside the field, and wants to span a decent fraction of
/// it -- too small and its shape is measured mostly from centroid noise. This
/// layer's quads run from `w/2` to `w`, so it serves fields from `w/2` (where
/// its smallest quads still fit) up to `4w` (where its largest are still a
/// quarter of the frame).
///
/// The upper bound has to reach at least the next layer's lower bound or there
/// is a band of field sizes no layer covers -- a gap that would show up as
/// certain cameras never solving, which is close to the worst failure this
/// index could have.
pub fn field_of_view_bounds(depth: u8) -> (f64, f64) {
    let (min_scale, max_scale) = scale_bounds(depth);
    (min_scale, max_scale * 4.0)
}

/// A star as the builder handles it: its row in the table and its position.
#[derive(Debug, Clone, Copy)]
struct Candidate {
    row: u32,
    xyz: Vec3,
    mag: f32,
}

/// Keeps the brightest `limit` candidates per sub-cell.
///
/// Sub-cells are the four children of the cell being built, times the nine
/// cells gathered, so the table stays small enough to insert into linearly --
/// faster than a heap at these sizes.
struct Thinner {
    limit: usize,
    buckets: Vec<Vec<Candidate>>,
    keys: Vec<u64>,
}

impl Thinner {
    fn new(limit: usize) -> Self {
        Self {
            limit,
            buckets: Vec::new(),
            keys: Vec::new(),
        }
    }

    fn insert(&mut self, subcell: u64, candidate: Candidate) {
        let slot = match self.keys.iter().position(|key| *key == subcell) {
            Some(slot) => slot,
            None => {
                self.keys.push(subcell);
                self.buckets.push(Vec::with_capacity(self.limit));
                self.buckets.len() - 1
            }
        };

        let bucket = &mut self.buckets[slot];
        if bucket.len() < self.limit {
            bucket.push(candidate);
            bucket.sort_unstable_by(|a, b| a.mag.total_cmp(&b.mag));
        } else if let Some(last) = bucket.last()
            && candidate.mag < last.mag
        {
            bucket.pop();
            let at = bucket.partition_point(|held| held.mag <= candidate.mag);
            bucket.insert(at, candidate);
        }
    }

    fn into_sorted(self) -> Vec<Candidate> {
        let mut all: Vec<Candidate> = self.buckets.into_iter().flatten().collect();
        all.sort_unstable_by(|a, b| a.mag.total_cmp(&b.mag));
        all
    }
}

/// Gathers and thins the stars available to one cell.
fn gather(table: &StarTable, depth: u8, cell: u64, options: &LayerOptions) -> Vec<Candidate> {
    let layer = nested::get(depth);
    let children = nested::get(depth + 1);
    let stars = table.stars();

    let mut thinner = Thinner::new(options.stars_per_subcell);
    let mut visit = |target: u64| {
        for row in table.rows_at_depth(depth, target) {
            let star = stars[row];
            thinner.insert(
                children.hash_vec(star.xyz()),
                Candidate {
                    row: row as u32,
                    xyz: star.xyz(),
                    mag: star.mag,
                },
            );
        }
    };

    visit(cell);
    for neighbour in layer.neighbours(cell).into_iter().flatten() {
        visit(neighbour);
    }

    thinner.into_sorted()
}

/// Builds the quads owned by one cell.
fn build_cell(
    table: &StarTable,
    cell: u64,
    options: &LayerOptions,
    min_scale: f64,
    max_scale: f64,
) -> Vec<QuadStars> {
    let depth = options.depth;
    let layer = nested::get(depth);

    let candidates = gather(table, depth, cell, options);
    if candidates.len() < 4 {
        return Vec::new();
    }

    // Normally only stars inside the cell anchor a quad: quads reaching in from
    // a neighbour are that neighbour's business, and this keeps the work per
    // cell proportional to the cell's own contents.
    let inside: Vec<Candidate> = candidates
        .iter()
        .copied()
        .filter(|candidate| layer.hash_vec(candidate.xyz) == cell)
        .collect();

    let quads = quads_from_anchors(&inside, &candidates, cell, options, min_scale, max_scale);
    if !quads.is_empty() {
        return quads;
    }

    // A cell holding no stars of its own would otherwise produce nothing, even
    // with a well-populated neighbourhood -- a hole in the sky exactly where a
    // field centred on that cell would need quads. Falling back to the whole
    // gathered set closes it. The centroid rule still decides ownership, so no
    // quad is emitted twice.
    quads_from_anchors(
        &candidates,
        &candidates,
        cell,
        options,
        min_scale,
        max_scale,
    )
}

/// Builds quads for `cell`, drawing `A` from `anchors` and the rest from `pool`.
///
/// # Choosing which quads to keep
///
/// Far more quads can be formed than are worth storing, so the quota has to be
/// spent on the ones most likely to be findable. The obvious answer -- the
/// brightest -- is wrong, and badly so. A detector discards saturated stars,
/// which in any real exposure are the brightest ones in the frame, so an index
/// spent entirely on them describes precisely the stars an image cannot see.
///
/// Instead candidates are ranked by their *deepest* member's place in the
/// cell's brightness order, and the quota is spread evenly across that range.
/// The result keeps quads made of the brightest stars, quads made of middling
/// ones, and quads that avoid the bright end altogether -- so an image that
/// loses the top of the range, the bottom, or some of both still finds
/// something it can match.
fn quads_from_anchors(
    anchors: &[Candidate],
    pool: &[Candidate],
    cell: u64,
    options: &LayerOptions,
    min_scale: f64,
    max_scale: f64,
) -> Vec<QuadStars> {
    let layer = nested::get(options.depth);
    let children = nested::get(options.depth + 1);

    let min_cos = max_scale.cos();
    let max_cos = min_scale.cos();

    // Brightness rank within the cell, for measuring how deep a quad reaches.
    let rank_of = |row: u32| pool.iter().position(|c| c.row == row).unwrap_or(usize::MAX);

    // (sub-cell, depth rank, stars)
    let mut candidates: Vec<(usize, usize, QuadStars)> = Vec::new();
    let mut seen: HashSet<QuadStars> = HashSet::new();

    for anchor in anchors.iter().take(options.max_anchors) {
        let mut partners = 0;
        for partner in pool {
            if partners >= options.partners_per_star {
                break;
            }
            if partner.row == anchor.row {
                continue;
            }

            // Separation within the layer's scale window. Comparing cosines
            // avoids an inverse trig call in the innermost loop.
            let cos_separation = dot(anchor.xyz, partner.xyz);
            if cos_separation < min_cos || cos_separation > max_cos {
                continue;
            }
            partners += 1;

            // `C` and `D` must fall inside the circle on `AB` as diameter,
            // which is the same as being within half of `AB` of its midpoint.
            let Some(midpoint) = normalise(add(anchor.xyz, partner.xyz)) else {
                continue;
            };
            let cos_half = (0.5 * angular_distance(anchor.xyz, partner.xyz)).cos();

            let inner: Vec<&Candidate> = pool
                .iter()
                .filter(|candidate| {
                    candidate.row != anchor.row
                        && candidate.row != partner.row
                        && dot(candidate.xyz, midpoint) >= cos_half
                })
                .take(options.inner_candidates)
                .collect();

            for first in 0..inner.len() {
                for second in first + 1..inner.len() {
                    let third = inner[first];
                    let fourth = inner[second];

                    let stars = [anchor.xyz, partner.xyz, third.xyz, fourth.xyz];
                    let Some(code) = QuadCode::from_stars(&stars) else {
                        continue;
                    };

                    let Some(centroid) =
                        normalise(stars.iter().fold([0.0; 3], |sum, star| add(sum, *star)))
                    else {
                        continue;
                    };

                    // One owner per quad, decided by geometry alone.
                    if layer.hash_vec(centroid) != cell {
                        continue;
                    }

                    let rows = [anchor.row, partner.row, third.row, fourth.row];
                    let mut key = rows;
                    key.sort_unstable();
                    if !seen.insert(key) {
                        continue;
                    }

                    let subcell = (children.hash_vec(centroid) - cell * 4) as usize;
                    let depth_rank = rows.iter().map(|row| rank_of(*row)).max().unwrap_or(0);

                    // Store in the code's own A/B/C/D order so the solver can
                    // pair catalogue stars with image stars without
                    // recomputing anything.
                    candidates.push((subcell, depth_rank, code.order.map(|i| rows[i as usize])));
                }
            }
        }
    }

    // Spend each sub-cell's quota evenly across the brightness range.
    let mut quads = Vec::new();
    for subcell in 0..4 {
        let mut in_subcell: Vec<&(usize, usize, QuadStars)> = candidates
            .iter()
            .filter(|(target, _, _)| *target == subcell)
            .collect();
        if in_subcell.is_empty() {
            continue;
        }
        in_subcell.sort_by_key(|(_, depth_rank, stars)| (*depth_rank, *stars));

        // Spread the quota over the shallowest few multiples of it. Going
        // deeper than that trades reliably-detected stars for ones an image may
        // never see, which buys nothing.
        let reach = (options.quads_per_subcell * 4).min(in_subcell.len());
        let quota = options.quads_per_subcell.min(reach);
        for slot in 0..quota {
            let index = slot * reach / quota;
            quads.push(in_subcell[index].2);
        }
    }

    quads
}

/// Statistics from a layer build, for reporting and for deciding whether a
/// layer is worth keeping.
#[derive(Debug, Clone, Default)]
pub struct LayerStats {
    /// How many quads the layer holds.
    pub quads: usize,
    /// How many HEALPix cells at this depth held any stars.
    pub cells: usize,
    /// Cells that produced no quads at all -- holes in the sky at this scale.
    pub empty_cells: usize,
    /// A few empty cells with the number of stars each had available, so a
    /// coverage hole can be told apart from a genuinely starless patch of sky
    /// without rebuilding.
    pub empty_cell_samples: Vec<(u64, usize)>,
    /// The faintest star that survived thinning, for reporting.
    pub faintest_magnitude: f32,
}

/// Builds every quad of one layer.
pub fn build_quad_layer(
    table: &StarTable,
    options: &LayerOptions,
) -> (Vec<(QuadCodeValues, QuadStars)>, LayerStats) {
    let layer = nested::get(options.depth);
    let (min_scale, max_scale) = scale_bounds(options.depth);
    let stars = table.stars();

    // `Range<u64>` is an indexed parallel iterator, so this splits evenly
    // rather than going through the slower `par_bridge` adaptor.
    let per_cell: Vec<(Vec<QuadStars>, usize)> = layer
        .iter()
        .into_par_iter()
        .map(|cell| {
            let quads = build_cell(table, cell, options, min_scale, max_scale);
            // Only the count is kept, and only to explain an empty cell.
            let available = if quads.is_empty() {
                gather(table, options.depth, cell, options).len()
            } else {
                0
            };
            (quads, available)
        })
        .collect();

    let mut stats = LayerStats {
        cells: layer.n_hash() as usize,
        ..Default::default()
    };

    let mut quads = Vec::new();
    for (cell, (cell_quads, available)) in per_cell.into_iter().enumerate() {
        if cell_quads.is_empty() {
            stats.empty_cells += 1;
            if stats.empty_cell_samples.len() < 8 {
                stats.empty_cell_samples.push((cell as u64, available));
            }
        }
        for rows in cell_quads {
            let positions = rows.map(|row| stars[row as usize].xyz());
            // Recomputing the code from the stored rows keeps the file
            // self-consistent by construction: what is written is exactly what
            // reading the file back and recomputing would produce.
            let Some(code) = QuadCode::from_stars(&positions) else {
                continue;
            };
            let faintest = rows
                .iter()
                .map(|row| stars[*row as usize].mag)
                .fold(f32::MIN, f32::max);
            stats.faintest_magnitude = stats.faintest_magnitude.max(faintest);
            quads.push((code.values, rows));
        }
    }

    stats.quads = quads.len();
    (quads, stats)
}

/// Writes a built layer to `path`, ordered by lookup bin.
pub fn write_quad_layer(
    mut quads: Vec<(QuadCodeValues, QuadStars)>,
    table: &StarTable,
    options: &LayerOptions,
    mag_limit: f32,
    path: &Path,
) -> crate::Result<()> {
    // The grid is sized to this layer, so a layer holding a few hundred quads
    // gets a few hundred bins rather than the finest grid's four megabytes.
    let bins = choose_bins(quads.len());
    let n_bins = bin_count(bins);

    // Sorting by bin is what makes a bin's quads contiguous in both the code
    // and star arrays, so a lookup is one indexed read and then a linear scan.
    quads.par_sort_unstable_by_key(|(code, _)| bin_key(code, bins));

    let mut offsets = vec![0u32; n_bins + 1];
    for (code, _) in &quads {
        offsets[bin_key(code, bins) as usize + 1] += 1;
    }
    for bin in 0..n_bins {
        offsets[bin + 1] += offsets[bin];
    }

    let codes: Vec<QuadCodeValues> = quads.iter().map(|(code, _)| *code).collect();
    let stars: Vec<QuadStars> = quads.iter().map(|(_, rows)| *rows).collect();
    drop(quads);

    let offset_bytes: &[u8] = bytemuck::cast_slice(&offsets);
    let padding = vec![0u8; align_up(offset_bytes.len()) - offset_bytes.len()];

    let mut hasher = blake3::Hasher::new();
    hasher.update(offset_bytes);
    hasher.update(&padding);
    hasher.update(bytemuck::cast_slice(&codes));
    hasher.update(bytemuck::cast_slice(&stars));

    let (min_scale, max_scale) = scale_bounds(options.depth);
    let header = QuadLayerHeader {
        magic: QUAD_MAGIC,
        version: FORMAT_VERSION,
        depth: u32::from(options.depth),
        n_quads: codes.len() as u64,
        min_scale,
        max_scale,
        bins,
        mag_limit,
        star_hash: table.body_hash(),
        body_hash: *hasher.finalize().as_bytes(),
        reserved: [0; 16],
    };

    let mut writer = BufWriter::new(File::create(path)?);
    writer.write_all(bytemuck::bytes_of(&header))?;
    writer.write_all(offset_bytes)?;
    writer.write_all(&padding)?;
    writer.write_all(bytemuck::cast_slice(&codes))?;
    writer.write_all(bytemuck::cast_slice(&stars))?;
    writer.flush()?;

    Ok(())
}

/// A memory-mapped quad layer.
pub struct QuadLayer {
    map: memmap2::Mmap,
    header: QuadLayerHeader,
    offsets_at: usize,
    offsets_end: usize,
    codes_at: usize,
    stars_at: usize,
}

/// One quad matching a query.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuadMatch {
    /// The stored code, as written in the index.
    pub code: QuadCodeValues,
    /// Rows in the star table, in `A`, `B`, `C`, `D` order.
    pub stars: QuadStars,
    /// The queried code's own labelling that matched, as star indices.
    ///
    /// A lookup tries several relabellings of the query, and the one that
    /// matched decides which queried star pairs with which catalogue star.
    /// Without this the four correspondences a match implies would be
    /// scrambled whenever the winning probe was not the canonical one.
    pub probe_order: [u8; 4],
}

impl QuadLayer {
    /// Maps the layer at `path`, checking it belongs to `table`.
    pub fn open(path: &Path, table: &StarTable) -> crate::Result<Self> {
        let file = File::open(path)?;
        // SAFETY: read-only mapping of a file that is not concurrently written.
        let map = unsafe { memmap2::Mmap::map(&file)? };

        if map.len() < size_of::<QuadLayerHeader>() {
            return Err(Error::IndexTruncated);
        }
        let header: QuadLayerHeader = *bytemuck::from_bytes(&map[..size_of::<QuadLayerHeader>()]);

        if header.magic != QUAD_MAGIC {
            return Err(Error::NotAnIndexFile);
        }
        if header.version != FORMAT_VERSION {
            return Err(Error::IndexVersionMismatch {
                found: header.version,
                expected: FORMAT_VERSION,
            });
        }
        // Quads name stars by row. Pairing a layer with a star table it was not
        // built against would not fail -- it would solve to the wrong sky.
        if header.star_hash != table.body_hash() {
            return Err(Error::IndexStarTableMismatch);
        }
        if !(MIN_BINS..=MAX_BINS).contains(&header.bins) {
            return Err(Error::IndexBinMismatch {
                found: header.bins,
                expected: MAX_BINS,
            });
        }

        let offsets_at = size_of::<QuadLayerHeader>();
        let offsets_end = offsets_at + (bin_count(header.bins) + 1) * size_of::<u32>();
        let codes_at = align_up(offsets_end);
        let stars_at = codes_at + header.n_quads as usize * size_of::<QuadCodeValues>();
        let end = stars_at + header.n_quads as usize * size_of::<QuadStars>();

        if map.len() < end {
            return Err(Error::IndexTruncated);
        }

        Ok(Self {
            map,
            header,
            offsets_at,
            offsets_end,
            codes_at,
            stars_at,
        })
    }

    /// The layer's on-disk header.
    pub fn header(&self) -> &QuadLayerHeader {
        &self.header
    }

    /// How many quads the layer holds.
    pub fn len(&self) -> usize {
        self.header.n_quads as usize
    }

    /// Whether the layer holds no quads at all.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The HEALPix order this layer's quads were built in.
    pub fn depth(&self) -> u8 {
        self.header.depth as u8
    }

    /// The code grid resolution this layer was written with.
    pub fn bins(&self) -> u32 {
        self.header.bins
    }

    fn offsets(&self) -> &[u32] {
        bytemuck::cast_slice(&self.map[self.offsets_at..self.offsets_end])
    }

    /// Every stored code, in bin order.
    pub fn codes(&self) -> &[QuadCodeValues] {
        bytemuck::cast_slice(&self.map[self.codes_at..self.stars_at])
    }

    /// The star rows behind each code, in the same order as [`QuadLayer::codes`].
    pub fn stars(&self) -> &[QuadStars] {
        let end = self.stars_at + self.len() * size_of::<QuadStars>();
        bytemuck::cast_slice(&self.map[self.stars_at..end])
    }

    /// Checks every byte of the layer against the checksum written into it.
    ///
    /// Worth doing after a build or a download. An index is large, derived and
    /// kept for years; a file that went bad would otherwise turn up much later
    /// as a solve that quietly fails, or succeeds wrongly.
    pub fn verify(&self) -> crate::Result<()> {
        let mut hasher = blake3::Hasher::new();
        hasher.update(&self.map[self.offsets_at..]);
        if *hasher.finalize().as_bytes() != self.header.body_hash {
            return Err(Error::IndexChecksumMismatch);
        }
        Ok(())
    }

    /// Every quad that could match `code`, tie-break ambiguities included.
    ///
    /// This is the entry point a solver should use. [`QuadLayer::candidates`]
    /// searches for one exact labelling; this also searches the labellings a
    /// measurement near a tie-break boundary could have been pushed into, which
    /// is the difference between recovering a quad and silently missing it.
    pub fn lookup(&self, code: &QuadCode, tolerance: f64) -> Vec<QuadMatch> {
        // The tie-break quantities are a sum and a difference of two code
        // components, so their uncertainty is about twice a component's.
        let mut found = Vec::new();
        for probe in code.probes(2.0 * tolerance) {
            for mut candidate in self.candidates(&probe.values, tolerance) {
                candidate.probe_order = probe.order;
                if !found
                    .iter()
                    .any(|held: &QuadMatch| held.stars == candidate.stars)
                {
                    found.push(candidate);
                }
            }
        }
        found
    }

    /// Every quad whose code is within `tolerance` of `code` on all four axes.
    ///
    /// The bins touched by the tolerance box are visited in turn and their
    /// quads scanned directly. The scan is over contiguous memory, so a bin
    /// holding a few hundred quads costs about one cache miss plus a linear
    /// pass -- cheaper than descending a tree to isolate the same candidates.
    pub fn candidates(&self, code: &QuadCodeValues, tolerance: f64) -> Vec<QuadMatch> {
        let codes = self.codes();
        let stars = self.stars();
        let offsets = self.offsets();

        let bins = self.header.bins;
        let ranges = code.map(|value| {
            let value = f64::from(value);
            bin_axis(value - tolerance, bins)..=bin_axis(value + tolerance, bins)
        });

        let tolerance = tolerance as f32;
        let mut found = Vec::new();

        for first in ranges[0].clone() {
            for second in ranges[1].clone() {
                for third in ranges[2].clone() {
                    for fourth in ranges[3].clone() {
                        let key =
                            (((first * bins + second) * bins + third) * bins + fourth) as usize;
                        let start = offsets[key] as usize;
                        let end = offsets[key + 1] as usize;

                        for (candidate, rows) in codes[start..end].iter().zip(&stars[start..end]) {
                            if candidate
                                .iter()
                                .zip(code)
                                .all(|(a, b)| (a - b).abs() <= tolerance)
                            {
                                found.push(QuadMatch {
                                    code: *candidate,
                                    stars: *rows,
                                    probe_order: [0, 1, 2, 3],
                                });
                            }
                        }
                    }
                }
            }
        }

        found
    }
}

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn add(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn angular_distance(a: Vec3, b: Vec3) -> f64 {
    realpix::angular_distance(a, b)
}

fn normalise(v: Vec3) -> Option<Vec3> {
    let length = dot(v, v).sqrt();
    if length <= 0.0 || !length.is_finite() {
        return None;
    }
    Some([v[0] / length, v[1] / length, v[2] / length])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::star_table::{RawStar, StarTableOptions, write_star_table};
    use rand::{Rng, SeedableRng, rngs::StdRng};

    const TABLE_ORDER: u8 = 6;
    const DEPTH: u8 = 3;

    /// A dense, uniform sky: enough stars everywhere that every cell should be
    /// able to fill its quota, which is what makes the coverage test meaningful.
    fn uniform_sky(count: usize, seed: u64) -> Vec<RawStar> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|index| RawStar {
                id: index as u64,
                ra_deg: rng.random_range(0.0..360.0),
                dec_deg: rng.random_range(-1.0f64..1.0).asin().to_degrees(),
                mag: rng.random_range(2.0..16.0),
                pm_ra_cos_dec: 0.0,
                pm_dec: 0.0,
                bp_mag: None,
                rp_mag: None,
            })
            .collect()
    }

    struct Fixture {
        _dir: tempfile::TempDir,
        table: StarTable,
        layer: QuadLayer,
        stats: LayerStats,
        options: LayerOptions,
    }

    fn fixture(stars: usize, seed: u64) -> Fixture {
        let dir = tempfile::tempdir().unwrap();
        let star_path = dir.path().join("stars.lis");
        write_star_table(
            uniform_sky(stars, seed),
            StarTableOptions {
                order: TABLE_ORDER,
                ..Default::default()
            },
            &star_path,
        )
        .unwrap();
        let table = StarTable::open(&star_path).unwrap();

        let options = LayerOptions {
            depth: DEPTH,
            ..Default::default()
        };
        let (quads, stats) = build_quad_layer(&table, &options);

        let quad_path = dir.path().join("quads.lis");
        write_quad_layer(
            quads,
            &table,
            &options,
            stats.faintest_magnitude,
            &quad_path,
        )
        .unwrap();
        let layer = QuadLayer::open(&quad_path, &table).unwrap();

        Fixture {
            _dir: dir,
            table,
            layer,
            stats,
            options,
        }
    }

    /// The file must be self-consistent: recomputing a quad's code from the
    /// star rows it stores must reproduce the code stored beside them. If this
    /// ever drifts, every lookup silently misses.
    #[test]
    fn stored_codes_match_their_stars() {
        let fixture = fixture(200_000, 1);
        assert!(!fixture.layer.is_empty());

        let stars = fixture.table.stars();
        for (code, rows) in fixture.layer.codes().iter().zip(fixture.layer.stars()) {
            let positions = rows.map(|row| stars[row as usize].xyz());
            let recomputed = QuadCode::from_stars(&positions).expect("stored quad is valid");
            assert_eq!(&recomputed.values, code, "code does not match its stars");
        }
    }

    /// Every quad must sit inside the layer's scale window, or a field of a
    /// given size will be matched against shapes it cannot contain.
    #[test]
    fn quads_respect_the_layer_scale_window() {
        let fixture = fixture(200_000, 2);
        let (min_scale, max_scale) = scale_bounds(DEPTH);
        let stars = fixture.table.stars();

        for rows in fixture.layer.stars() {
            let a = stars[rows[0] as usize].xyz();
            let b = stars[rows[1] as usize].xyz();
            let separation = realpix::angular_distance(a, b);
            assert!(
                separation >= min_scale * 0.999 && separation <= max_scale * 1.001,
                "separation {separation} outside [{min_scale}, {max_scale}]"
            );
        }
    }

    /// A quad is owned by the cell holding its centroid, so no two cells may
    /// emit the same four stars.
    #[test]
    fn quads_are_unique() {
        let fixture = fixture(200_000, 3);
        let mut seen = HashSet::new();
        for rows in fixture.layer.stars() {
            let mut key = *rows;
            key.sort_unstable();
            assert!(seen.insert(key), "duplicate quad {key:?}");
        }
    }

    /// Coverage is the property the whole index exists for: a sky with plenty
    /// of stars everywhere must leave no cell without quads.
    #[test]
    fn a_dense_sky_leaves_no_cell_uncovered() {
        let fixture = fixture(300_000, 4);
        assert_eq!(
            fixture.stats.empty_cells, 0,
            "{} of {} cells produced no quads",
            fixture.stats.empty_cells, fixture.stats.cells
        );
    }

    /// Quotas must actually bind, otherwise a dense region eats the budget.
    #[test]
    fn quads_are_spread_across_sub_cells() {
        let fixture = fixture(300_000, 5);
        let children = nested::get(DEPTH + 1);
        let stars = fixture.table.stars();

        let mut per_subcell = std::collections::HashMap::new();
        for rows in fixture.layer.stars() {
            let centroid = normalise(
                rows.iter()
                    .fold([0.0; 3], |sum, row| add(sum, stars[*row as usize].xyz())),
            )
            .unwrap();
            *per_subcell.entry(children.hash_vec(centroid)).or_insert(0) += 1;
        }

        let limit = fixture.options.quads_per_subcell;
        for (subcell, count) in &per_subcell {
            assert!(
                count <= &limit,
                "sub-cell {subcell} holds {count} quads, over the quota of {limit}"
            );
        }
    }

    /// Looking a quad up by its own code must find it. This is the round trip
    /// the solver depends on.
    #[test]
    fn every_quad_can_be_found_by_its_own_code() {
        let fixture = fixture(200_000, 6);
        let codes = fixture.layer.codes();
        let stars = fixture.layer.stars();

        // Sampled rather than exhaustive: a lookup scans whole bins, so this
        // is quadratic in the bin's occupancy.
        for index in (0..codes.len()).step_by(37) {
            let found = fixture.layer.candidates(&codes[index], 1e-6);
            assert!(
                found.iter().any(|quad| quad.stars == stars[index]),
                "quad {index} could not find itself"
            );
        }
    }

    /// A tolerance wider than a bin must still return everything inside it --
    /// this is the case where the probe has to reach into neighbouring bins.
    #[test]
    fn tolerance_spanning_bins_finds_everything_within_it() {
        let fixture = fixture(100_000, 7);
        let codes = fixture.layer.codes();
        let tolerance = 0.05; // wider than one bin at the grids in play here

        for index in (0..codes.len()).step_by(211) {
            let probe = codes[index];
            let found = fixture.layer.candidates(&probe, tolerance);

            let expected = codes
                .iter()
                .filter(|candidate| {
                    candidate
                        .iter()
                        .zip(&probe)
                        .all(|(a, b)| (a - b).abs() <= tolerance as f32)
                })
                .count();

            assert_eq!(found.len(), expected, "probe {index} missed candidates");
        }
    }

    #[test]
    fn a_layer_built_against_another_star_table_is_rejected() {
        let fixture = fixture(50_000, 8);

        let other_dir = tempfile::tempdir().unwrap();
        let other_path = other_dir.path().join("stars.lis");
        write_star_table(
            uniform_sky(50_000, 9),
            StarTableOptions {
                order: TABLE_ORDER,
                ..Default::default()
            },
            &other_path,
        )
        .unwrap();
        let other = StarTable::open(&other_path).unwrap();

        let quad_path = fixture._dir.path().join("quads.lis");
        assert!(matches!(
            QuadLayer::open(&quad_path, &other),
            Err(Error::IndexStarTableMismatch)
        ));
    }

    #[test]
    fn the_written_layer_verifies() {
        let fixture = fixture(50_000, 10);
        fixture.layer.verify().unwrap();
    }

    #[test]
    fn scale_windows_of_consecutive_layers_meet() {
        for depth in 1..12u8 {
            let (coarse_min, coarse_max) = scale_bounds(depth - 1);
            let (fine_min, fine_max) = scale_bounds(depth);
            assert!(fine_max <= coarse_max, "layer {depth} is not finer");
            assert!(
                fine_max >= coarse_min * 0.999,
                "quad scales between layers {} and {depth} are not covered",
                depth - 1
            );
            let _ = fine_min;
        }
    }

    /// Every field size must be served by some layer. A gap here means a whole
    /// class of camera silently fails to solve.
    #[test]
    fn field_of_view_bands_leave_no_gap() {
        for depth in 1..12u8 {
            let (coarse_low, _) = field_of_view_bounds(depth - 1);
            let (_, fine_high) = field_of_view_bounds(depth);
            assert!(
                fine_high >= coarse_low,
                "no layer serves fields between {:.3}° and {:.3}°",
                fine_high.to_degrees(),
                coarse_low.to_degrees(),
            );
        }
    }
}
