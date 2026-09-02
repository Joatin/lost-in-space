//! Turning detected stars into quads that can be looked up in the index.
//!
//! This is the mirror image of the catalogue-side builder, and it deliberately
//! shares the code geometry with it -- [`QuadCode::from_points`] is the same
//! function the index was built with. Anything that diverged here would be
//! invisible until nothing solved.
//!
//! Two things differ from the catalogue side. The scale window is expressed as
//! a fraction of the image rather than an angle, because the plate scale is
//! exactly what is not yet known; and quads are produced in a deliberate order,
//! best first, because the solver tries them one at a time and stops as soon as
//! one verifies.

use crate::index::QuadCode;
use crate::primitives::Centroid;

/// How to pick stars and form quads from an image.
#[derive(Debug, Clone, Copy)]
pub struct ImageQuadOptions {
    /// Most detections to consider at all, brightest first.
    pub max_stars: usize,
    /// Stars kept per grid cell by [`select_stars`].
    pub stars_per_cell: usize,
    /// Selection grid cells across the image, per axis.
    pub grid: usize,
    /// Largest quad cell, as a fraction of the image diagonal.
    pub largest_cell: f64,
    /// Cell sizes to try, each half the last.
    ///
    /// The plate scale is unknown, so the image cannot know which of the
    /// index's layers it will match. Working through octaves of cell size
    /// covers all of them.
    pub scales: usize,
    /// Brightest stars kept per sub-cell when thinning, per scale.
    ///
    /// Deliberately more generous than the catalogue's own figure. Both sides
    /// keep "the brightest few" per sub-cell, but they disagree about which
    /// those are: the catalogue orders by Gaia G, the image by flux in the
    /// sensor's green channel, and a red star bright in one is faint in the
    /// other. Keeping extra depth here absorbs that disagreement instead of
    /// silently dropping the very star a catalogue quad needs.
    pub stars_per_subcell: usize,
    /// Anchor stars per cell.
    pub anchors_per_cell: usize,
    /// Partners to try per anchor.
    ///
    /// Set at or above `stars_per_subcell * 4` this becomes an exhaustive
    /// enumeration of the cell's baselines, which is the point: the catalogue's
    /// choice of partner was made from *its* star list, and no ranking the
    /// image can compute reproduces it. Enumerating every baseline instead
    /// removes the dependence on agreeing about brightness order altogether.
    pub partners_per_star: usize,
    /// Stars inside a baseline's circle to draw `C` and `D` from.
    pub inner_candidates: usize,
    /// Most quads any one cell may contribute.
    ///
    /// Without this the global budget is spent entirely on the first cells of
    /// the coarsest scale, and the rest of the frame is never enumerated at all.
    pub max_quads_per_cell: usize,
    /// Most quads to produce.
    pub max_quads: usize,
    /// Baselines worth building at all, in pixels.
    ///
    /// When the plate scale is known even roughly, most of the scale ladder
    /// describes quads no index layer could match, and building them is pure
    /// waste. The solver fills this in from the scale hint and the layers the
    /// index actually holds.
    pub baseline_range: Option<(f64, f64)>,
}

impl Default for ImageQuadOptions {
    fn default() -> Self {
        Self {
            max_stars: 20_000,
            stars_per_cell: 40,
            grid: 6,
            largest_cell: 0.5,
            scales: 4,
            stars_per_subcell: 12,
            anchors_per_cell: 64,
            partners_per_star: 64,
            inner_candidates: 16,
            max_quads_per_cell: 40_000,
            max_quads: 2_000_000,
            baseline_range: None,
        }
    }
}

/// A quad measured in an image.
#[derive(Debug, Clone, Copy)]
pub struct ImageQuad {
    /// The shape of these four stars, in the form the index is searched by.
    pub code: QuadCode,
    /// Pixel positions in the code's own `A`, `B`, `C`, `D` order, so they pair
    /// directly with a matched catalogue quad's stars.
    pub pixels: [[f64; 2]; 4],
    /// Length of the `A`-`B` baseline in pixels.
    ///
    /// Together with a layer's angular quad size this gives the plate scale a
    /// match would imply, which is enough to rule most layers out before any
    /// lookup is done.
    pub baseline: f64,
}

/// Selects well-spread, bright stars from a detection list.
///
/// Detection tends to crowd: a bright nebula or a dense cluster can supply
/// hundreds of centroids in one corner. Taking the brightest overall would
/// build every quad from that corner, so this takes the brightest few from each
/// cell of a coarse grid instead -- the same reasoning as thinning the
/// catalogue by sub-cell.
pub fn select_stars(
    centroids: &[Centroid],
    width: u32,
    height: u32,
    options: &ImageQuadOptions,
) -> Vec<[f64; 2]> {
    let grid = options.grid.max(1);
    let cell_width = f64::from(width) / grid as f64;
    let cell_height = f64::from(height) / grid as f64;

    let mut cells: Vec<Vec<&Centroid>> = vec![Vec::new(); grid * grid];
    for centroid in centroids {
        let column = ((centroid.position.x / cell_width) as usize).min(grid - 1);
        let row = ((centroid.position.y / cell_height) as usize).min(grid - 1);
        cells[row * grid + column].push(centroid);
    }

    let mut selected: Vec<&Centroid> = Vec::new();
    for cell in &mut cells {
        // Flux is the better brightness proxy; detection sorts by FWHM.
        cell.sort_by(|a, b| b.flux.total_cmp(&a.flux));
        selected.extend(cell.iter().take(options.stars_per_cell));
    }

    // Brightest first overall, so the most reliable centroids anchor the first
    // quads the solver tries.
    selected.sort_by(|a, b| b.flux.total_cmp(&a.flux));
    selected
        .into_iter()
        .map(|centroid| [centroid.position.x, centroid.position.y])
        .collect()
}

/// Builds quads from an image's detected stars, most promising first.
///
/// # Why this mirrors the catalogue builder
///
/// A match requires the image to propose the *same four stars* the index
/// stored. The index chose them by a specific procedure: inside one cell, take
/// the brightest stars, anchor on them in brightness order, pair each with the
/// brightest partners in the cell's neighbourhood, and close the quad with the
/// brightest two inside the baseline's circle.
///
/// Approximating that with a global rule does not work, and fails in a way
/// worth recording: ranking partners by brightness across the whole frame is
/// nothing like ranking them within one cell, because a star that is the
/// catalogue's 16th choice in its cell can be the frame's several-hundredth
/// overall. Quads that were perfectly findable -- all four stars detected,
/// selected, and reproducing the stored code -- were simply never proposed.
///
/// So this runs the catalogue's own procedure over the image, on a pixel grid
/// instead of HEALPix cells, at several cell sizes because the plate scale is
/// not yet known.
pub fn build_image_quads(
    centroids: &[Centroid],
    width: u32,
    height: u32,
    options: &ImageQuadOptions,
) -> Vec<ImageQuad> {
    let mut source = ImageQuadSource::new(centroids, width, height, options);
    let mut quads = Vec::new();
    source.extend_to(&mut quads, usize::MAX);
    quads
}

/// The quads of an image, produced on demand in the order the solver tries them.
///
/// A blind solve usually succeeds within its first few hundred quads, and the
/// full enumeration runs to millions: building all of them first cost a quarter
/// of a second and a couple of hundred megabytes per solve, of which the search
/// then read well under one percent. So the enumeration is resumable, and the
/// search asks for more only when it has run out.
///
/// The order is exactly [`build_image_quads`]'s -- coarsest scale first, cells
/// in row order within a scale, a cell's quads brightest-anchor first -- and a
/// cell is the unit of work, since its enumeration is bounded by
/// [`ImageQuadOptions::max_quads_per_cell`].
pub struct ImageQuadSource {
    /// Every detection, brightest first, truncated to `max_stars`.
    stars: Vec<[f64; 2]>,
    width: f64,
    height: f64,
    options: ImageQuadOptions,
    /// Scales not yet begun, largest cell first.
    remaining_scales: std::vec::IntoIter<f64>,
    /// The scale being enumerated, and the next cell of it to visit.
    current: Option<(ScaleGrid, usize)>,
    emitted: usize,
}

impl ImageQuadSource {
    /// Prepares the enumeration without building anything yet.
    pub fn new(
        centroids: &[Centroid],
        width: u32,
        height: u32,
        options: &ImageQuadOptions,
    ) -> Self {
        // Every detection, brightest first. Pre-thinning on a fixed grid would
        // fight the per-scale thinning below, which is what actually matches the
        // image's star density to the catalogue's: the index keeps a fixed number
        // per sub-cell of each layer, so doing the same here at the same scale
        // reproduces the same density, and with it the same brightness ordering the
        // index's choices were made from.
        let mut stars: Vec<[f64; 2]> = {
            let mut sorted: Vec<&Centroid> = centroids.iter().collect();
            sorted.sort_by(|a, b| b.flux.total_cmp(&a.flux));
            sorted
                .into_iter()
                .map(|centroid| [centroid.position.x, centroid.position.y])
                .collect()
        };
        stars.truncate(options.max_stars);

        let (width, height) = (f64::from(width), f64::from(height));
        let diagonal = width.hypot(height);

        // Coarsest scale first. The solver tries quads in order and stops at the
        // first that verifies, so this ordering decides how long a blind solve
        // takes. Coarse quads are far fewer -- a big cell holds one quad where
        // sixteen small ones hold sixteen -- so trying them first costs little and
        // often finds the answer before the expensive scales are reached.
        // Interleaving the scales was tried and is markedly worse, because it
        // delays every scale rather than finishing the cheap one.
        let mut scales = Vec::new();
        let mut cell_size = options.largest_cell * diagonal;
        for _ in 0..options.scales.max(1) {
            // This scale produces baselines in [cell/2, cell]; skip it outright if
            // no layer could match anything in that range.
            let useful = options
                .baseline_range
                .is_none_or(|(low, high)| cell_size >= low && cell_size / 2.0 <= high);
            if useful && cell_size > 1.0 {
                scales.push(cell_size);
            }
            cell_size /= 2.0;
        }
        if stars.len() < 4 {
            scales.clear();
        }

        Self {
            stars,
            width,
            height,
            options: *options,
            remaining_scales: scales.into_iter(),
            current: None,
            emitted: 0,
        }
    }

    /// Whether every quad has been produced.
    pub fn is_exhausted(&self) -> bool {
        self.emitted >= self.options.max_quads
            || (self.current.is_none() && self.remaining_scales.len() == 0)
    }

    /// Appends quads until `quads` holds at least `len`, or nothing is left.
    ///
    /// Whole cells are appended, so the result may overshoot. Returns how many
    /// were added.
    pub fn extend_to(&mut self, quads: &mut Vec<ImageQuad>, len: usize) -> usize {
        let before = quads.len();
        while quads.len() < len && self.emitted < self.options.max_quads {
            let Some((grid, cell)) = self.current.as_mut() else {
                match self.remaining_scales.next() {
                    Some(cell_size) => {
                        let grid = ScaleGrid::new(
                            &self.stars,
                            self.width,
                            self.height,
                            cell_size,
                            &self.options,
                        );
                        self.current = Some((grid, 0));
                        continue;
                    }
                    None => break,
                }
            };
            if *cell >= grid.cells.len() {
                self.current = None;
                continue;
            }
            let budget = self.options.max_quads - self.emitted;
            self.emitted += grid.collect_cell(&self.stars, *cell, &self.options, budget, quads);
            *cell += 1;
        }
        quads.len() - before
    }
}

/// One rung of the scale ladder: the stars thinned and bucketed for a cell size.
struct ScaleGrid {
    cell_size: f64,
    columns: usize,
    rows: usize,
    /// Star indices per cell, brightest first.
    cells: Vec<Vec<u32>>,
}

impl ScaleGrid {
    /// Runs the catalogue's thinning over a pixel grid of the given cell size.
    ///
    /// Stars are carried as indices into `stars`, which is brightest first. That is
    /// not incidental bookkeeping: every cap below -- anchors per cell, partners per
    /// anchor, candidates inside the circle -- takes a prefix, and a prefix is only
    /// meaningful if the order is brightness. Grouping stars by bucket and
    /// concatenating loses that order, and the caps then slice off arbitrary
    /// spatial subsets instead of the brightest few, which silently prevents the
    /// quads the index actually holds from ever being proposed.
    fn new(
        stars: &[[f64; 2]],
        width: f64,
        height: f64,
        cell_size: f64,
        options: &ImageQuadOptions,
    ) -> Self {
        let columns = (width / cell_size).ceil().max(1.0) as usize;
        let rows = (height / cell_size).ceil().max(1.0) as usize;

        let sub_size = cell_size / 2.0;
        let sub_columns = (width / sub_size).ceil().max(1.0) as usize;
        let sub_rows = (height / sub_size).ceil().max(1.0) as usize;

        let cell_of = |star: [f64; 2]| {
            let column = ((star[0] / cell_size) as usize).min(columns - 1);
            let row = ((star[1] / cell_size) as usize).min(rows - 1);
            row * columns + column
        };

        // Thin by sub-cell, keeping the brightest few, as the catalogue does.
        let mut per_subcell = vec![0usize; sub_columns * sub_rows];
        let mut cells: Vec<Vec<u32>> = vec![Vec::new(); columns * rows];
        for (index, star) in stars.iter().enumerate() {
            let column = ((star[0] / sub_size) as usize).min(sub_columns - 1);
            let row = ((star[1] / sub_size) as usize).min(sub_rows - 1);
            let slot = row * sub_columns + column;
            if per_subcell[slot] < options.stars_per_subcell {
                per_subcell[slot] += 1;
                // `stars` is brightest first, so pushing in order keeps each cell
                // brightest first too.
                cells[cell_of(*star)].push(index as u32);
            }
        }

        Self {
            cell_size,
            columns,
            rows,
            cells,
        }
    }

    /// Enumerates one cell's quads, appending at most `budget` of them.
    ///
    /// Returns how many were appended.
    fn collect_cell(
        &self,
        stars: &[[f64; 2]],
        cell: usize,
        options: &ImageQuadOptions,
        budget: usize,
        quads: &mut Vec<ImageQuad>,
    ) -> usize {
        let anchors = &self.cells[cell];
        if anchors.is_empty() {
            return 0;
        }
        let row = cell / self.columns;
        let column = cell % self.columns;

        let min_baseline = self.cell_size / 2.0;
        let max_baseline = self.cell_size;

        // The pool is this cell and its eight neighbours, which is what
        // confines a quad of at most one cell's width. Sorting by index
        // restores brightness order across the merged cells.
        let mut pool: Vec<u32> = Vec::new();
        for neighbour_row in row.saturating_sub(1)..=(row + 1).min(self.rows - 1) {
            for neighbour_column in column.saturating_sub(1)..=(column + 1).min(self.columns - 1) {
                pool.extend(&self.cells[neighbour_row * self.columns + neighbour_column]);
            }
        }
        if pool.len() < 4 {
            return 0;
        }
        pool.sort_unstable();

        let start = quads.len();
        let limit = start + options.max_quads_per_cell.min(budget);

        'cell: for anchor_index in anchors.iter().take(options.anchors_per_cell) {
            let anchor = stars[*anchor_index as usize];
            let mut partners = 0;

            for partner_index in &pool {
                // Exhausting this anchor's partners moves on to the next
                // anchor; only the cell's budget ends the cell.
                if partners >= options.partners_per_star {
                    break;
                }
                if quads.len() >= limit {
                    break 'cell;
                }
                if partner_index == anchor_index {
                    continue;
                }
                let partner = stars[*partner_index as usize];

                let baseline = distance(anchor, partner);
                if baseline < min_baseline || baseline > max_baseline {
                    continue;
                }
                partners += 1;

                // `C` and `D` must lie inside the circle on `AB` as
                // diameter, the same containment rule the index was built
                // with.
                let midpoint = [
                    (anchor[0] + partner[0]) / 2.0,
                    (anchor[1] + partner[1]) / 2.0,
                ];
                let radius = baseline / 2.0;

                let inner: Vec<[f64; 2]> = pool
                    .iter()
                    .filter(|index| *index != anchor_index && *index != partner_index)
                    .map(|index| stars[*index as usize])
                    .filter(|star| distance(*star, midpoint) <= radius)
                    .take(options.inner_candidates)
                    .collect();

                for third in 0..inner.len() {
                    for fourth in third + 1..inner.len() {
                        let points = [anchor, partner, inner[third], inner[fourth]];
                        let Some(code) = QuadCode::from_points(&points) else {
                            continue;
                        };

                        // Reorder pixels into the code's own A/B/C/D order
                        // and renumber the code to match, so a later
                        // relabelling -- a mirror, or a tie-break
                        // alternative -- indexes `pixels` directly.
                        let pixels = code.order.map(|index| points[index as usize]);
                        quads.push(ImageQuad {
                            code: QuadCode {
                                values: code.values,
                                order: [0, 1, 2, 3],
                            },
                            pixels,
                            baseline: distance(pixels[0], pixels[1]),
                        });

                        if quads.len() >= limit {
                            break 'cell;
                        }
                    }
                }
            }
        }

        quads.len() - start
    }
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng, rngs::StdRng};

    fn centroid(x: f64, y: f64, flux: f64) -> Centroid {
        Centroid {
            position: crate::primitives::PixelPosition { x, y },
            flux,
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.1,
        }
    }

    fn random_field(count: usize, width: u32, height: u32, seed: u64) -> Vec<Centroid> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                centroid(
                    rng.random_range(0.0..f64::from(width)),
                    rng.random_range(0.0..f64::from(height)),
                    rng.random_range(1.0..1000.0),
                )
            })
            .collect()
    }

    #[test]
    fn selection_spreads_across_the_image() {
        // A thousand bright stars crammed into one corner, plus a sparse
        // scattering everywhere else. Naive brightest-first would take only the
        // corner.
        let mut centroids: Vec<Centroid> = (0..1000)
            .map(|i| centroid(f64::from(i % 50), f64::from(i / 50), 10_000.0))
            .collect();
        centroids.extend(random_field(500, 4000, 3000, 1));

        let options = ImageQuadOptions::default();
        let selected = select_stars(&centroids, 4000, 3000, &options);

        let occupied = selected
            .iter()
            .map(|[x, y]| {
                let column = (x / (4000.0 / 4.0)) as usize;
                let row = (y / (3000.0 / 4.0)) as usize;
                row * 4 + column
            })
            .collect::<std::collections::HashSet<_>>();

        assert!(
            occupied.len() >= 12,
            "stars came from only {} of 16 cells",
            occupied.len()
        );
    }

    /// Baselines must fall inside the scale ladder the cells define, since that
    /// is what lines them up with the index's layers.
    #[test]
    fn quads_respect_the_scale_ladder() {
        let centroids = random_field(600, 4000, 3000, 2);
        let options = ImageQuadOptions::default();
        let quads = build_image_quads(&centroids, 4000, 3000, &options);

        assert!(!quads.is_empty(), "no quads were built");

        let diagonal = (4000.0f64.powi(2) + 3000.0f64.powi(2)).sqrt();
        let largest = options.largest_cell * diagonal;
        let smallest = largest / 2.0f64.powi(options.scales as i32 - 1);

        for quad in &quads {
            let baseline = distance(quad.pixels[0], quad.pixels[1]);
            assert!(
                baseline >= smallest / 2.0 * 0.999 && baseline <= largest * 1.001,
                "baseline {baseline} outside [{}, {largest}]",
                smallest / 2.0
            );
        }
    }

    /// Quads must be spread over the frame, not clustered where enumeration
    /// happened to start.
    #[test]
    fn quads_cover_the_whole_frame() {
        let centroids = random_field(2000, 4000, 3000, 8);
        let quads = build_image_quads(&centroids, 4000, 3000, &ImageQuadOptions::default());

        let occupied = quads
            .iter()
            .map(|quad| {
                let column = (quad.pixels[0][0] / 1000.0) as usize;
                let row = (quad.pixels[0][1] / 750.0) as usize;
                row * 4 + column
            })
            .collect::<std::collections::HashSet<_>>();

        assert!(
            occupied.len() >= 12,
            "quads anchored in only {} of 16 regions",
            occupied.len()
        );
    }

    /// The pixels must be stored in the code's own order, or the
    /// correspondences a match implies would be scrambled.
    #[test]
    fn pixels_are_stored_in_code_order() {
        let centroids = random_field(400, 4000, 3000, 3);
        let quads = build_image_quads(&centroids, 4000, 3000, &ImageQuadOptions::default());

        for quad in &quads {
            let recomputed = QuadCode::from_points(&quad.pixels).expect("valid quad");
            // Re-coding the already-ordered pixels must be the identity.
            assert_eq!(
                recomputed.order,
                [0, 1, 2, 3],
                "pixels are not in code order"
            );
            for (a, b) in recomputed.values.iter().zip(&quad.code.values) {
                assert!((a - b).abs() < 1e-6, "re-coding changed the code");
            }
        }
    }

    #[test]
    fn too_few_stars_produce_no_quads() {
        let centroids = random_field(3, 4000, 3000, 4);
        assert!(build_image_quads(&centroids, 4000, 3000, &ImageQuadOptions::default()).is_empty());
    }

    #[test]
    fn quad_count_is_bounded() {
        let centroids = random_field(5000, 4000, 3000, 5);
        let options = ImageQuadOptions {
            max_quads: 50,
            ..Default::default()
        };
        let quads = build_image_quads(&centroids, 4000, 3000, &options);
        assert!(quads.len() <= 50, "produced {} quads", quads.len());
    }
}
