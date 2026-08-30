//! Planning and building a complete sky index, and opening one for queries.
//!
//! # Choosing layers
//!
//! Which scale layers an index can carry is a property of the catalogue, not a
//! choice. A layer at depth `d` divides the sky into `12 * 4^d` cells and needs
//! enough stars in each to build quads at all; below roughly thirty stars per
//! cell, quads become sparse and coverage turns patchy exactly where the sky is
//! thinnest. Rather than let that happen quietly, the planner derives the
//! usable depth range from the catalogue's own density and reports the field
//! sizes the result can actually solve.
//!
//! A Gaia subset cut at G<16 holds about 78 million stars, which supports
//! depths up to 8 -- fields down to about a quarter of a degree. A brighter cut
//! supports fewer layers, and stops at correspondingly wider fields.

use std::path::{Path, PathBuf};

use log::info;

use super::quad_layer::{
    LayerOptions, LayerStats, QuadLayer, build_quad_layer, field_of_view_bounds, scale_bounds,
    write_quad_layer,
};
use super::star_table::{RawStar, StarTable, StarTableOptions, write_star_table};
use crate::Error;

/// File name of the star table within an index directory.
pub const STAR_TABLE_FILE: &str = "stars.lis";

/// The file name of the quad layer at `depth`.
pub fn layer_file_name(depth: u8) -> String {
    format!("quads-d{depth:02}.lis")
}

/// How to build a whole index.
#[derive(Debug, Clone)]
pub struct IndexOptions {
    /// How the star table itself is written: order, epoch, magnitude cut.
    pub star_table: StarTableOptions,
    /// Template for each layer; the depth is filled in by the planner.
    pub layer: LayerOptions,
    /// Depths to build. When `None`, the planner derives them from density.
    pub depths: Option<Vec<u8>>,
    /// Average stars per cell a depth needs before it is worth building.
    pub min_stars_per_cell: f64,
}

impl Default for IndexOptions {
    fn default() -> Self {
        Self {
            star_table: StarTableOptions::default(),
            layer: LayerOptions::default(),
            depths: None,
            // Four stars make a quad; thirty per cell leaves enough choice to
            // fill every sub-cell's quota even where the sky is thin.
            min_stars_per_cell: 30.0,
        }
    }
}

/// The depths worth building for a catalogue of `n_stars`, shallowest first.
///
/// The shallow end stops at depth 1: depth 0 has twelve cells covering nearly
/// sixty degrees each, which is wider than any field a plate solver is asked
/// about. The deep end is wherever density runs out, or the star table's own
/// order -- cells finer than the offset table cannot be sliced.
pub fn plan_depths(n_stars: usize, max_depth: u8, min_stars_per_cell: f64) -> Vec<u8> {
    (1..=max_depth)
        .filter(|depth| {
            let cells = 12.0 * 4.0f64.powi(i32::from(*depth));
            n_stars as f64 / cells >= min_stars_per_cell
        })
        .collect()
}

/// What a build produced.
#[derive(Debug, Clone)]
pub struct BuildReport {
    /// Where the star table was written.
    pub star_table: PathBuf,
    /// How many stars it holds.
    pub n_stars: usize,
    /// One entry per layer built, coarsest first.
    pub layers: Vec<LayerReport>,
}

/// What one layer of a build produced.
#[derive(Debug, Clone)]
pub struct LayerReport {
    /// HEALPix order this layer's quads were built in.
    pub depth: u8,
    /// Where the layer was written.
    pub path: PathBuf,
    /// Quad counts and coverage holes; see [`LayerStats`].
    pub stats: LayerStats,
    /// Field sizes this layer serves, in radians.
    pub field_of_view: (f64, f64),
}

/// Builds a complete index into `directory`.
pub fn build_index(
    stars: Vec<RawStar>,
    directory: &Path,
    options: &IndexOptions,
) -> crate::Result<BuildReport> {
    if stars.is_empty() {
        return Err(Error::EmptyCatalogue);
    }
    std::fs::create_dir_all(directory)?;

    let n_stars = stars.len();
    let star_path = directory.join(STAR_TABLE_FILE);

    info!("Writing star table for {n_stars} stars");
    write_star_table(stars, options.star_table, &star_path)?;
    let table = StarTable::open(&star_path)?;

    let depths = match &options.depths {
        Some(depths) => depths.clone(),
        None => plan_depths(
            n_stars,
            options.star_table.order,
            options.min_stars_per_cell,
        ),
    };

    if depths.is_empty() {
        return Err(Error::CatalogueTooSparse);
    }

    let mut layers = Vec::new();
    for depth in depths {
        let layer_options = LayerOptions {
            depth,
            ..options.layer
        };

        let (min_scale, max_scale) = scale_bounds(depth);
        info!(
            "Building layer at depth {depth}: quads {:.1}'-{:.1}'",
            min_scale.to_degrees() * 60.0,
            max_scale.to_degrees() * 60.0
        );

        let (quads, stats) = build_quad_layer(&table, &layer_options);
        let path = directory.join(layer_file_name(depth));
        write_quad_layer(
            quads,
            &table,
            &layer_options,
            stats.faintest_magnitude,
            &path,
        )?;

        info!(
            "  {} quads, {} of {} cells empty",
            stats.quads, stats.empty_cells, stats.cells
        );
        for (cell, available) in &stats.empty_cell_samples {
            info!("    empty cell {cell} had {available} stars available");
        }

        layers.push(LayerReport {
            depth,
            path,
            stats,
            field_of_view: field_of_view_bounds(depth),
        });
    }

    Ok(BuildReport {
        star_table: star_path,
        n_stars,
        layers,
    })
}

/// A complete index, mapped and ready to query.
pub struct SkyIndex {
    stars: StarTable,
    layers: Vec<QuadLayer>,
}

impl SkyIndex {
    /// Opens the index in `directory`.
    ///
    /// Every layer found is checked against the star table it names, so an
    /// index assembled from mismatched pieces fails here rather than solving to
    /// the wrong part of the sky.
    pub fn open(directory: &Path) -> crate::Result<Self> {
        let stars = StarTable::open(&directory.join(STAR_TABLE_FILE))?;

        let mut layers = Vec::new();
        for depth in 0..=realpix::MAX_DEPTH {
            let path = directory.join(layer_file_name(depth));
            if path.exists() {
                layers.push(QuadLayer::open(&path, &stars)?);
            }
        }

        if layers.is_empty() {
            return Err(Error::IndexHasNoLayers);
        }

        // Finest first: a narrow field is the common case, and its layer should
        // be tried before the wide ones.
        layers.sort_by_key(|layer| std::cmp::Reverse(layer.depth()));

        Ok(Self { stars, layers })
    }

    /// The catalogue stars this index was built from.
    pub fn stars(&self) -> &StarTable {
        &self.stars
    }

    /// Every quad layer, finest first.
    pub fn layers(&self) -> &[QuadLayer] {
        &self.layers
    }

    /// The layers worth searching for a field spanning `field_of_view` radians.
    ///
    /// A quad has to fit inside the field, and wants to span a decent fraction
    /// of it -- too small a quad measures its own centroid noise rather than
    /// the sky.
    pub fn layers_for_field(&self, field_of_view: f64) -> impl Iterator<Item = &QuadLayer> {
        self.layers.iter().filter(move |layer| {
            let (min_fov, max_fov) = field_of_view_bounds(layer.depth());
            field_of_view >= min_fov && field_of_view <= max_fov
        })
    }

    /// The narrowest and widest fields any of this index's layers can serve,
    /// in radians.
    ///
    /// The union across layers, so a field inside this range has *some* layer
    /// that could match it. Outside it, none can, and a solve would search the
    /// whole index to no purpose.
    pub fn field_of_view(&self) -> (f64, f64) {
        let mut narrowest = f64::MAX;
        let mut widest = 0.0f64;
        for layer in &self.layers {
            let (min_fov, max_fov) = field_of_view_bounds(layer.depth());
            narrowest = narrowest.min(min_fov);
            widest = widest.max(max_fov);
        }
        if self.layers.is_empty() {
            (0.0, 0.0)
        } else {
            (narrowest, widest)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planning_stops_where_density_runs_out() {
        // 2.5 million stars: 12 * 4^6 = 49152 cells gives ~50 per cell, but
        // depth 7 would leave only ~12.
        let depths = plan_depths(2_482_633, 8, 30.0);
        assert_eq!(depths, vec![1, 2, 3, 4, 5, 6]);
    }

    #[test]
    fn a_denser_catalogue_reaches_deeper() {
        let depths = plan_depths(77_952_319, 8, 30.0);
        assert_eq!(*depths.last().unwrap(), 8);
    }

    #[test]
    fn a_tiny_catalogue_supports_nothing() {
        assert!(plan_depths(100, 8, 30.0).is_empty());
    }

    #[test]
    fn planning_never_exceeds_the_star_table_order() {
        let depths = plan_depths(usize::MAX / 2, 6, 30.0);
        assert_eq!(*depths.last().unwrap(), 6);
    }

    #[test]
    fn layer_file_names_are_stable() {
        assert_eq!(layer_file_name(3), "quads-d03.lis");
        assert_eq!(layer_file_name(12), "quads-d12.lis");
    }
}
