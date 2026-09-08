//! Building and querying the whole-sky index used for blind plate solving.

mod builder;
mod code;
mod format;
mod manifest;
mod quad_layer;
mod star_table;

pub use self::builder::{
    BuildReport, IndexOptions, LayerReport, STAR_TABLE_FILE, SkyIndex, build_index,
    layer_file_name, plan_depths,
};
pub use self::code::{CODE_MAX, CODE_MIN, CODE_SPAN, Point, QuadCode, project_about_centroid};
pub use self::format::{
    MAX_BINS, MIN_BINS, QuadLayerHeader, Star, StarTableHeader, bin_count, bin_key, choose_bins,
};
pub use self::manifest::{
    DEFAULT_BASE_URL, MAX_ASSET_BYTES, PART_BYTES, PUBLISHED, PublishedIndex, recommended,
};
pub use self::quad_layer::{
    LayerOptions, LayerStats, QuadLayer, QuadMatch, build_quad_layer, field_of_view_bounds,
    scale_bounds, write_quad_layer,
};
pub use self::star_table::{
    RawStar, StarTable, StarTableOptions, position_at_epoch, write_star_table,
};
