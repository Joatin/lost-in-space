//! On-disk layout of the sky index.
//!
//! Both files are written so that the in-memory representation *is* the file:
//! they are memory-mapped and cast in place, with no parsing and no load-time
//! index construction. That is what keeps opening an index instant regardless
//! of how large it is, and it is why every record here is `repr(C)` and free of
//! padding.
//!
//! # The two files
//!
//! * [`StarTableHeader`] -- every star in the catalogue, sorted by HEALPix
//!   NESTED index. Used to verify a match and fit the final WCS.
//! * [`QuadLayerHeader`] -- one scale layer of quads, each referring to stars by
//!   their row in the star table.
//!
//! # Endianness
//!
//! Records are cast straight from the mapping, so the files are little-endian
//! and not portable to a big-endian host. Every platform this runs on is
//! little-endian; [`Header::validate`] would need an explicit byte swap before
//! that stops being true.

use bytemuck::{Pod, Zeroable};

use super::code::{CODE_MIN, CODE_SPAN};

/// Bumped whenever the layout below changes incompatibly.
pub const FORMAT_VERSION: u32 = 3;

pub const STAR_MAGIC: [u8; 8] = *b"LIS-STAR";
pub const QUAD_MAGIC: [u8; 8] = *b"LIS-QUAD";

/// The finest code grid any layer uses.
///
/// Bin width trades table size against candidate-list length: coarser bins mean
/// a smaller table but longer linear scans, finer bins the reverse, and the
/// table grows as the fourth power. 32 puts the average bin at a few dozen
/// quads -- a contiguous scan of a few hundred bytes.
pub const MAX_BINS: u32 = 32;

/// The coarsest grid worth building.
pub const MIN_BINS: u32 = 4;

/// Target number of quads per bin.
const QUADS_PER_BIN: usize = 4;

/// The grid resolution to use for a layer holding `n_quads` quads.
///
/// A fixed resolution would give every layer the same 4 MB table, which is
/// nothing next to a deep layer's hundreds of megabytes of quads but is 99% of
/// a shallow layer's file -- the widest layer holds under a thousand quads.
/// Sizing the grid to the layer removes that waste outright, and does it
/// without giving up the single indexed read that a hashed directory over
/// occupied bins would have cost.
pub fn choose_bins(n_quads: usize) -> u32 {
    let target = (n_quads / QUADS_PER_BIN).max(1);
    let mut bins = MIN_BINS;
    while bins < MAX_BINS && bin_count(bins + 1) <= target {
        bins += 1;
    }
    bins
}

/// Number of bins in a grid of the given resolution.
pub const fn bin_count(bins: u32) -> usize {
    (bins as usize).pow(4)
}

/// Header of the star table. Exactly 128 bytes; the body follows immediately.
///
/// Body layout: `u32` cell offsets, `BIN`-aligned, then [`Star`] records, then
/// the Gaia source identifiers as `u64`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub struct StarTableHeader {
    /// Identifies the file as a star table; anything else is rejected on open.
    pub magic: [u8; 8],
    /// Format version. A file from another version is refused rather than read.
    pub version: u32,
    /// HEALPix order the cell offset table is built at.
    pub order: u32,
    /// How many stars the table holds.
    pub n_stars: u64,
    /// Julian year the positions have been proper-motion corrected to.
    pub epoch: f64,
    /// Magnitude of the brightest star in the table.
    pub mag_min: f32,
    /// Magnitude of the faintest, which is the cut the catalogue was built to.
    pub mag_max: f32,
    /// BLAKE3 of everything after this header.
    pub body_hash: [u8; 32],
    /// Padding to 128 bytes, kept zero, so fields can be added without moving
    /// the body.
    pub reserved: [u8; 56],
}

/// Header of one quad layer. Exactly 128 bytes.
///
/// Body layout: `u32` bin offsets (`BIN_COUNT + 1` of them), then the codes,
/// then the star references -- codes and references both in bin order, so a
/// bin's quads are contiguous in both and need no indirection.
#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub struct QuadLayerHeader {
    /// Identifies the file as a quad layer.
    pub magic: [u8; 8],
    /// Format version. A file from another version is refused rather than read.
    pub version: u32,
    /// HEALPix order whose cells this layer's quads were built in.
    pub depth: u32,
    /// How many quads this layer holds.
    pub n_quads: u64,
    /// Smallest quad diameter in this layer, in radians.
    pub min_scale: f64,
    /// Largest quad diameter in this layer, in radians.
    pub max_scale: f64,
    /// Code grid resolution this layer was written with; see [`choose_bins`].
    pub bins: u32,
    /// Faintest magnitude that survived thinning, for reporting.
    pub mag_limit: f32,
    /// BLAKE3 of the star table body this layer's indices refer to.
    ///
    /// Quads reference stars by *row*, so pairing a layer with the wrong star
    /// table would not fail loudly -- it would silently solve to the wrong part
    /// of the sky. Checking this on open is what stops that.
    pub star_hash: [u8; 32],
    /// BLAKE3 of everything after this header.
    pub body_hash: [u8; 32],
    /// Padding to 128 bytes, kept zero.
    pub reserved: [u8; 16],
}

/// One catalogue star, as stored.
///
/// The position is a unit vector rather than a right ascension and declination:
/// every geometric operation downstream is a dot or cross product, which
/// removes the pole and RA-wraparound special cases entirely, and it saves two
/// trigonometric calls per star at query time.
///
/// # Why the vector is single precision
///
/// A unit vector's components are all in `[-1, 1]`, so an `f32` resolves them
/// to about 6e-8 -- a hundredth of an arcsecond on the sky. Measured residuals
/// against real frames are 0.28" to 0.43" rms, so the stored position sits some
/// thirty times below the noise the solver already lives with. Solving the
/// three test frames before and after gives the same centre to every digit
/// printed, the same plate scale, and a residual that moves by 0.009".
///
/// What it buys is size: the record is 20 bytes rather than 32, which takes the
/// deepest index's star table from 2.91 to 2.04 GiB, and takes the same
/// fraction off the working set of the verification loop, where every catalogue
/// star in the field is projected for every candidate.
///
/// The vector is *close* to unit rather than exactly so -- rounding three
/// components independently costs up to about 1e-7 of length. Everything that
/// reads it either normalises (`hash_vec`), takes a ratio in which the length
/// cancels (the gnomonic projection in [`crate::solve::Wcs`]), or uses the
/// `atan2` form of the angle between two vectors, which has no domain to fall
/// outside of. Adding an `acos(dot(a, b))` anywhere would be the one way to
/// make this precision visible, as a `NaN`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Pod, Zeroable)]
pub struct Star {
    /// Direction on the sky, as a very nearly unit vector.
    ///
    /// Private because its precision is a storage decision rather than part of
    /// the API: read it through [`Star::xyz`], which widens it to the `f64`
    /// every geometric routine here works in.
    unit: [f32; 3],
    /// Gaia G magnitude.
    pub mag: f32,
    /// Gaia `BP - RP` colour, or `NaN` where the catalogue had none.
    ///
    /// Read it through [`crate::index::StarTable::colour`], which turns the
    /// `NaN` into a `None` rather than letting it leak into arithmetic.
    pub colour: f32,
}

impl Star {
    /// A star at a direction, with a magnitude and no colour.
    pub fn new(xyz: [f64; 3], mag: f32) -> Self {
        Self::with_colour(xyz, mag, None)
    }

    /// A star with a `BP - RP` colour, where the catalogue had one.
    pub fn with_colour(xyz: [f64; 3], mag: f32, colour: Option<f32>) -> Self {
        Self {
            unit: [xyz[0] as f32, xyz[1] as f32, xyz[2] as f32],
            mag,
            colour: colour.unwrap_or(f32::NAN),
        }
    }

    /// Direction on the sky, as a unit vector.
    ///
    /// Widened from the stored `f32` triple. This is the position the index was
    /// *built* against -- the builder rounds before it assigns a star to a
    /// HEALPix cell -- so recomputing a cell from it here reproduces the
    /// build's own answer rather than one that can differ at a cell boundary.
    #[inline]
    pub fn xyz(&self) -> [f64; 3] {
        [
            f64::from(self.unit[0]),
            f64::from(self.unit[1]),
            f64::from(self.unit[2]),
        ]
    }
}

/// Rows of the star table forming one quad, in `A`, `B`, `C`, `D` order.
pub type QuadStars = [u32; 4];

/// A quad's canonical code, as stored.
pub type QuadCodeValues = [f32; 4];

/// The lookup grid cell a code falls in.
///
/// Each component contributes `log2(bins)` bits, so the key stays well inside
/// a `u32` for any sane `bins` -- see [`choose_bins`].
pub fn bin_key(code: &QuadCodeValues, bins: u32) -> u32 {
    let mut key = 0;
    for value in code {
        key = key * bins + bin_axis(f64::from(*value), bins);
    }
    key
}

/// The bin index of a single code component, clamped to the valid range.
///
/// Clamping rather than rejecting matters: a code component can land a rounding
/// step outside the containment circle's bounding box, and dropping the quad
/// over that would leave a hole in the sky.
pub fn bin_axis(value: f64, bins: u32) -> u32 {
    let scaled = (value - CODE_MIN) / CODE_SPAN * f64::from(bins);
    (scaled as i64).clamp(0, i64::from(bins) - 1) as u32
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::code::CODE_MAX;

    #[test]
    fn headers_are_the_declared_size() {
        assert_eq!(core::mem::size_of::<StarTableHeader>(), 128);
        assert_eq!(core::mem::size_of::<QuadLayerHeader>(), 128);
    }

    #[test]
    fn star_records_are_free_of_padding() {
        assert_eq!(core::mem::size_of::<Star>(), 20);
        assert_eq!(
            core::mem::size_of::<Star>(),
            core::mem::size_of::<[f32; 3]>() + 2 * core::mem::size_of::<f32>()
        );
    }

    /// The stored vector has to survive the round trip to well inside the
    /// solver's own noise floor. A hundredth of an arcsecond is some thirty
    /// times finer than the 0.28" residuals measured against real frames.
    #[test]
    fn stored_positions_keep_hundredth_arcsecond_precision() {
        const ARCSEC: f64 = std::f64::consts::PI / (180.0 * 3600.0);

        let mut worst: f64 = 0.0;
        // A spiral over the whole sphere, so poles and equator are both covered.
        for step in 0..2_000 {
            let z = 2.0 * (f64::from(step) + 0.5) / 2_000.0 - 1.0;
            let radius = (1.0 - z * z).max(0.0).sqrt();
            let phi = f64::from(step) * 2.399_963_2;
            let xyz = [radius * phi.cos(), radius * phi.sin(), z];

            let stored = Star::new(xyz, 10.0).xyz();
            worst = worst.max(realpix::angular_distance(xyz, stored));
        }

        assert!(
            worst < 0.01 * ARCSEC,
            "worst position error was {:.4}\", over the hundredth of an arcsecond claimed",
            worst / ARCSEC
        );
    }

    /// Colour has to survive being stored beside a narrower position.
    #[test]
    fn colour_round_trips_and_absence_stays_absent() {
        assert_eq!(
            Star::with_colour([1.0, 0.0, 0.0], 8.0, Some(1.25)).colour,
            1.25
        );
        assert!(Star::new([1.0, 0.0, 0.0], 8.0).colour.is_nan());
    }

    #[test]
    fn bin_axis_covers_the_code_range() {
        for bins in [MIN_BINS, 17, MAX_BINS] {
            assert_eq!(bin_axis(CODE_MIN, bins), 0);
            assert_eq!(bin_axis(CODE_MAX, bins), bins - 1);
        }
    }

    #[test]
    fn bin_axis_clamps_outside_the_range() {
        assert_eq!(bin_axis(CODE_MIN - 10.0, MAX_BINS), 0);
        assert_eq!(bin_axis(CODE_MAX + 10.0, MAX_BINS), MAX_BINS - 1);
        assert_eq!(bin_axis(f64::NAN, MAX_BINS), 0);
    }

    #[test]
    fn bin_keys_stay_inside_the_grid() {
        for bins in [MIN_BINS, 9, MAX_BINS] {
            for code in [[CODE_MIN as f32; 4], [CODE_MAX as f32; 4], [0.5; 4]] {
                assert!((bin_key(&code, bins) as usize) < bin_count(bins));
            }
            assert_eq!(bin_key(&[CODE_MIN as f32; 4], bins), 0);
            assert_eq!(
                bin_key(&[CODE_MAX as f32; 4], bins),
                bin_count(bins) as u32 - 1
            );
        }
    }

    /// A layer's grid must stay within its bounds and must not dwarf the layer
    /// it indexes -- the whole point of sizing it per layer.
    #[test]
    fn chosen_grids_stay_proportionate() {
        assert_eq!(choose_bins(0), MIN_BINS);
        assert_eq!(choose_bins(1), MIN_BINS);

        for n_quads in [929usize, 3_791, 60_851, 943_157, 15_000_000] {
            let bins = choose_bins(n_quads);
            assert!((MIN_BINS..=MAX_BINS).contains(&bins));
            // The directory must never cost more than the quads it indexes.
            let directory = bin_count(bins) * size_of::<u32>();
            let payload = n_quads * (size_of::<QuadCodeValues>() + size_of::<QuadStars>());
            assert!(
                directory <= payload.max(4096),
                "{n_quads} quads got a {directory} byte directory for {payload} bytes of quads"
            );
        }
    }

    #[test]
    fn denser_layers_get_finer_grids() {
        let mut previous = 0;
        for n_quads in [10usize, 1_000, 100_000, 10_000_000] {
            let bins = choose_bins(n_quads);
            assert!(bins >= previous, "grid got coarser as the layer grew");
            previous = bins;
        }
        assert_eq!(choose_bins(50_000_000), MAX_BINS);
    }
}
