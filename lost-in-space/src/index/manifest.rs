//! The published index series: what exists, and where to get it.
//!
//! Indexes are far too large to ship inside the crate -- the smallest is a
//! quarter of a gigabyte -- so they are published as release assets and fetched
//! on demand. This module is the catalogue of what is published, kept beside
//! the code that reads the files so the two cannot drift apart.

/// Where published indexes are fetched from.
///
/// Overridable so a fork, a mirror, or a local file server can be used instead:
/// set `LOST_IN_SPACE_INDEX_URL` to a base that the archive names below hang
/// off.
///
/// Tagged by index format rather than by crate version: the tag has to move
/// whenever the format does, or `index fetch` hands back an archive this build
/// refuses to open. It must also not move *before* the assets are uploaded --
/// pointing at a tag that does not exist yet is a 404 on the first command in
/// the README, which is how this was broken between v1 and v2.
pub const DEFAULT_BASE_URL: &str =
    "https://github.com/Joatin/lost-in-space/releases/download/indexes-v3";

/// The largest single file a release asset can hold.
///
/// A published archive larger than this is split across numbered parts, which
/// is the only reason [`PublishedIndex::parts`] exists. The limit belongs to
/// the host rather than to the format, so it is written here rather than
/// assumed anywhere in the reading code.
pub const MAX_ASSET_BYTES: u64 = 2 * 1024 * 1024 * 1024;

/// How large a part is cut when an archive has to be split.
///
/// Comfortably under [`MAX_ASSET_BYTES`] rather than right at it: an upload
/// that fails at 99% on the last byte of a two-gigabyte asset is a bad way to
/// find out the limit was inclusive.
pub const PART_BYTES: u64 = 1536 * 1024 * 1024;

/// One published index.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PublishedIndex {
    /// Directory name once installed, and the stem of the archive.
    pub name: &'static str,
    /// Faintest Gaia G magnitude included.
    pub magnitude: f32,
    /// Narrowest field this index solves reliably, in degrees.
    ///
    /// Measured, not derived. An index's layers reach narrower than this, but
    /// what actually binds is how many stars it puts in the frame: solving
    /// wants a couple of hundred, and below that it becomes unreliable well
    /// before the geometry runs out.
    pub narrowest_field: f64,
    /// Widest field this index is the right choice for, in degrees.
    ///
    /// Also a real limit rather than a formality. A deep index verifies every
    /// hypothesis against every catalogue star in the implied field, and at a
    /// wide field that is tens of thousands of them -- the deepest index takes
    /// minutes on a five degree frame that the shallowest solves in a second.
    pub widest_field: f64,
    /// Compressed download size, in bytes.
    pub download_bytes: u64,
    /// Size once unpacked, in bytes.
    pub installed_bytes: u64,
    /// How many assets the archive is split across.
    ///
    /// One for everything that fits a single asset, which is most of the
    /// series. The deepest index does not fit -- its star table alone is over
    /// the limit, and no compressor closes that gap, because three quarters of
    /// the table is mantissa bits of a position -- so it is cut into parts that
    /// are concatenated back on the way in. Splitting is what keeps the whole
    /// series fetchable rather than stopping it early at the host's file size.
    pub parts: u32,
}

impl PublishedIndex {
    /// File names of the published assets, in the order they concatenate.
    ///
    /// A single-part archive keeps the plain name, so the common case is one
    /// asset with no suffix to explain to anyone downloading it by hand.
    pub fn archive_parts(&self) -> Vec<String> {
        if self.parts <= 1 {
            return vec![format!("{}.tar.zst", self.name)];
        }
        (0..self.parts)
            .map(|part| format!("{}.tar.zst.part{part:02}", self.name))
            .collect()
    }

    /// Whether this index has layers covering a field of `degrees`.
    ///
    /// Necessary but not sufficient: an index must also put enough stars in the
    /// frame, which is the binding constraint at the narrow end. See
    /// `docs/indexes.md`.
    pub fn covers(&self, degrees: f64) -> bool {
        degrees >= self.narrowest_field && degrees <= self.widest_field
    }
}

/// Every published index, shallowest first.
///
/// Shallowest first is the order to prefer them in: an index built far past
/// what a camera detects describes stars it cannot see, so the right choice is
/// the *shallowest* one that covers the field, not the deepest available.
pub const PUBLISHED: &[PublishedIndex] = &[
    PublishedIndex {
        name: "index-g12",
        magnitude: 12.0,
        narrowest_field: 2.5,
        widest_field: 117.3,
        download_bytes: 162733313,
        installed_bytes: 227589416,
        parts: 1,
    },
    PublishedIndex {
        name: "index-g14",
        magnitude: 14.0,
        narrowest_field: 1.2,
        widest_field: 5.0,
        download_bytes: 758263525,
        installed_bytes: 1019569264,
        parts: 1,
    },
    PublishedIndex {
        name: "index-g16",
        magnitude: 16.0,
        narrowest_field: 0.6,
        widest_field: 2.5,
        download_bytes: 3235044985,
        installed_bytes: 4343938736,
        parts: 3,
    },
];

/// The index to prefer for a field of `degrees`, if one is published.
pub fn recommended(degrees: f64) -> Option<&'static PublishedIndex> {
    PUBLISHED.iter().find(|index| index.covers(degrees))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_single_part_archive_is_named_after_its_index() {
        let single = PublishedIndex {
            parts: 1,
            ..PUBLISHED[0]
        };
        assert_eq!(single.archive_parts(), ["index-g12.tar.zst"]);
    }

    /// Parts have to sort into the order they concatenate in, by name alone --
    /// that is what makes `cat index-g16.tar.zst.part* | zstd -d | tar x` a
    /// correct way to install one by hand.
    #[test]
    fn parts_are_named_in_the_order_they_join() {
        let split = PublishedIndex {
            name: "index-g16",
            parts: 3,
            ..PUBLISHED[2]
        };
        assert_eq!(
            split.archive_parts(),
            [
                "index-g16.tar.zst.part00",
                "index-g16.tar.zst.part01",
                "index-g16.tar.zst.part02",
            ]
        );

        let mut sorted = split.archive_parts();
        sorted.sort();
        assert_eq!(
            sorted,
            split.archive_parts(),
            "parts do not sort into order"
        );
    }

    /// The series must leave no gap: consecutive indexes have to overlap, or
    /// some field size is served by nothing.
    #[test]
    fn the_series_covers_a_continuous_range() {
        for pair in PUBLISHED.windows(2) {
            let (shallow, deep) = (pair[0], pair[1]);
            assert!(
                deep.narrowest_field < shallow.narrowest_field,
                "{} does not reach narrower than {}",
                deep.name,
                shallow.name
            );
            assert!(
                deep.widest_field >= shallow.narrowest_field,
                "gap between {} and {}",
                shallow.name,
                deep.name
            );
        }
    }

    /// The shallowest index that covers a field is the one to use: a deeper one
    /// is both slower on a wide field and made of stars a wide-field camera may
    /// not detect.
    #[test]
    fn recommends_the_shallowest_index_that_fits() {
        assert_eq!(recommended(40.0).unwrap().name, "index-g12");
        assert_eq!(recommended(5.0).unwrap().name, "index-g12");
        assert_eq!(recommended(1.5).unwrap().name, "index-g14");
        assert_eq!(recommended(0.8).unwrap().name, "index-g16");
        // Narrower than anything published solves reliably.
        assert!(recommended(0.2).is_none());
    }

    #[test]
    fn coverage_is_inclusive_at_the_edges() {
        let g12 = PUBLISHED[0];
        assert!(g12.covers(g12.narrowest_field));
        assert!(g12.covers(g12.widest_field));
        assert!(!g12.covers(g12.narrowest_field - 0.01));
    }

    /// Every index has to be cut into enough parts that each one fits an asset.
    ///
    /// This is the check that keeps the series publishable. It used to be a
    /// check that every index was *small enough*, which the deepest one failed
    /// -- so it was marked unpublished and left to be built by hand. Splitting
    /// turns a size the host will not take into a count of parts, and this test
    /// is what says the count is high enough.
    #[test]
    fn every_index_is_split_into_parts_a_release_asset_can_hold() {
        for index in PUBLISHED {
            let per_part = index.download_bytes.div_ceil(u64::from(index.parts).max(1));
            assert!(
                per_part <= MAX_ASSET_BYTES,
                "{} is {} bytes over {} part(s), {} each -- over the {} byte asset limit",
                index.name,
                index.download_bytes,
                index.parts,
                per_part,
                MAX_ASSET_BYTES
            );
        }
    }

    /// And not into more parts than it needs, which would just be litter.
    #[test]
    fn nothing_is_split_further_than_it_has_to_be() {
        for index in PUBLISHED {
            let needed = index.download_bytes.div_ceil(PART_BYTES).max(1);
            assert_eq!(
                u64::from(index.parts),
                needed,
                "{} is {} bytes, which wants {needed} part(s) of {PART_BYTES}, not {}",
                index.name,
                index.download_bytes,
                index.parts
            );
        }
    }

    #[test]
    fn the_series_grows_with_depth() {
        for pair in PUBLISHED.windows(2) {
            assert!(pair[0].magnitude < pair[1].magnitude);
            assert!(pair[0].download_bytes < pair[1].download_bytes);
            assert!(pair[0].installed_bytes < pair[1].installed_bytes);
        }
    }
}
