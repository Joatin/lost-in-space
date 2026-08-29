//! The published index series: what exists, and where to get it.
//!
//! Indexes are far too large to ship inside the crate -- the smallest is a
//! quarter of a gigabyte -- so they are published as release assets and fetched
//! on demand. This module is the catalogue of what is published, kept beside
//! the code that reads the files so the two cannot drift apart.

/// Where release assets are fetched from.
///
/// Overridable so a fork, a mirror, or a local file server can be used instead:
/// set `LOST_IN_SPACE_INDEX_URL` to a base that the archive names below hang
/// off.
/// Where published indexes are fetched from.
///
/// Tagged by index format rather than by crate version: the tag has to move
/// whenever the format does, or `index fetch` hands back an archive this build
/// refuses to open.
pub const DEFAULT_BASE_URL: &str =
    "https://github.com/Joatin/lost-in-space/releases/download/indexes-v2";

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
    /// Whether this index is published for download.
    ///
    /// The deepest is not: release assets are capped at two gigabytes and it
    /// compresses to nearly four, so it has to be built locally. It is listed
    /// anyway, because knowing an index exists and how to get it is more useful
    /// than pretending the series stops early.
    pub published: bool,
}

impl PublishedIndex {
    /// File name of the published archive.
    pub fn archive(&self) -> String {
        format!("{}.tar.zst", self.name)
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
        download_bytes: 193 * 1024 * 1024,
        installed_bytes: 252 * 1024 * 1024,
        published: true,
    },
    PublishedIndex {
        name: "index-g14",
        magnitude: 14.0,
        narrowest_field: 1.2,
        widest_field: 5.0,
        download_bytes: 914 * 1024 * 1024,
        installed_bytes: 1126 * 1024 * 1024,
        published: true,
    },
    PublishedIndex {
        name: "index-g16",
        magnitude: 16.0,
        narrowest_field: 0.6,
        widest_field: 2.5,
        download_bytes: 3900 * 1024 * 1024,
        installed_bytes: 5017 * 1024 * 1024,
        published: false,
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
    fn archives_are_named_after_their_index() {
        assert_eq!(PUBLISHED[0].archive(), "index-g12.tar.zst");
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

    /// Every published index must be a smaller download than the next one is,
    /// so the series reads as a ladder rather than a jumble.
    /// Anything the manifest calls published has to fit what a release asset
    /// can hold.
    #[test]
    fn published_indexes_fit_a_release_asset() {
        const LIMIT: u64 = 2 * 1024 * 1024 * 1024;
        for index in PUBLISHED.iter().filter(|index| index.published) {
            assert!(
                index.download_bytes < LIMIT,
                "{} is {} bytes, over the two gigabyte asset limit",
                index.name,
                index.download_bytes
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
