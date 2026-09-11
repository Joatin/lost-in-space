use thiserror::Error;

/// Anything that can go wrong reading a frame, building an index, or solving.
///
/// Solving is allowed to fail, and does so by returning
/// [`NoMatchingSkyMarks`](Error::NoMatchingSkyMarks) rather than by guessing.
/// A wrong answer that reports success is worse than no answer, so the solver
/// would rather say nothing.
#[derive(Debug, Error)]
pub enum Error {
    /// The FITS file's primary header unit holds no image.
    #[cfg(feature = "fits")]
    #[error("No image in FITS file")]
    NoImageInFitsFile,

    /// The FITS file has no binary table to read a star catalogue from.
    #[cfg(feature = "fits")]
    #[error("FITS file holds no catalogue table")]
    NoCatalogTable,

    /// The FITS reader could not make sense of the file.
    #[cfg(feature = "fits")]
    #[error("Fits io error: {0:?}")]
    FitsIoError(#[source] Box<dyn std::error::Error + Send + Sync>),

    /// An image could not be decoded, or could not be written.
    #[error("Image error: {0:?}")]
    ImageError(#[from] image::ImageError),

    /// A frame was drawn onto a canvas of a different shape.
    #[error("The aspect ratio of the image is invalid")]
    InvalidImageAspectRatio,

    /// No arrangement of stars in the frame matched the index.
    ///
    /// The ordinary outcome for a frame the index cannot serve: too few stars,
    /// a field outside every layer's range, or sky the catalogue does not
    /// reach. It is also what a deliberately cautious solver returns rather
    /// than accept a match it cannot verify.
    #[error("Failed to solve plate, could not find matching sky marks")]
    NoMatchingSkyMarks,

    /// The quad catalogue directory given does not exist.
    #[error("Path to quad catalog files does not exist")]
    QuadCatalogPathDoesNotExist,

    /// A file could not be read or written.
    #[error("Io error: {0}")]
    Io(#[from] std::io::Error),

    /// The file does not begin the way a FITS file must.
    #[error("File is not a FITS file")]
    NotAFitsFile,

    /// The file is not one of this crate's index files.
    #[error("File is not a lost-in-space index")]
    NotAnIndexFile,
    /// The search ran past [`SolveOptions::time_budget`] without finding a
    /// field.
    ///
    /// Distinct from [`Error::NoMatchingSkyMarks`] on purpose: that one says
    /// the search finished and the field is not in this index, which is an
    /// answer. This says the search was stopped and nothing is known either
    /// way, which is not — a caller may reasonably retry against another index,
    /// a shallower star list or a longer budget, and must be able to tell the
    /// two apart to decide.
    #[error("Gave up solving after {0:?} without finding a field")]
    SolveTimedOut(std::time::Duration),

    /// An index file is shorter than its own header says it should be.
    #[error("Index file is truncated")]
    IndexTruncated,

    /// The index was written by an incompatible version of this crate.
    #[error("Index format version {found} is not the supported version {expected}")]
    IndexVersionMismatch {
        /// The version stamped into the file.
        found: u32,
        /// The version this build reads.
        expected: u32,
    },

    /// An index file's contents do not match the checksum written into it.
    ///
    /// An index is large, derived, and kept for years, so it carries checksums
    /// and they are worth believing: a half-written file would otherwise turn
    /// up much later as a solve that quietly fails, or succeeds wrongly.
    #[error("Index checksum does not match its contents")]
    IndexChecksumMismatch,

    /// The index's HEALPix order is outside the range the library supports.
    #[error("Index HEALPix order is out of range")]
    InvalidIndexOrder,

    /// A quad layer belongs to a different star table than the one beside it.
    ///
    /// Layers refer to stars by position in the table, so a mismatched pair
    /// would silently resolve every quad to the wrong stars.
    #[error("Quad layer was built against a different star table")]
    IndexStarTableMismatch,

    /// A quad layer's code grid does not match the one this build looks up in.
    #[error("Quad layer uses {found} code bins, but this build expects {expected}")]
    IndexBinMismatch {
        /// The bin count stamped into the file.
        found: u32,
        /// The bin count this build expects.
        expected: u32,
    },

    /// There were no stars to build an index from.
    #[error("The catalogue is empty")]
    EmptyCatalogue,

    /// The catalogue has too few stars per cell to support any layer.
    #[error("The catalogue is too sparse to support any index layer")]
    CatalogueTooSparse,

    /// The index directory holds a star table but no quad layers to search.
    #[error("The index directory contains no quad layers")]
    IndexHasNoLayers,

    /// The index holds far more stars in this frame than solving it needs.
    ///
    /// Raised only when a scale hint says how much sky the frame covers. A
    /// too-deep index does not fail, it grinds -- every hypothesis is verified
    /// against every catalogue star in the field, and a blind solve tests
    /// thousands of hypotheses. The fix is a shallower index, so saying so
    /// beats a wait that looks like a hang.
    ///
    /// Raise or clear [`crate::solve::SolveOptions::max_stars_in_field`] to
    /// attempt it anyway.
    #[error(
        "this index puts about {stars_in_field} stars in a frame up to \
         {frame_degrees:.2} deg across, past the {limit} this solve allows; a \
         shallower index will be far faster"
    )]
    IndexTooDeepForField {
        /// Catalogue stars the index is estimated to place in the frame.
        stars_in_field: usize,
        /// The limit that was exceeded.
        limit: usize,
        /// Corner to corner, at the widest the scale hint allows, in degrees.
        ///
        /// The generous end of the hint, since that is the case the check has
        /// to hold for -- so this reads larger than the frame's nominal size.
        frame_degrees: f64,
    },

    /// The frame has too few detected stars to form the quads a solve needs.
    #[error("The image does not have enough detected stars to solve")]
    NotEnoughStarsToSolve,

    /// The stated width and height do not account for the pixels given.
    #[error("The image dimensions do not match its pixel data")]
    InvalidImageSize,
}
