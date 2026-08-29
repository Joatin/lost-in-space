use thiserror::Error;

/// Errors that can occur during plate solving.
#[derive(Debug, Error)]
pub enum Error {
    #[cfg(feature = "fits")]
    #[error("No image in FITS file")]
    NoImageInFitsFile,

    #[cfg(feature = "fits")]
    #[error("FITS file holds no catalogue table")]
    NoCatalogTable,

    #[cfg(feature = "fits")]
    #[error("Fits io error: {0:?}")]
    FitsIoError(#[source] Box<dyn std::error::Error + Send + Sync>),

    #[error("Image error: {0:?}")]
    ImageError(#[from] image::ImageError),

    #[error("The aspect ratio of the image is invalid")]
    InvalidImageAspectRatio,

    #[error("Failed to solve plate, could not find matching sky marks")]
    NoMatchingSkyMarks,

    #[error("Path to quad catalog files does not exist")]
    QuadCatalogPathDoesNotExist,

    #[error("Io error: {0}")]
    Io(#[from] std::io::Error),

    #[error("File is not a FITS file")]
    NotAFitsFile,

    #[error("File is not a lost-in-space index")]
    NotAnIndexFile,

    #[error("Index file is truncated")]
    IndexTruncated,

    #[error("Index format version {found} is not the supported version {expected}")]
    IndexVersionMismatch { found: u32, expected: u32 },

    #[error("Index checksum does not match its contents")]
    IndexChecksumMismatch,

    #[error("Index HEALPix order is out of range")]
    InvalidIndexOrder,

    #[error("Quad layer was built against a different star table")]
    IndexStarTableMismatch,

    #[error("Quad layer uses {found} code bins, but this build expects {expected}")]
    IndexBinMismatch { found: u32, expected: u32 },

    #[error("The catalogue is empty")]
    EmptyCatalogue,

    #[error("The catalogue is too sparse to support any index layer")]
    CatalogueTooSparse,

    #[error("The index directory contains no quad layers")]
    IndexHasNoLayers,

    #[error("The image does not have enough detected stars to solve")]
    NotEnoughStarsToSolve,

    #[error("The image dimensions do not match its pixel data")]
    InvalidImageSize,
}
