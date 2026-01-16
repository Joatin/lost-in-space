use thiserror::Error;

/// Errors that can occur during plate solving.
#[derive(Debug, Error)]
pub enum Error {
    #[cfg(feature = "fits")]
    #[error("No image in FITS file")]
    NoImageInFitsFile,

    #[cfg(feature = "fits")]
    #[error("Fits io error: {0:?}")]
    FitsIoError(#[source] Box<dyn std::error::Error + Send + Sync>),

    #[error("Image error: {0:?}")]
    ImageError(#[from] image::ImageError),

    #[error("The aspect ratio of the image is invalid")]
    InvalidImageAspectRatio,

    #[error("Failed to solve plate, could not find matching sky marks")]
    NoMatchingSkyMarks,
}
