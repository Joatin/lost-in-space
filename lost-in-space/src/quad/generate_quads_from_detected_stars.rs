use crate::quad::unresolved_plate::UnresolvedPlate;
use crate::solve::{ImageQuadOptions, build_image_quads};
use crate::star::DetectedStars;

/// Describes an image by the shapes its stars make, ready to match against
/// another frame.
///
/// Uses the same quad builder the blind solver uses. The two problems are the
/// same one: propose four stars, describe their shape in a way that survives
/// rotation and scale, and look for the same shape elsewhere. Sharing the
/// builder also means a frame's quads are chosen consistently -- by local
/// brightness within a cell of a scale ladder, rather than by position in a
/// grid fixed to the image, which picks different stars once the frame turns.
pub fn generate_quads_from_detected_stars(
    detected_stars: DetectedStars,
) -> crate::Result<UnresolvedPlate> {
    // Both frames here show the same stars, so their quad sets overlap heavily
    // and far fewer are needed than when matching against a whole-sky index.
    let options = ImageQuadOptions {
        max_quads: 40_000,
        max_quads_per_cell: 2_000,
        ..Default::default()
    };

    let quads = build_image_quads(
        &detected_stars.centroids,
        detected_stars.image_width,
        detected_stars.image_height,
        &options,
    );

    Ok(UnresolvedPlate::new(detected_stars, quads))
}
