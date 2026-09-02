use crate::quad::unresolved_plate::UnresolvedPlate;
use crate::quad::{RelativePlate, Transform};

/// Solves the relative position of the plates. This is useful for cases when you don't care about
/// the global position of the plates. Stacking could be such a case.
///
/// The result lines up with `plates`, one entry each, `None` where that frame
/// could not be matched to the reference. An out-of-range `reference`, or no
/// plates at all, matches nothing.
pub fn plate_solve_relative(
    plates: &[UnresolvedPlate],
    reference: Option<usize>,
) -> Vec<Option<RelativePlate>> {
    let reference = reference.unwrap_or(0);
    let Some(reference_plate) = plates.get(reference) else {
        return vec![None; plates.len()];
    };
    plates
        .iter()
        .enumerate()
        .map(|(index, plate)| {
            // The reference maps onto itself by definition; matching it
            // against itself would only rediscover the identity, slowly.
            if index == reference {
                return Some(RelativePlate {
                    average_fwhm: plate.average_fwhm,
                    image_width: plate.image_width,
                    image_height: plate.image_height,
                    transform: Transform::IDENTITY,
                });
            }
            reference_plate.plate_solve_relative(plate)
        })
        .collect::<Vec<Option<RelativePlate>>>()
}
