use crate::quad::RelativePlate;
use crate::quad::unresolved_plate::UnresolvedPlate;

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
    let Some(reference) = plates.get(reference.unwrap_or(0)) else {
        return vec![None; plates.len()];
    };
    plates
        .iter()
        .map(|plate| reference.plate_solve_relative(plate))
        .collect::<Vec<Option<RelativePlate>>>()
}
