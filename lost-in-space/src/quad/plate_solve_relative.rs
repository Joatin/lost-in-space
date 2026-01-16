use crate::quad::RelativePlate;
use crate::quad::unresolved_plate::UnresolvedPlate;

/// Solves the relative position of the plates. This is useful for cases when you don't care about
/// the global position of the plates. Stacking could be such a case.
pub fn plate_solve_relative(
    plates: &[UnresolvedPlate],
    reference: Option<usize>,
) -> Vec<Option<RelativePlate>> {
    let reference = &plates[reference.unwrap_or(0)];
    plates
        .iter()
        .map(|plate| reference.plate_solve_relative(plate))
        .collect::<Vec<Option<RelativePlate>>>()
}
