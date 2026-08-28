//! Solving small dense linear systems.

/// Solves `matrix * solution = rhs` by Gaussian elimination with partial
/// pivoting.
///
/// Intended for the small normal-equation systems that least-squares fits
/// produce -- a handful of parameters, not thousands. Returns `None` when the
/// system is singular, which for a fit means the samples did not constrain it:
/// too few of them, or all lying on a line.
pub(crate) fn solve_symmetric(matrix: &[Vec<f64>], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    if n == 0 || matrix.len() != n || matrix.iter().any(|row| row.len() != n) {
        return None;
    }

    let mut a: Vec<Vec<f64>> = matrix.to_vec();
    let mut b = rhs.to_vec();

    // A scale-aware singularity test: an absolute threshold would reject
    // well-conditioned systems that merely use small units, and accept
    // ill-conditioned ones that use large.
    let magnitude = a
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0f64, |worst, value| worst.max(value.abs()));
    if magnitude == 0.0 || !magnitude.is_finite() {
        return None;
    }
    let tolerance = magnitude * 1e-12;

    for column in 0..n {
        let mut pivot = column;
        for row in column + 1..n {
            if a[row][column].abs() > a[pivot][column].abs() {
                pivot = row;
            }
        }
        if a[pivot][column].abs() < tolerance {
            return None;
        }
        a.swap(column, pivot);
        b.swap(column, pivot);

        for row in column + 1..n {
            let factor = a[row][column] / a[column][column];
            for c in column..n {
                a[row][c] -= factor * a[column][c];
            }
            b[row] -= factor * b[column];
        }
    }

    let mut solution = vec![0.0; n];
    for row in (0..n).rev() {
        let mut value = b[row];
        for column in row + 1..n {
            value -= a[row][column] * solution[column];
        }
        solution[row] = value / a[row][row];
    }

    solution.iter().all(|v| v.is_finite()).then_some(solution)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_a_known_system() {
        // 2x + y = 5, x + 3y = 10  ->  x = 1, y = 3
        let matrix = vec![vec![2.0, 1.0], vec![1.0, 3.0]];
        let solution = solve_symmetric(&matrix, &[5.0, 10.0]).unwrap();
        assert!((solution[0] - 1.0).abs() < 1e-12);
        assert!((solution[1] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn needs_pivoting_and_still_solves() {
        // A zero leading pivot: only partial pivoting gets through this.
        let matrix = vec![vec![0.0, 2.0], vec![1.0, 1.0]];
        let solution = solve_symmetric(&matrix, &[4.0, 3.0]).unwrap();
        assert!((solution[0] - 1.0).abs() < 1e-12);
        assert!((solution[1] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn refuses_a_singular_system() {
        let matrix = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        assert!(solve_symmetric(&matrix, &[1.0, 2.0]).is_none());
    }

    /// Small units must not look singular.
    #[test]
    fn tolerates_small_but_well_conditioned_systems() {
        let matrix = vec![vec![1e-9, 0.0], vec![0.0, 2e-9]];
        let solution = solve_symmetric(&matrix, &[1e-9, 4e-9]).unwrap();
        assert!((solution[0] - 1.0).abs() < 1e-6);
        assert!((solution[1] - 2.0).abs() < 1e-6);
    }

    #[test]
    fn refuses_mismatched_shapes() {
        assert!(solve_symmetric(&[vec![1.0, 2.0]], &[1.0, 2.0]).is_none());
        assert!(solve_symmetric(&[], &[]).is_none());
    }
}
