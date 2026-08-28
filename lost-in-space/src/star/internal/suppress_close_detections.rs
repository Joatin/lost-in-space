use crate::star::internal::detection::Detection;

/// Collapses detections that are too close together, keeping the strongest.
///
/// One star can peak at several pixels -- more so when its core is flat from
/// saturation -- and each of those peaks arrives here as its own detection.
///
/// The obvious implementation compares every candidate against everything kept
/// so far, which is quadratic; on a frame yielding tens of thousands of raw
/// peaks that is hundreds of millions of comparisons. Since a detection can
/// only conflict with one lying within `min_sep`, the survivors are indexed by
/// a grid of that size and only the nine cells around a candidate are searched.
/// The result is identical -- the same candidates in the same order, with the
/// same tie-breaks -- because the grid only skips comparisons whose outcome is
/// already known.
pub fn suppress_close_detections(detections: &mut Vec<Detection>, min_sep: u32) {
    detections.sort_by(|a, b| b.snr.partial_cmp(&a.snr).unwrap());

    if min_sep == 0 || detections.is_empty() {
        return;
    }

    let cell = min_sep;
    let columns = (detections.iter().map(|d| d.x).max().unwrap_or(0) / cell + 1) as usize;
    let rows = (detections.iter().map(|d| d.y).max().unwrap_or(0) / cell + 1) as usize;

    // Each cell holds the indices, into `kept`, of the survivors inside it.
    let mut grid: Vec<Vec<u32>> = vec![Vec::new(); columns * rows];
    let mut kept: Vec<Detection> = Vec::new();
    let limit = min_sep * min_sep;

    'candidates: for candidate in detections.iter() {
        let column = (candidate.x / cell) as usize;
        let row = (candidate.y / cell) as usize;

        for neighbour_row in row.saturating_sub(1)..=(row + 1).min(rows - 1) {
            for neighbour_column in column.saturating_sub(1)..=(column + 1).min(columns - 1) {
                for index in &grid[neighbour_row * columns + neighbour_column] {
                    let other = &kept[*index as usize];
                    let dx = candidate.x.abs_diff(other.x);
                    let dy = candidate.y.abs_diff(other.y);
                    if dx * dx + dy * dy < limit {
                        continue 'candidates;
                    }
                }
            }
        }

        grid[row * columns + column].push(kept.len() as u32);
        kept.push(candidate.clone());
    }

    *detections = kept;
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng, rngs::StdRng};

    /// The quadratic version this replaced, kept as the definition of correct.
    fn naive(detections: &mut Vec<Detection>, min_sep: u32) {
        detections.sort_by(|a, b| b.snr.partial_cmp(&a.snr).unwrap());
        let mut kept: Vec<Detection> = Vec::new();
        'outer: for d in detections.iter() {
            for k in kept.iter() {
                let dx = d.x.abs_diff(k.x);
                let dy = d.y.abs_diff(k.y);
                if dx * dx + dy * dy < min_sep * min_sep {
                    continue 'outer;
                }
            }
            kept.push(d.clone());
        }
        *detections = kept;
    }

    fn scattered(count: usize, width: u32, height: u32, seed: u64) -> Vec<Detection> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| Detection {
                x: rng.random_range(0..width),
                y: rng.random_range(0..height),
                snr: rng.random_range(1.0..1000.0),
            })
            .collect()
    }

    /// The grid must not change the answer, only how fast it is reached.
    #[test]
    fn matches_the_quadratic_version() {
        for seed in 0..6u64 {
            for min_sep in [1u32, 3, 8, 25] {
                // Deliberately crowded, so suppression actually has work to do.
                let mut fast = scattered(3000, 400, 300, seed);
                let mut slow = fast.clone();

                suppress_close_detections(&mut fast, min_sep);
                naive(&mut slow, min_sep);

                assert_eq!(fast.len(), slow.len(), "seed {seed}, separation {min_sep}");
                for (a, b) in fast.iter().zip(&slow) {
                    assert_eq!((a.x, a.y), (b.x, b.y), "seed {seed}, separation {min_sep}");
                }
            }
        }
    }

    /// Nothing survives within the separation of a stronger detection.
    #[test]
    fn survivors_are_all_far_enough_apart() {
        let mut detections = scattered(2000, 200, 200, 7);
        suppress_close_detections(&mut detections, 10);

        for (index, a) in detections.iter().enumerate() {
            for b in &detections[index + 1..] {
                let dx = a.x.abs_diff(b.x);
                let dy = a.y.abs_diff(b.y);
                assert!(
                    dx * dx + dy * dy >= 100,
                    "({}, {}) and ({}, {})",
                    a.x,
                    a.y,
                    b.x,
                    b.y
                );
            }
        }
    }

    /// The strongest of a cluster is the one kept.
    #[test]
    fn keeps_the_strongest_of_a_cluster() {
        let mut detections = vec![
            Detection {
                x: 100,
                y: 100,
                snr: 5.0,
            },
            Detection {
                x: 101,
                y: 100,
                snr: 50.0,
            },
            Detection {
                x: 100,
                y: 101,
                snr: 20.0,
            },
        ];
        suppress_close_detections(&mut detections, 8);
        assert_eq!(detections.len(), 1);
        assert_eq!(detections[0].snr, 50.0);
    }

    #[test]
    fn handles_an_empty_list_and_no_separation() {
        let mut empty: Vec<Detection> = Vec::new();
        suppress_close_detections(&mut empty, 8);
        assert!(empty.is_empty());

        let mut all = scattered(50, 100, 100, 9);
        suppress_close_detections(&mut all, 0);
        assert_eq!(all.len(), 50, "zero separation should suppress nothing");
    }
}
