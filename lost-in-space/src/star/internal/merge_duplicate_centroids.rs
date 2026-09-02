use crate::primitives::Centroid;

/// Collapses centroids that ended up on top of each other, keeping the
/// brightest.
///
/// Peaks closer than the suppression distance are merged before fitting, but a
/// large saturated star peaks well beyond that distance -- at both edges of a
/// flat core twenty pixels across -- and every one of those peaks is fitted,
/// and every fit converges on the same centre. What comes out is one star
/// listed several times, a pixel or two apart.
///
/// The blind solver merely wasted quads on those: a quad whose third star sits
/// on its first describes no shape the catalogue holds. A relative solve was
/// worse off, because both frames carry the same duplicates, and their
/// degenerate quads matched each other by shape at random -- two hundred false
/// hits before the true one, on a pair of frames a dither apart.
///
/// `centroids` must be brightest first, which is the order the survivor is
/// chosen in. Same grid as the peak suppression: a centroid can only conflict
/// with one within `radius`, so only the nine surrounding cells are searched.
pub fn merge_duplicate_centroids(centroids: &mut Vec<Centroid>, radius: f64) {
    if radius <= 0.0 || centroids.is_empty() {
        return;
    }

    let cell_of = |value: f64| (value.max(0.0) / radius) as usize;
    let columns = centroids
        .iter()
        .map(|c| cell_of(c.position.x))
        .max()
        .unwrap_or(0)
        + 1;
    let rows = centroids
        .iter()
        .map(|c| cell_of(c.position.y))
        .max()
        .unwrap_or(0)
        + 1;

    let mut grid: Vec<Vec<u32>> = vec![Vec::new(); columns * rows];
    let mut kept: Vec<Centroid> = Vec::with_capacity(centroids.len());
    let limit = radius * radius;

    'candidates: for candidate in centroids.iter() {
        let column = cell_of(candidate.position.x);
        let row = cell_of(candidate.position.y);

        for neighbour_row in row.saturating_sub(1)..=(row + 1).min(rows - 1) {
            for neighbour_column in column.saturating_sub(1)..=(column + 1).min(columns - 1) {
                for index in &grid[neighbour_row * columns + neighbour_column] {
                    let other = &kept[*index as usize];
                    let dx = candidate.position.x - other.position.x;
                    let dy = candidate.position.y - other.position.y;
                    if dx * dx + dy * dy < limit {
                        continue 'candidates;
                    }
                }
            }
        }

        grid[row * columns + column].push(kept.len() as u32);
        kept.push(candidate.clone());
    }

    *centroids = kept;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::PixelPosition;

    fn star(x: f64, y: f64, flux: f64) -> Centroid {
        Centroid {
            position: PixelPosition { x, y },
            flux,
            fwhm: 3.0,
            elongation: 1.0,
            position_angle: 0.0,
            saturated: false,
            position_uncertainty: 0.1,
        }
    }

    #[test]
    fn keeps_the_brightest_of_a_cluster_and_everything_apart() {
        let mut centroids = vec![
            star(100.0, 100.0, 50.0),
            star(101.5, 99.2, 40.0),
            star(98.9, 101.0, 30.0),
            star(100.0, 106.0, 20.0),
            star(300.0, 300.0, 10.0),
        ];
        merge_duplicate_centroids(&mut centroids, 4.0);

        let positions: Vec<(f64, f64)> = centroids
            .iter()
            .map(|c| (c.position.x, c.position.y))
            .collect();
        assert_eq!(
            positions,
            vec![(100.0, 100.0), (100.0, 106.0), (300.0, 300.0)]
        );
    }

    #[test]
    fn a_zero_radius_changes_nothing() {
        let mut centroids = vec![star(1.0, 1.0, 2.0), star(1.1, 1.1, 1.0)];
        merge_duplicate_centroids(&mut centroids, 0.0);
        assert_eq!(centroids.len(), 2);
    }
}
