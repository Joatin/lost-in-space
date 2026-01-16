use crate::primitives::Centroid;
use crate::quad::internal::centroid_match::CentroidMatch;

pub fn match_stars_nn<'a>(
    a: &'a [Centroid],
    b: &'a [Centroid],
    max_radius: f64,
    max_pairs: usize,
) -> Vec<CentroidMatch<'a>> {
    let r2 = max_radius * max_radius;
    let mut matches = Vec::new();

    for sa in a.iter().take(max_pairs) {
        let mut best = None;
        let mut best_d2 = r2;

        for sb in b.iter() {
            let dx = sa.position.x - sb.position.x;
            let dy = sa.position.y - sb.position.y;
            let d2 = dx * dx + dy * dy;

            if d2 < best_d2 {
                best = Some(sb);
                best_d2 = d2;
            }
        }

        if let Some(sb) = best {
            matches.push(CentroidMatch {
                centroid_a: sa,
                centroid_b: sb,
            });
        }
    }

    matches
}
