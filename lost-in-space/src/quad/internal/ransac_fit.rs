use crate::quad::Transform;
use crate::quad::internal::centroid_match::CentroidMatch;
use rand::prelude::IndexedRandom;

pub fn ransac_fit<'a, 'b>(
    matches: &'b [CentroidMatch<'a>],
    iterations: usize,
    threshold: f64,
) -> Option<(Transform, Vec<&'b CentroidMatch<'a>>)> {
    if matches.len() < 3 {
        return None;
    }

    let mut rng = rand::rng();
    let mut best: Option<(Transform, Vec<&'b CentroidMatch<'a>>)> = None;

    for _ in 0..iterations {
        let sample: Vec<_> = matches.choose_multiple(&mut rng, 3).collect();
        if let Some(t) = Transform::fit_similarity_centroids(&sample) {
            let mut inliers = Vec::new();
            let t2 = threshold * threshold;

            for m in matches {
                let p = t.apply_centroid(&m.centroid_a);
                let dx = p.x - m.centroid_b.position.x;
                let dy = p.y - m.centroid_b.position.y;

                if dx * dx + dy * dy < t2 {
                    inliers.push(m);
                }
            }

            if best.as_ref().map_or(true, |(_, b)| inliers.len() > b.len()) {
                best = Some((t, inliers));
            }
        }
    }

    best
}
