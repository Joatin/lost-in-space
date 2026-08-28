use crate::primitives::Centroid;
use crate::quad::internal::select_stars;
use crate::quad::unresolved_plate::UnresolvedPlate;
use crate::star::DetectedStars;
use rayon::iter::IndexedParallelIterator;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};

const MAX_BASELINES_PER_STAR: usize = 2;
const MAX_QUADS_PER_STAR: usize = 2;

pub fn generate_quads_from_detected_stars(
    detected_stars: DetectedStars,
) -> crate::Result<UnresolvedPlate> {
    let selected_centroids = select_stars::<63>(&detected_stars);
    let min_baseline = detected_stars.image_width as f64 * 0.5;
    let max_baseline = detected_stars.image_width as f64 * 0.75;

    let baselines = select_baselines(&selected_centroids, min_baseline, max_baseline);
    let quads = quads_from_baselines(baselines, &selected_centroids, min_baseline, max_baseline)
        .collect::<Vec<_>>();

    Ok(UnresolvedPlate::new(
        detected_stars,
        selected_centroids,
        quads,
    ))
}

fn select_baselines(
    selected_centroids: &Vec<Centroid>,
    min_baseline: f64,
    max_baseline: f64,
) -> impl ParallelIterator<Item = ((usize, &Centroid), (usize, &Centroid))> {
    selected_centroids
        .par_iter()
        .enumerate()
        .flat_map_iter(move |(index_a, centroid_a)| {
            selected_centroids
                .iter()
                .enumerate()
                .map(move |(index_b, centroid_b)| ((index_a, centroid_a), (index_b, centroid_b)))
                .filter(move |((index_a, centroid_a), (index_b, centroid_b))| {
                    if index_b <= index_a {
                        return false;
                    }
                    let dx = centroid_b.position.x - centroid_a.position.x;
                    let dy = centroid_b.position.y - centroid_a.position.y;
                    let baseline = (dx * dx + dy * dy).sqrt();

                    baseline > min_baseline && baseline < max_baseline
                })
                .take(MAX_BASELINES_PER_STAR)
        })
}

fn quads_from_baselines<'a>(
    baselines: impl ParallelIterator<Item = ((usize, &'a Centroid), (usize, &'a Centroid))>,
    selected_centroids: &Vec<Centroid>,
    _min_baseline: f64,
    _max_baseline: f64,
) -> impl ParallelIterator<Item = (usize, usize, usize, usize)> {
    baselines.flat_map_iter(move |((index_a, centroid_a), (index_b, centroid_b))| {
        selected_centroids
            .iter()
            .enumerate()
            .map(move |(index_c, centroid_c)| {
                (
                    (index_a, centroid_a),
                    (index_b, centroid_b),
                    (index_c, centroid_c),
                )
            })
            .filter(|_| true)
            .flat_map(|((index_a, _), (index_b, _), (index_c, _))| {
                selected_centroids
                    .iter()
                    .enumerate()
                    .filter(|_| true)
                    .map(move |(index_d, _)| (index_a, index_b, index_c, index_d))
            })
            .take(MAX_QUADS_PER_STAR)
    })
}
