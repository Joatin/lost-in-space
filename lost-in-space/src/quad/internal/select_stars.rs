use crate::primitives::Centroid;
use crate::star::DetectedStars;
use rayon::iter::{IntoParallelIterator, ParallelIterator};

pub fn select_stars<const N: usize>(detected_stars: &DetectedStars) -> Vec<Centroid> {
    assert_eq!(N % 9, 0, "N must be divisible by 9");
    let stars_per_area = N / 9;
    let chunk_x = (detected_stars.image_width / 3) as f64;
    let chunk_y = (detected_stars.image_height / 3) as f64;

    (0..3)
        .into_par_iter()
        .flat_map_iter(|x| (0..3).map(move |y| (x, y)))
        .flat_map_iter(move |(x, y)| {
            detected_stars
                .centroids
                .iter()
                .filter(move |centroid| {
                    let start_x = (chunk_x * x as f64) as f64;
                    let start_y = (chunk_y * y as f64) as f64;
                    let end_x = (start_x + chunk_x) as f64;
                    let end_y = (start_y + chunk_y) as f64;

                    if centroid.position.x > start_x
                        && centroid.position.x < end_x
                        && centroid.position.y > start_y
                        && centroid.position.y < end_y
                    {
                        true
                    } else {
                        false
                    }
                })
                .cloned()
                .take(stars_per_area)
        })
        .collect::<Vec<_>>()
}
