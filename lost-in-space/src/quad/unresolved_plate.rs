use crate::primitives::Centroid;
use crate::quad::internal::{QuadSignature, match_stars_nn, ransac_fit, refine_transform};
use crate::quad::quad_index::QuadIndex;
use crate::quad::relative_plate::RelativePlate;
use crate::star::DetectedStars;
use image::{Rgb, RgbImage};
use imageproc::drawing::{draw_filled_circle_mut, draw_line_segment_mut};
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use rand::Rng;
use std::num::NonZero;
use std::path::Path;

/// A plate that has not been solved yet.
#[derive(Debug, Clone)]
pub struct UnresolvedPlate {
    pub centroids: Vec<Centroid>,
    pub selected_centroids: Vec<Centroid>,
    pub quads: Vec<QuadIndex>,
    pub quad_tree: ImmutableKdTree<f64, 4>,
    pub average_fwhm: f64,
    pub image_width: u32,
    pub image_height: u32,
}

impl UnresolvedPlate {
    pub fn new(
        detected_stars: DetectedStars,
        selected_centroids: Vec<Centroid>,
        quads: Vec<(usize, usize, usize, usize)>,
    ) -> Self {
        let quads: Vec<QuadIndex> = quads
            .into_iter()
            .map(|quad| QuadIndex {
                centroid_1: quad.0,
                centroid_2: quad.1,
                centroid_3: quad.2,
                centroid_4: quad.3,
            })
            .collect();

        let signatures: Vec<[f64; 4]> = quads
            .iter()
            .map(|quad| {
                From::from(QuadSignature::from(
                    &selected_centroids[quad.centroid_1],
                    &selected_centroids[quad.centroid_2],
                    &selected_centroids[quad.centroid_3],
                    &selected_centroids[quad.centroid_4],
                ))
            })
            .collect();

        let quad_tree = ImmutableKdTree::new_from_slice(&signatures);
        Self {
            centroids: detected_stars.centroids,
            selected_centroids,
            quads,
            quad_tree,
            average_fwhm: detected_stars.average_fwhm,
            image_width: detected_stars.image_width,
            image_height: detected_stars.image_height,
        }
    }

    pub fn nearest_signature(
        &self,
        quad_signature: &QuadSignature,
    ) -> Option<(Centroid, Centroid, Centroid, Centroid)> {
        let mut list = self.quad_tree.nearest_n_within::<SquaredEuclidean>(
            &quad_signature.into(),
            0.00005,
            NonZero::new(1).unwrap(),
            true,
        );

        list.pop().map(|index| {
            let quad = &self.quads[index.item as usize];
            (
                self.selected_centroids[quad.centroid_1].clone(),
                self.selected_centroids[quad.centroid_2].clone(),
                self.selected_centroids[quad.centroid_3].clone(),
                self.selected_centroids[quad.centroid_4].clone(),
            )
        })
    }

    pub fn plate_solve_relative(&self, plate: &UnresolvedPlate) -> Option<RelativePlate> {
        let matches = match_stars_nn(&self.centroids, &plate.centroids, 150.0, 500);
        let Some((_transform, inliers)) = ransac_fit(&matches, 100, 2.0) else {
            return None;
        };

        let min_inliers = (matches.len() as f64 * 0.5) as usize;
        if inliers.len() < min_inliers {
            return None;
        }

        let transform = refine_transform(&inliers);

        transform.map(|transform| RelativePlate {
            average_fwhm: plate.average_fwhm,
            image_width: plate.image_width,
            image_height: plate.image_height,
            transform,
        })
    }

    pub fn save_quad_plotted_image(
        &self,
        path: &Path,
        background_image: Option<RgbImage>,
    ) -> crate::Result<()> {
        let mut image =
            background_image.unwrap_or_else(|| RgbImage::new(self.image_width, self.image_height));
        let aspect_ratio = self.image_width as f64 / self.image_height as f64;
        let image_aspect_ratio = image.width() as f64 / image.height() as f64;
        if aspect_ratio != image_aspect_ratio {
            return Err(crate::Error::InvalidImageAspectRatio);
        }

        let scale = image.width() as f64 / self.image_width as f64;

        let mut rng = rand::rng();
        for quad in &self.quads {
            let color = Rgb([rng.random(), rng.random(), rng.random()]);
            let centroid_1 = &self.selected_centroids[quad.centroid_1];
            let centroid_2 = &self.selected_centroids[quad.centroid_2];
            let centroid_3 = &self.selected_centroids[quad.centroid_3];
            let centroid_4 = &self.selected_centroids[quad.centroid_4];

            draw_line_segment_mut(
                &mut image,
                (
                    (centroid_1.position.x * scale) as f32,
                    (centroid_1.position.y * scale) as f32,
                ),
                (
                    (centroid_2.position.x * scale) as f32,
                    (centroid_2.position.y * scale) as f32,
                ),
                color,
            );

            draw_line_segment_mut(
                &mut image,
                (
                    (centroid_1.position.x * scale) as f32,
                    (centroid_1.position.y * scale) as f32,
                ),
                (
                    (centroid_3.position.x * scale) as f32,
                    (centroid_3.position.y * scale) as f32,
                ),
                color,
            );
            draw_line_segment_mut(
                &mut image,
                (
                    (centroid_1.position.x * scale) as f32,
                    (centroid_1.position.y * scale) as f32,
                ),
                (
                    (centroid_4.position.x * scale) as f32,
                    (centroid_4.position.y * scale) as f32,
                ),
                color,
            );

            draw_line_segment_mut(
                &mut image,
                (
                    (centroid_2.position.x * scale) as f32,
                    (centroid_2.position.y * scale) as f32,
                ),
                (
                    (centroid_3.position.x * scale) as f32,
                    (centroid_3.position.y * scale) as f32,
                ),
                color,
            );
            draw_line_segment_mut(
                &mut image,
                (
                    (centroid_2.position.x * scale) as f32,
                    (centroid_2.position.y * scale) as f32,
                ),
                (
                    (centroid_4.position.x * scale) as f32,
                    (centroid_4.position.y * scale) as f32,
                ),
                color,
            );

            draw_filled_circle_mut(
                &mut image,
                (
                    (centroid_1.position.x * scale) as i32,
                    (centroid_1.position.y * scale) as i32,
                ),
                8,
                color,
            );
            draw_filled_circle_mut(
                &mut image,
                (
                    (centroid_2.position.x * scale) as i32,
                    (centroid_2.position.y * scale) as i32,
                ),
                8,
                color,
            );
            draw_filled_circle_mut(
                &mut image,
                (
                    (centroid_3.position.x * scale) as i32,
                    (centroid_3.position.y * scale) as i32,
                ),
                8,
                color,
            );
            draw_filled_circle_mut(
                &mut image,
                (
                    (centroid_4.position.x * scale) as i32,
                    (centroid_4.position.y * scale) as i32,
                ),
                8,
                color,
            );
        }

        image.save(path)?;

        Ok(())
    }
}
