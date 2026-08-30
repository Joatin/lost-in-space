use crate::primitives::{Centroid, PixelPosition};
use crate::quad::internal::{CentroidMatch, refine_transform};
use crate::quad::relative_plate::RelativePlate;
use crate::quad::transform::Transform;
use crate::solve::ImageQuad;
use crate::star::DetectedStars;
use image::{Rgb, RgbImage};
use imageproc::drawing::{draw_filled_circle_mut, draw_line_segment_mut};
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use rand::Rng;
use std::path::Path;

/// A plate that has not been solved yet.
#[derive(Debug, Clone)]
pub struct UnresolvedPlate {
    /// Every star measured in the frame.
    pub centroids: Vec<Centroid>,
    /// The quads found in this frame, each with its rotation-invariant code.
    pub quads: Vec<ImageQuad>,
    /// The quads' codes, indexed so another frame's can be looked up by shape.
    ///
    /// Private: this is a `kiddo` structure and nothing outside this module
    /// reads it, so exposing it would tie the crate's public API to that
    /// dependency's version for no benefit at all.
    quad_tree: ImmutableKdTree<f64, 4>,
    /// Mean star size in the frame, in pixels.
    pub average_fwhm: f64,
    /// Width of the frame, in pixels.
    pub image_width: u32,
    /// Height of the frame, in pixels.
    pub image_height: u32,
}

/// Wraps a bare position as a centroid, for the transform fit.
fn point_as_centroid(point: [f64; 2]) -> Centroid {
    Centroid {
        position: PixelPosition::from(point),
        flux: 0.0,
        fwhm: 0.0,
        elongation: 1.0,
        position_angle: 0.0,
        saturated: false,
        position_uncertainty: 1.0,
    }
}

impl UnresolvedPlate {
    /// Describes a frame by the shapes its stars make, ready to match.
    ///
    /// Normally reached through
    /// [`generate_quads_from_detected_stars`](crate::quad::generate_quads_from_detected_stars),
    /// which chooses the quads.
    pub fn new(detected_stars: DetectedStars, quads: Vec<ImageQuad>) -> Self {
        let mut codes: Vec<[f64; 4]> = quads
            .iter()
            .map(|quad| quad.code.values.map(f64::from))
            .collect();

        // `ImmutableKdTree` cannot be built from nothing, and a frame with too
        // few stars to form a quad is a real case. One unreachable point keeps
        // the tree valid without ever matching.
        let quads = if codes.is_empty() {
            codes.push([f64::MAX; 4]);
            Vec::new()
        } else {
            quads
        };

        Self {
            centroids: detected_stars.centroids,
            quads,
            quad_tree: ImmutableKdTree::new_from_slice(&codes),
            average_fwhm: detected_stars.average_fwhm,
            image_width: detected_stars.image_width,
            image_height: detected_stars.image_height,
        }
    }

    /// Solves `plate` against this one, returning how to map this frame onto it.
    ///
    /// Matching is by quad shape rather than by position, so the two frames need
    /// share nothing but the sky they look at: a dither, a meridian flip, a
    /// different night, a different focal length. A shape match proposes four
    /// star pairs, those give a transform, and the transform is accepted only
    /// if it puts a large share of *all* the stars on top of each other.
    ///
    /// Both frames are assumed to have the same handedness, which two exposures
    /// through one optical train do. A mirrored pair cannot be expressed by the
    /// similarity transform this returns at all.
    pub fn plate_solve_relative(&self, plate: &UnresolvedPlate) -> Option<RelativePlate> {
        const CODE_TOLERANCE: f64 = 0.01;
        /// How near a mapped star must land to count as the same star.
        const MATCH_RADIUS: f64 = 6.0;
        /// Fewest agreeing stars worth considering at all.
        const MIN_INLIERS: usize = 20;
        /// How many times the chance expectation the agreement must reach.
        const MIN_SIGNIFICANCE: f64 = 8.0;
        /// Agreeing stars must sit this much closer than the match radius.
        ///
        /// Counting agreements is not enough on its own. Two frames of quite
        /// different sky, dense with stars, put hundreds of them within six
        /// pixels of each other under some transform or other -- but scattered
        /// across that whole radius, where a real match lands them in a knot.
        const MAX_SPREAD: f64 = 0.25;

        let targets: Vec<[f64; 2]> = plate
            .centroids
            .iter()
            .map(|centroid| [centroid.position.x, centroid.position.y])
            .collect();
        if targets.len() < MIN_INLIERS || self.centroids.len() < MIN_INLIERS {
            return None;
        }
        let target_tree = ImmutableKdTree::new_from_slice(&targets);

        // What agreement a transform onto an unrelated frame would produce:
        // the target's stars cover this share of the frame, and a wrong
        // transform scatters ours over it uniformly.
        let area = f64::from(plate.image_width) * f64::from(plate.image_height);
        let covered = targets.len() as f64 * std::f64::consts::PI * MATCH_RADIUS * MATCH_RADIUS
            / area.max(1.0);
        let by_chance = (self.centroids.len() as f64 * covered.min(1.0)).max(1.0);

        for theirs in &plate.quads {
            for probe in theirs.code.probes(2.0 * CODE_TOLERANCE) {
                let point = probe.values.map(f64::from);
                for hit in self
                    .quad_tree
                    .within::<SquaredEuclidean>(&point, CODE_TOLERANCE * CODE_TOLERANCE)
                {
                    let Some(mine) = self.quads.get(hit.item as usize) else {
                        continue;
                    };

                    // `probe.order` says which of the queried quad's stars ended
                    // up playing each role, which is what pairs them up.
                    let pairs: Vec<(Centroid, Centroid)> = (0..4)
                        .map(|slot| {
                            (
                                point_as_centroid(mine.pixels[slot]),
                                point_as_centroid(theirs.pixels[probe.order[slot] as usize]),
                            )
                        })
                        .collect();
                    let matches: Vec<CentroidMatch> = pairs
                        .iter()
                        .map(|(a, b)| CentroidMatch {
                            centroid_a: a,
                            centroid_b: b,
                        })
                        .collect();

                    let Some(candidate) = refine_transform(&matches.iter().collect::<Vec<_>>())
                    else {
                        continue;
                    };

                    let (agreeing, spread) = self.agreement(&candidate, &target_tree, MATCH_RADIUS);

                    if agreeing < MIN_INLIERS
                        || (agreeing as f64) < MIN_SIGNIFICANCE * by_chance
                        || spread > MATCH_RADIUS * MAX_SPREAD
                    {
                        continue;
                    }

                    // Refit on everything that agreed, so the answer rests on
                    // all of them rather than the four that proposed it.
                    let transform = self.refit(&candidate, plate, &target_tree, MATCH_RADIUS)?;

                    return Some(RelativePlate {
                        average_fwhm: plate.average_fwhm,
                        image_width: plate.image_width,
                        image_height: plate.image_height,
                        transform,
                    });
                }
            }
        }

        None
    }

    /// How many of this frame's stars a transform puts onto one of `targets`,
    /// and how tightly.
    ///
    /// Abandons a hopeless transform early. Most candidates are wrong, and
    /// walking every star of every one of them is where a relative solve would
    /// otherwise spend its time.
    fn agreement(
        &self,
        transform: &Transform,
        targets: &ImmutableKdTree<f64, 2>,
        radius: f64,
    ) -> (usize, f64) {
        const CHECKPOINT: usize = 512;

        let limit = radius * radius;
        let mut agreeing = 0usize;
        let mut squared = 0.0;

        for (examined, centroid) in self.centroids.iter().enumerate() {
            let mapped = transform.apply_centroid(centroid);
            let nearest = targets.nearest_one::<SquaredEuclidean>(&[mapped.x, mapped.y]);
            if nearest.distance <= limit {
                agreeing += 1;
                squared += nearest.distance;
            }

            // A right transform agrees with a large share of the frame from the
            // very first stars; a wrong one never will.
            if examined > 0 && examined % CHECKPOINT == 0 && agreeing * 20 < examined {
                break;
            }
        }

        let spread = if agreeing > 0 {
            (squared / agreeing as f64).sqrt()
        } else {
            f64::INFINITY
        };
        (agreeing, spread)
    }

    /// Refits a transform on every star pair that agrees with it.
    fn refit(
        &self,
        rough: &Transform,
        plate: &UnresolvedPlate,
        targets: &ImmutableKdTree<f64, 2>,
        radius: f64,
    ) -> Option<Transform> {
        let limit = radius * radius;
        let pairs: Vec<CentroidMatch> = self
            .centroids
            .iter()
            .filter_map(|centroid| {
                let mapped = rough.apply_centroid(centroid);
                let nearest = targets.nearest_one::<SquaredEuclidean>(&[mapped.x, mapped.y]);
                (nearest.distance <= limit).then(|| CentroidMatch {
                    centroid_a: centroid,
                    centroid_b: &plate.centroids[nearest.item as usize],
                })
            })
            .collect();

        refine_transform(&pairs.iter().collect::<Vec<_>>())
    }

    /// Draws the frame's quads over an image and writes it out, for seeing
    /// what the matcher had to work with.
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
            let at = |point: [f64; 2]| ((point[0] * scale) as f32, (point[1] * scale) as f32);

            // A, B is the quad's baseline; C and D hang off A.
            for other in [quad.pixels[1], quad.pixels[2], quad.pixels[3]] {
                draw_line_segment_mut(&mut image, at(quad.pixels[0]), at(other), color);
            }
            for point in quad.pixels {
                let (x, y) = at(point);
                draw_filled_circle_mut(&mut image, (x as i32, y as i32), 3, color);
            }
        }

        image.save(path)?;

        Ok(())
    }
}
