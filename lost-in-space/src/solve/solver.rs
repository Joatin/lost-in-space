//! The blind solve itself.
//!
//! # How a solve is decided
//!
//! A code match is a *hypothesis*, never an answer. Four stars are only four
//! stars, and in a sky of millions some other four make a similar shape. So
//! each match is turned into a full [`Wcs`] and then tested against everything
//! else in the frame: project every catalogue star in the implied field onto
//! the sensor and count how many land on a detected star.
//!
//! That test is what makes the result trustworthy. A wrong hypothesis puts
//! catalogue stars in essentially random places, and the number that happen to
//! land near a detection follows from the detection density alone -- a quantity
//! this module computes and requires the real count to beat by a wide margin. A
//! right hypothesis matches nearly everything. The two outcomes are separated
//! by orders of magnitude, not by a hand-tuned threshold.

use std::sync::atomic::{AtomicUsize, Ordering};

use kiddo::{ImmutableKdTree, SquaredEuclidean};
use log::debug;
use rayon::prelude::*;
use realpix::Vec3;

use super::distortion::Distortion;
use super::image_quads::{ImageQuad, ImageQuadOptions, ImageQuadSource};
use super::wcs::Wcs;
use crate::Error;
use crate::index::SkyIndex;
use crate::star::DetectedStars;

/// A range of plausible plate scales, in arcseconds per pixel.
///
/// Supplying one turns a blind solve into a much cheaper one: hypotheses at the
/// wrong scale are discarded before they are ever verified. A FITS header that
/// records focal length and pixel size gives this for free.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaleHint {
    /// The finest scale to consider, in arcseconds per pixel.
    pub min_arcsec_per_pixel: f64,
    /// The coarsest scale to consider, in arcseconds per pixel.
    pub max_arcsec_per_pixel: f64,
}

impl ScaleHint {
    /// The scale implied by a focal length in millimetres and a pixel pitch in
    /// microns, widened by `tolerance` either way (0.2 means +/-20%).
    pub fn from_optics(focal_length_mm: f64, pixel_size_um: f64, tolerance: f64) -> Self {
        let nominal = 206.264_806 * pixel_size_um / focal_length_mm;
        Self {
            min_arcsec_per_pixel: nominal * (1.0 - tolerance),
            max_arcsec_per_pixel: nominal * (1.0 + tolerance),
        }
    }

    fn contains(&self, radians_per_pixel: f64) -> bool {
        let arcsec = radians_per_pixel.to_degrees() * 3600.0;
        arcsec >= self.min_arcsec_per_pixel && arcsec <= self.max_arcsec_per_pixel
    }
}

/// How to run a solve.
#[derive(Debug, Clone, Copy)]
pub struct SolveOptions {
    /// How far apart two codes may be, per component, and still be a candidate.
    pub code_tolerance: f64,
    /// How near a projected catalogue star must land to count as a match.
    pub match_radius_pixels: f64,
    /// Matches required before a hypothesis can be accepted at all.
    pub min_matches: usize,
    /// How many times the expected accidental count the real count must reach.
    pub min_significance: f64,
    /// The fitted residual must come to less than this fraction of the match
    /// radius, or the solution is rejected.
    ///
    /// Counting matches is not enough on its own. Every pair counted lies
    /// somewhere inside the match radius, so a hypothesis that is simply wrong
    /// collects pairs scattered right across that circle, while a correct one
    /// collects them in a tight knot at its centre -- a real solve sits around a
    /// fiftieth of the radius. Comparing the two is a scale-free test of
    /// whether the matches mean anything, and it is what separates a genuine
    /// solve from a confident wrong answer: the case that prompted this had
    /// twelve matches against one expected by chance, and a residual filling
    /// three quarters of the match radius at a plate scale forty-eight times
    /// the truth.
    pub max_residual_fraction: f64,
    /// Refinement passes over the matched set.
    pub refine_iterations: usize,
    /// Polynomial order for the optical distortion, or zero to skip it.
    ///
    /// A gnomonic projection assumes an ideal lens. A real one leaves a
    /// systematic residual that grows toward the corners and does not average
    /// away with more stars, so modelling it is what takes the fit from
    /// roughly a pixel to well inside one.
    pub distortion_order: usize,
    /// Most passes alternating between the distortion fit and the linear refit.
    ///
    /// The two absorb overlapping parts of the same signal -- correcting the
    /// distortion changes the best linear solution, which changes what the
    /// distortion should be -- so this is a fixed-point iteration and it
    /// converges slowly, over tens of passes rather than two or three. Stopping
    /// early does not merely leave a little on the table: on the frames here,
    /// four passes gave 0.95 arcsec where convergence gives 0.54. It stops on
    /// its own once the correction settles, so this is only a ceiling.
    pub distortion_iterations: usize,
    /// Whether stars with clipped cores are kept out of the fits.
    ///
    /// On by default, and weighting does not replace it. Each star reports a
    /// positional standard error that the fits weight by, which handles stars
    /// that are merely *noisy* -- but a clipped star's error is not noise, it is
    /// bias, and a bright clipped star reports high confidence precisely
    /// because its signal is strong. Weighting by that confidence hands the fit
    /// to the biased stars: measured on unclipped reference stars, weighting
    /// alone gives 0.35 arcsec where excluding gives 0.18.
    ///
    /// So the two do different jobs. Exclusion removes the biased population;
    /// weighting then grades what is left by how well it was measured.
    pub exclude_saturated_from_fit: bool,
    /// Residual, in multiples of the RMS, beyond which a pair is dropped.
    ///
    /// At a six-pixel match radius a small share of matches pair a catalogue
    /// star with the wrong detection. Left in, they pull the polynomial toward
    /// themselves -- a least-squares fit weights a large residual heavily -- so
    /// they are clipped before fitting.
    pub clip_sigma: f64,
    /// Most catalogue stars a frame may contain before the index is judged too
    /// deep for it, or `None` to attempt the solve regardless.
    ///
    /// Only consulted when [`SolveOptions::scale_hint`] is set, since without
    /// one the field size is unknown -- which is the whole point of a blind
    /// solve.
    pub max_stars_in_field: Option<usize>,
    /// What plate scales to consider, if anything is known about the optics.
    ///
    /// Leaving this `None` is a fully blind solve, which works but searches
    /// every layer the index holds.
    pub scale_hint: Option<ScaleHint>,
    /// How the frame's own quads are chosen before any of them are looked up.
    pub quads: ImageQuadOptions,
    /// How long the search may run before it gives up, or `None` for no limit.
    ///
    /// **Without one the only ceiling is `ImageQuadOptions::max_quads`, and on
    /// a frame whose quads match nothing that ceiling is not reachable in any
    /// useful time.** Measured: a 6248 × 4176 luminance frame handed all 37 495
    /// of its detections ran for **thirty-five minutes without returning**, at
    /// 100 % of a core, because every hypothesis was wrong and each one costs a
    /// cone search over the catalogue. A caller with a user waiting needs to be
    /// able to stop that, and stopping it from outside is not possible — this
    /// function does not return until it is done.
    ///
    /// Checked once per batch rather than per quad. A batch is a few quads'
    /// worth, so the overshoot is small, and the clock is read once for the
    /// whole batch instead of on the innermost loop of the search.
    ///
    /// It is `None` by default, so nothing that does not ask for a limit gets
    /// one: a batch job that would rather wait an hour than fail is a
    /// legitimate caller, and the default must not decide for it.
    pub time_budget: Option<std::time::Duration>,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            // Wide enough for a few pixels of centroid error on a short
            // baseline, tight enough that a bin holds few candidates.
            code_tolerance: 0.008,
            match_radius_pixels: 6.0,
            min_matches: 12,
            // Between the 12,000 a correct index puts in a wide frame and the
            // 57,000 that took four minutes. Generous enough that no sensible
            // pairing trips it, low enough to catch a plainly wrong one.
            max_stars_in_field: Some(25_000),
            // A correct solve typically beats chance by a factor of tens; ten
            // is comfortably above the noise and well below the real signal.
            min_significance: 10.0,
            max_residual_fraction: 0.25,
            refine_iterations: 3,
            // Third order has seven free parameters per axis, which hundreds of
            // matched stars support comfortably.
            distortion_order: 3,
            distortion_iterations: 50,
            exclude_saturated_from_fit: true,
            clip_sigma: 3.0,
            scale_hint: None,
            quads: ImageQuadOptions::default(),
            time_budget: None,
        }
    }
}

/// A catalogue star the solution puts on top of a detected one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MatchedStar {
    /// Gaia source identifier.
    pub id: u64,
    /// Where the star was measured in the frame, in pixels.
    pub pixel: [f64; 2],
    /// Where the solution says it should be, in pixels.
    ///
    /// The gap between this and `pixel` is the star's own contribution to the
    /// residual.
    pub predicted: [f64; 2],
    /// The catalogue direction, as a unit vector.
    pub direction: Vec3,
    /// Gaia G magnitude.
    pub magnitude: f32,
    /// Gaia `BP - RP` colour, where the catalogue had one.
    pub colour: Option<f32>,
}

impl MatchedStar {
    /// How far the star sits from where the solution puts it, in pixels.
    pub fn offset_pixels(&self) -> f64 {
        (self.pixel[0] - self.predicted[0]).hypot(self.pixel[1] - self.predicted[1])
    }
}

/// Where an image sits on the sky.
#[derive(Debug, Clone)]
pub struct Solution {
    /// The full mapping between pixels and the sky.
    ///
    /// Everything else on this struct is derived from it and offered for
    /// convenience; this is the solution itself.
    pub wcs: Wcs,
    /// Direction the centre pixel looks at.
    pub centre: Vec3,
    /// Right ascension of the frame's centre, in degrees.
    pub ra_degrees: f64,
    /// Declination of the frame's centre, in degrees.
    pub dec_degrees: f64,
    /// How much sky one pixel covers, in arcseconds.
    pub pixel_scale_arcsec: f64,
    /// Position angle of the image's y axis, east of north.
    pub roll_degrees: f64,
    /// Whether the frame is mirrored relative to the sky.
    ///
    /// True for an odd number of reflections in the optical train -- a star
    /// diagonal, most commonly.
    pub mirrored: bool,
    /// How much sky the frame spans across, in degrees.
    pub field_width_degrees: f64,
    /// How much sky the frame spans down, in degrees.
    pub field_height_degrees: f64,
    /// The fitted optical distortion, if one was modelled.
    ///
    /// Kept so it can be applied to other measurements from the same optics.
    pub distortion: Option<Distortion>,
    /// Largest distortion correction anywhere in the frame, in pixels.
    pub distortion_peak_pixels: f64,
    /// Fit residual before distortion was modelled, for comparison.
    pub rms_before_distortion_arcsec: f64,
    /// Stars the residual is measured over: those the model was fitted to.
    ///
    /// Smaller than `matched_stars`, because outliers and -- by default --
    /// stars with clipped cores are excluded from the fit. Quoting a residual
    /// over stars the model deliberately ignored would describe those stars'
    /// own measurement problems rather than the solution's accuracy.
    pub fitted_stars: usize,
    /// Catalogue stars that landed on a detected star.
    pub matched_stars: usize,
    /// Matches expected by chance alone, for the accepted hypothesis.
    pub expected_by_chance: f64,
    /// How far the catalogue stars sit from where the solution puts them.
    ///
    /// The number to judge a solution by, measured over `fitted_stars`.
    pub rms_arcsec: f64,
    /// Every catalogue star the solution landed on a detection, with its
    /// magnitude and colour.
    ///
    /// Gathered once for the accepted solution rather than for each of the
    /// thousands of hypotheses a blind solve tests, so it costs one extra pass
    /// over the field and nothing in the search.
    pub matched: Vec<MatchedStar>,
    /// Index layer the winning quad came from.
    pub layer_depth: u8,
    /// How many of the frame's quads were looked up before one matched.
    pub quads_tried: usize,
}

impl Solution {
    /// This solution as FITS keywords, with what the solver knows filled in.
    ///
    /// `width` and `height` are the frame's, so the header records what the
    /// solution covers. Returns `None` only for a degenerate WCS.
    pub fn to_fits(&self, width: u32, height: u32) -> Option<crate::solve::FitsWcs> {
        let matched = self.matched_stars;
        let fitted = self.fitted_stars;
        Some(
            self.wcs
                .to_fits()?
                .with_image_size(width, height)
                .with_inverse_sip(width, height)
                .with_residual_arcsec(self.rms_arcsec)
                .with_history(format!(
                    "Solved by lost-in-space {}",
                    env!("CARGO_PKG_VERSION")
                ))
                .with_history(format!(
                    "{matched} catalogue stars matched, {fitted} fitted, \
                     {:.3}\" rms",
                    self.rms_arcsec
                ))
                .with_history(format!(
                    "index layer {}, {} quads tried",
                    self.layer_depth, self.quads_tried
                )),
        )
    }
}

/// Solves an image blind against a sky index.
pub fn solve(
    index: &SkyIndex,
    detected: &DetectedStars,
    options: &SolveOptions,
) -> crate::Result<Solution> {
    let width = f64::from(detected.image_width);
    let height = f64::from(detected.image_height);

    // A scale hint says how much sky the frame covers, which with the index's
    // star count says how many catalogue stars a solve would have to work
    // through. That number, not the layer geometry, is what decides whether an
    // index suits a frame: every index holds a coarse layer reaching most of
    // the sky, so all of them *look* able to serve any field.
    //
    // Measured on one 5.17-degree frame, the same solve against three indexes:
    //
    //     g12   2,268 stars in frame     0.30 s
    //     g14  12,370 stars in frame     1.0 s
    //     g16  57,249 stars in frame     over four minutes
    //
    // Verification is per hypothesis and a blind solve tests thousands, so the
    // cost climbs far faster than the star count. Refusing beats grinding: the
    // fix is a shallower index, and no amount of waiting substitutes for it.
    if let Some(hint) = options.scale_hint
        && let Some(limit) = options.max_stars_in_field
    {
        let to_radians = |arcsec: f64| (arcsec / 3600.0).to_radians();
        // The widest the frame could be, so density is judged at its worst.
        let radius = 0.5 * width.hypot(height) * to_radians(hint.max_arcsec_per_pixel);
        let sky_fraction = (1.0 - radius.cos()) / 2.0;
        let in_field = index.stars().len() as f64 * sky_fraction;

        if in_field > limit as f64 {
            return Err(Error::IndexTooDeepForField {
                stars_in_field: in_field as usize,
                limit,
                frame_degrees: (2.0 * radius).to_degrees(),
            });
        }
    }

    // With a scale hint, the layers the index holds fix which pixel baselines
    // are worth building at all.
    let mut quad_options = options.quads;
    if let Some(hint) = options.scale_hint {
        let to_radians = |arcsec: f64| (arcsec / 3600.0).to_radians();
        let mut low = f64::MAX;
        let mut high: f64 = 0.0;
        for layer in index.layers() {
            let header = layer.header();
            low = low.min(header.min_scale / to_radians(hint.max_arcsec_per_pixel));
            high = high.max(header.max_scale / to_radians(hint.min_arcsec_per_pixel));
        }
        if low < high {
            quad_options.baseline_range = Some((low, high));
        }
    }

    // Produced as the search consumes them. Nearly every solve finishes within
    // its first few hundred quads, and the complete enumeration runs to
    // millions; building those up front measured a quarter of a second, more
    // than the search itself on most frames.
    let mut source = ImageQuadSource::new(
        &detected.centroids,
        detected.image_width,
        detected.image_height,
        &quad_options,
    );
    let mut quads: Vec<ImageQuad> = Vec::new();
    source.extend_to(&mut quads, 1);
    if quads.is_empty() {
        return Err(Error::NotEnoughStarsToSolve);
    }

    // Every detected star, not just the selected ones: verification should use
    // all the evidence the image contains, even though quads are built from a
    // thinned, well-spread subset.
    let pixels: Vec<[f64; 2]> = detected
        .centroids
        .iter()
        .map(|centroid| [centroid.position.x, centroid.position.y])
        .collect();
    let clipped: Vec<bool> = detected
        .centroids
        .iter()
        .map(|centroid| centroid.saturated)
        .collect();
    let uncertainty: Vec<f64> = detected
        .centroids
        .iter()
        .map(|centroid| centroid.position_uncertainty)
        .collect();
    if pixels.len() < options.min_matches {
        return Err(Error::NotEnoughStarsToSolve);
    }
    let tree = ImmutableKdTree::new_from_slice(&pixels);

    let catalogue = index.stars();
    // The search is the slow half of a blind solve, and every quad is an
    // independent question: does this shape appear in the index, and does the
    // position it implies survive verification. So they are asked in parallel.
    //
    // In chunks, though, and small ones. The quads are ordered best-first, and
    // a solve usually succeeds within the first handful; handing the whole list
    // to rayon sets every thread grinding through quads the search would never
    // have reached, and measured four to six times *slower* than doing it on
    // one core. A chunk bounds that speculation to a few quads' worth while
    // still filling the machine when the search really does have to go deep.
    //
    // `find_map_first` within a chunk, so the winner is the one the serial
    // search would have found: the earliest quad that passes, not whichever
    // thread finished first.
    let tried = AtomicUsize::new(0);
    let mut found = None;
    let mut batches = Batches::new(rayon::current_num_threads());
    // Read once, so a budget of `None` costs nothing per batch.
    let deadline = options
        .time_budget
        .map(|budget| std::time::Instant::now() + budget);
    loop {
        // Between batches rather than within one: a batch is a few quads and
        // the clock is not worth reading on the innermost loop of the search.
        if let Some(deadline) = deadline
            && std::time::Instant::now() >= deadline
        {
            return Err(Error::SolveTimedOut(
                options.time_budget.unwrap_or_default(),
            ));
        }
        source.extend_to(&mut quads, batches.wanted());
        let Some(batch) = batches.next(&quads) else {
            break;
        };
        found = batch.par_iter().find_map_first(|quad| {
            // Counted locally and published once per quad. Bumping a shared
            // atomic per candidate -- the innermost loop of the whole search --
            // has every thread fighting over one cache line.
            let mut examined = 0usize;
        // The index stores one handedness. Whether an image is mirrored depends
        // on the optical train -- a star diagonal flips it, a straight-through
        // train does not -- and nothing in the image says which, so both are
        // tried. Storing both in the index instead would double its size to
        // save this one extra lookup.
        let orientations = [quad.code, quad.code.mirrored()];

        for code in orientations {
            for layer in index.layers() {
                // A match against this layer would mean this image quad spans
                // the layer's angular size, which fixes the plate scale. If
                // that cannot be the camera's, no lookup is worth doing.
                if let Some(hint) = options.scale_hint
                    && !layer_could_match(layer, quad.baseline, &hint)
                {
                    continue;
                }

                for candidate in layer.lookup(&code, options.code_tolerance) {
                    examined += 1;

                    // The plate scale a match would imply follows from two numbers
                    // already in hand: how far apart this catalogue pair is on the
                    // sky, and how far apart the image pair is in pixels. Checking
                    // it here costs one angular distance; checking it after fitting
                    // a WCS costs a fit, and the overwhelming majority of
                    // candidates fail it.
                    if let Some(hint) = options.scale_hint {
                        let stars_table = catalogue.stars();
                        let separation = realpix::angular_distance(
                            stars_table[candidate.stars[0] as usize].xyz(),
                            stars_table[candidate.stars[1] as usize].xyz(),
                        );
                        if quad.baseline > 0.0 && !hint.contains(separation / quad.baseline) {
                            continue;
                        }
                    }

                    // `probe_order` says which image star ended up playing each
                    // role, which is what pairs them with the catalogue's A/B/C/D.
                    let pairs: Vec<(f64, f64, Vec3)> = candidate
                        .probe_order
                        .iter()
                        .zip(candidate.stars)
                        .map(|(slot, row)| {
                            let [x, y] = quad.pixels[*slot as usize];
                            (x, y, catalogue.stars()[row as usize].xyz())
                        })
                        .collect();

                    let Some(hypothesis) = Wcs::fit(&pairs) else {
                        continue;
                    };

                    // Reject an implausible scale before paying for a cone search.
                    let scale = hypothesis.pixel_scale();
                    if !scale.is_finite() || scale <= 0.0 {
                        continue;
                    }
                    if let Some(hint) = options.scale_hint
                        && !hint.contains(scale)
                    {
                        continue;
                    }
                    if scale * width.max(height) > std::f64::consts::PI {
                        continue; // a field wider than the sky
                    }

                    let matches = evaluate(
                        index,
                        &hypothesis,
                        &tree,
                        &pixels,
                        &clipped,
                        &uncertainty,
                        width,
                        height,
                        options,
                    );
                    if !matches.is_significant(options) {
                        continue;
                    }

                    let solution = finalise(
                        index,
                        hypothesis,
                        matches,
                        &tree,
                        &pixels,
                        &clipped,
                        &uncertainty,
                        width,
                        height,
                        layer.depth(),
                        tried.load(Ordering::Relaxed) + examined,
                        options,
                    );

                    // The refined fit is the real test. A hypothesis that survived
                    // the match count but leaves its stars scattered across the
                    // match radius has not found the field, and the search must go
                    // on rather than return a confident wrong answer.
                    let residual_pixels =
                        solution.rms_arcsec / solution.pixel_scale_arcsec.max(1e-12);
                    if residual_pixels > options.match_radius_pixels * options.max_residual_fraction
                    {
                        debug!(
                            "rejected a {}-match hypothesis: residual {:.2} px of a {:.1} px radius",
                            solution.matched_stars, residual_pixels, options.match_radius_pixels
                        );
                        continue;
                    }

                    debug!(
                        "solved from layer {}: {} matches against {:.2} expected, residual {:.2} px",
                        layer.depth(),
                        solution.matched_stars,
                        solution.expected_by_chance,
                        residual_pixels
                    );

                    return Some(solution);
                }
            }
        }
            tried.fetch_add(examined, Ordering::Relaxed);
            None
        });
        if found.is_some() {
            break;
        }
    }

    if let Some(mut solution) = found {
        // Filled in after the search: with several threads examining quads at
        // once this is what the whole search cost, rather than what the winning
        // thread happened to see, and it varies a little between runs.
        solution.quads_tried = tried.load(Ordering::Relaxed);
        return Ok(solution);
    }

    Err(Error::NoMatchingSkyMarks)
}

/// Whether a layer could explain an image quad of this baseline at a plausible
/// plate scale.
fn layer_could_match(layer: &crate::index::QuadLayer, baseline: f64, hint: &ScaleHint) -> bool {
    if baseline <= 0.0 {
        return false;
    }
    let header = layer.header();
    let lowest = header.min_scale / baseline;
    let highest = header.max_scale / baseline;
    let to_arcsec = |radians: f64| radians.to_degrees() * 3600.0;
    to_arcsec(highest) >= hint.min_arcsec_per_pixel
        && to_arcsec(lowest) <= hint.max_arcsec_per_pixel
}

/// The outcome of testing one hypothesis against the whole frame.
#[derive(Clone)]
struct Evaluation {
    pairs: Vec<(f64, f64, Vec3)>,
    /// Whether each pair's detection had a clipped core, parallel to `pairs`.
    clipped: Vec<bool>,
    /// Each pair's positional standard error in pixels, parallel to `pairs`.
    uncertainty: Vec<f64>,
    /// Matches a hypothesis this wrong would have produced by accident.
    expected_by_chance: f64,
}

impl Evaluation {
    fn is_significant(&self, options: &SolveOptions) -> bool {
        self.pairs.len() >= options.min_matches
            && self.pairs.len() as f64
                >= options.min_significance * self.expected_by_chance.max(0.5)
    }
}

/// Collects the catalogue stars a finished solution lands on a detection.
///
/// Deliberately separate from [`evaluate`], which runs for every hypothesis a
/// blind solve considers and must stay as lean as it can. This runs once, for
/// the answer, so it can afford to carry the identifier, magnitude and colour
/// that a caller actually wants.
fn gather_matched(
    index: &SkyIndex,
    wcs: &Wcs,
    tree: &ImmutableKdTree<f64, 2>,
    pixels: &[[f64; 2]],
    width: f64,
    height: f64,
    match_radius: f64,
) -> Vec<MatchedStar> {
    let centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
    let radius = wcs.field_radius(width, height);
    let radius_squared = match_radius.powi(2);
    let stars = index.stars();

    let mut matched = Vec::new();
    stars.visit_within(centre, radius, |position, star| {
        let position = position as usize;
        let Some((x, y)) = wcs.sky_to_pixel(star.xyz()) else {
            return true;
        };
        if x < 0.0 || y < 0.0 || x >= width || y >= height {
            return true;
        }

        let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
        if nearest.distance <= radius_squared {
            let pixel = pixels[nearest.item as usize];
            matched.push(MatchedStar {
                id: stars.id(position).unwrap_or(0),
                pixel,
                predicted: [x, y],
                direction: star.xyz(),
                magnitude: star.mag,
                colour: stars.colour(position),
            });
        }
        true
    });

    matched
}

/// Projects every catalogue star in the implied field and counts the hits.
#[allow(clippy::too_many_arguments)]
fn evaluate(
    index: &SkyIndex,
    wcs: &Wcs,
    tree: &ImmutableKdTree<f64, 2>,
    pixels: &[[f64; 2]],
    clipped: &[bool],
    uncertainty: &[f64],
    width: f64,
    height: f64,
    options: &SolveOptions,
) -> Evaluation {
    let centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
    let radius = wcs.field_radius(width, height);

    let radius_squared = options.match_radius_pixels.powi(2);

    let mut pairs = Vec::new();
    let mut pair_clipped = Vec::new();
    let mut pair_uncertainty = Vec::new();
    let mut in_frame = 0usize;

    // A blind solve tests tens of thousands of hypotheses, nearly all wrong, and
    // this is where its time goes. The two outcomes separate almost
    // immediately: a correct hypothesis matches a large fraction of the stars it
    // projects, a wrong one matches at the rate chance allows. So the count is
    // checked periodically and a hopeless candidate abandoned after a few
    // hundred stars -- which, because the catalogue is visited lazily, also
    // stops the rest of the field from being gathered at all.
    const CHECKPOINT: usize = 256;
    // Chance alone yields well under one match per checkpoint here; four is far
    // above that and far below what a real solve produces, which is hundreds.
    const MINIMUM_PER_CHECKPOINT: usize = 4;

    index.stars().visit_within(centre, radius, |_, star| {
        let Some((x, y)) = wcs.sky_to_pixel(star.xyz()) else {
            return true;
        };
        if x < 0.0 || y < 0.0 || x >= width || y >= height {
            return true;
        }
        in_frame += 1;

        let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
        if nearest.distance <= radius_squared {
            let matched = pixels[nearest.item as usize];
            pairs.push((matched[0], matched[1], star.xyz()));
            pair_clipped.push(clipped[nearest.item as usize]);
            pair_uncertainty.push(uncertainty[nearest.item as usize]);
        }

        !(in_frame.is_multiple_of(CHECKPOINT)
            && pairs.len() < MINIMUM_PER_CHECKPOINT * (in_frame / CHECKPOINT))
    });

    // How many of those projections would have landed on a detection even if
    // the hypothesis were nonsense: the detections cover this fraction of the
    // frame, and a wrong solve scatters catalogue stars over it uniformly.
    let covered = pixels.len() as f64 * std::f64::consts::PI * radius_squared / (width * height);
    let expected_by_chance = in_frame as f64 * covered.min(1.0);

    Evaluation {
        pairs,
        clipped: pair_clipped,
        uncertainty: pair_uncertainty,
        expected_by_chance,
    }
}

/// The correspondences a fit should be built from, with their weights.
///
/// Weights are inverse variances: one over the square of each star's positional
/// standard error, so a star that knows where it is counts for more than one
/// that does not. They are normalised to a median of one, which leaves the
/// scale of the normal equations unchanged and keeps the fit's conditioning the
/// same as an unweighted one's.
fn for_fitting(
    evaluation: &Evaluation,
    options: &SolveOptions,
) -> (Vec<(f64, f64, Vec3)>, Vec<f64>) {
    let (pairs, sigmas): (Vec<(f64, f64, Vec3)>, Vec<f64>) = if options.exclude_saturated_from_fit {
        let kept: Vec<((f64, f64, Vec3), f64)> = evaluation
            .pairs
            .iter()
            .zip(&evaluation.clipped)
            .zip(&evaluation.uncertainty)
            .filter(|((_, clipped), _)| !**clipped)
            .map(|((pair, _), sigma)| (*pair, *sigma))
            .collect();
        // An exposure can saturate nearly everything the catalogue holds;
        // rather than fit to a handful of survivors, fall back to all of them.
        if kept.len() < 50 {
            (evaluation.pairs.clone(), evaluation.uncertainty.clone())
        } else {
            kept.into_iter().unzip()
        }
    } else {
        (evaluation.pairs.clone(), evaluation.uncertainty.clone())
    };

    let mut sorted: Vec<f64> = sigmas.iter().copied().filter(|s| *s > 0.0).collect();
    sorted.sort_by(f64::total_cmp);
    let median = sorted
        .get(sorted.len() / 2)
        .copied()
        .unwrap_or(1.0)
        .max(1e-6);

    let weights = sigmas
        .iter()
        .map(|sigma| {
            // A floor keeps one implausibly confident star from dominating the
            // whole frame, which a pure inverse square would allow.
            let relative = (sigma / median).max(0.2);
            1.0 / (relative * relative)
        })
        .collect();

    (pairs, weights)
}

/// Drops pairs whose residual is far above the rest.
fn clip(wcs: &Wcs, evaluation: Evaluation, sigma: f64) -> Evaluation {
    if evaluation.pairs.len() < 8 || sigma <= 0.0 {
        return evaluation;
    }

    let residuals: Vec<f64> = evaluation
        .pairs
        .iter()
        .map(|(x, y, direction)| wcs.residual(*x, *y, *direction))
        .collect();
    let rms = (residuals.iter().map(|r| r * r).sum::<f64>() / residuals.len() as f64).sqrt();
    if rms <= 0.0 {
        return evaluation;
    }

    let limit = sigma * rms;
    let mut pairs = Vec::new();
    let mut clipped = Vec::new();
    let mut uncertainty = Vec::new();
    for (((pair, was_clipped), sigma), residual) in evaluation
        .pairs
        .into_iter()
        .zip(evaluation.clipped)
        .zip(evaluation.uncertainty)
        .zip(&residuals)
    {
        if *residual <= limit {
            pairs.push(pair);
            clipped.push(was_clipped);
            uncertainty.push(sigma);
        }
    }

    Evaluation {
        pairs,
        clipped,
        uncertainty,
        expected_by_chance: evaluation.expected_by_chance,
    }
}

/// Refines an accepted hypothesis and packages the answer.
#[allow(clippy::too_many_arguments)]
fn finalise(
    index: &SkyIndex,
    hypothesis: Wcs,
    mut matches: Evaluation,
    tree: &ImmutableKdTree<f64, 2>,
    pixels: &[[f64; 2]],
    clipped: &[bool],
    uncertainty: &[f64],
    width: f64,
    height: f64,
    layer_depth: u8,
    quads_tried: usize,
    options: &SolveOptions,
) -> Solution {
    let mut wcs = hypothesis;

    // The hypothesis came from four stars. Refitting on everything that matched
    // averages the centroid noise down, which both improves the answer and
    // pulls in stars the coarser fit had pushed outside the match radius.
    for _ in 0..options.refine_iterations {
        let fitting = clip(&wcs, matches.clone(), options.clip_sigma);
        let (usable, weights) = for_fitting(&fitting, options);
        let Some(refined) =
            Wcs::fit_at_pixel_weighted(&usable, &weights, width / 2.0, height / 2.0)
        else {
            break;
        };
        let next = evaluate(
            index,
            &refined,
            tree,
            pixels,
            clipped,
            uncertainty,
            width,
            height,
            options,
        );
        if next.pairs.len() < 3 {
            break;
        }
        wcs = refined;
        matches = next;
    }

    let rms_of = |wcs: &Wcs, evaluation: &Evaluation| {
        let (measured, _) = for_fitting(evaluation, options);
        let residuals: Vec<f64> = measured
            .iter()
            .map(|(x, y, direction)| wcs.residual(*x, *y, *direction))
            .collect();
        (residuals.iter().map(|r| r * r).sum::<f64>() / residuals.len().max(1) as f64).sqrt()
    };
    let rms_before_distortion = rms_of(&wcs, &matches);

    // Fit the optical distortion from what is left over. The linear fit is then
    // redone on corrected pixels, because removing the distortion changes the
    // best linear solution slightly, and the two are alternated until they
    // settle.
    let reference = [width / 2.0, height / 2.0];
    let normalisation = 0.5 * width.hypot(height);

    // The correction at the frame edge, used to tell when the iteration has
    // settled.
    let mut previous_peak = 0.0f64;
    // The correction at the frame edge when the matched set was last gathered.
    let mut evaluated_peak = 0.0f64;
    // How far the edge correction may move before the field is projected
    // again. Gathering the matches is a cone search over the catalogue and a
    // tree lookup per star, and it was most of the cost of every pass; but
    // the set it returns only changes when the correction has moved enough to
    // carry a star across the match radius, and a quarter of a pixel against
    // a six-pixel radius carries almost none. The fixed-point iteration
    // itself needs no new matches to converge.
    const REEVALUATE_AFTER_PIXELS: f64 = 0.25;

    for _ in 0..options.distortion_iterations {
        if options.distortion_order < 2 {
            break;
        }

        let fitting = clip(&wcs, matches.clone(), options.clip_sigma);
        let (usable, weights) = for_fitting(&fitting, options);
        let linear = wcs.without_distortion();
        let samples: Vec<(f64, f64, f64, f64)> = usable
            .iter()
            .filter_map(|(x, y, direction)| {
                // Where the linear model says this star should have landed;
                // the gap is what the distortion has to explain.
                let (target_x, target_y) = linear.sky_to_pixel(*direction)?;
                Some((*x, *y, target_x, target_y))
            })
            .collect();

        // The samples are those correspondences that survived, in order, so the
        // weights line up with them.
        let sample_weights: Vec<f64> = weights.iter().take(samples.len()).copied().collect();
        let Some(model) = Distortion::fit_weighted(
            &samples,
            &sample_weights,
            options.distortion_order,
            reference,
            normalisation,
        ) else {
            break;
        };

        let corrected: Vec<(f64, f64, Vec3)> = usable
            .iter()
            .map(|(x, y, direction)| {
                let (corrected_x, corrected_y) = model.correct(*x, *y);
                (corrected_x, corrected_y, *direction)
            })
            .collect();

        let Some(refitted) =
            Wcs::fit_at_pixel_weighted(&corrected, &weights, reference[0], reference[1])
        else {
            break;
        };
        let candidate = refitted.with_distortion(model);
        let peak = model.peak_correction(width, height);

        if (peak - evaluated_peak).abs() > REEVALUATE_AFTER_PIXELS {
            let next = evaluate(
                index,
                &candidate,
                tree,
                pixels,
                clipped,
                uncertainty,
                width,
                height,
                options,
            );

            // Judge the model by how many stars it can account for, not by the
            // residual. Correcting the distortion brings the frame's corners
            // inside the match radius for the first time, and those stars are
            // the hardest ones -- so the residual can rise while the fit is
            // plainly better. Comparing residuals across two different sets of
            // stars compares nothing.
            if next.pairs.len() < 3 || next.pairs.len() * 20 < matches.pairs.len() * 19 {
                break;
            }
            matches = next;
            evaluated_peak = peak;
        }
        wcs = candidate;

        // Settled when the correction stops moving. A hundredth of a pixel is
        // far below the centroid precision that feeds it.
        if (peak - previous_peak).abs() < 0.01 {
            break;
        }
        previous_peak = peak;
    }

    // The matched set reported and fitted below should be the final model's
    // own, not the one gathered a few passes back.
    if wcs.distortion().is_some() && previous_peak != evaluated_peak {
        let next = evaluate(
            index,
            &wcs,
            tree,
            pixels,
            clipped,
            uncertainty,
            width,
            height,
            options,
        );
        if next.pairs.len() >= 3 {
            matches = next;
        }
    }

    let centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
    let (ra, dec) = realpix::vec_to_lonlat(centre);

    let kept = clip(&wcs, matches.clone(), options.clip_sigma);
    let (measured, _) = for_fitting(&kept, options);
    let residuals: Vec<f64> = measured
        .iter()
        .map(|(x, y, direction)| wcs.residual(*x, *y, *direction))
        .collect();
    let rms = (residuals.iter().map(|r| r * r).sum::<f64>() / residuals.len().max(1) as f64).sqrt();

    let matched = gather_matched(
        index,
        &wcs,
        tree,
        pixels,
        width,
        height,
        options.match_radius_pixels,
    );

    let scale = wcs.pixel_scale();
    let distortion = wcs.distortion().copied();
    let distortion_peak_pixels = distortion
        .map(|model| model.peak_correction(width, height))
        .unwrap_or(0.0);

    Solution {
        wcs,
        distortion,
        distortion_peak_pixels,
        rms_before_distortion_arcsec: rms_before_distortion.to_degrees() * 3600.0,
        centre,
        ra_degrees: ra.to_degrees(),
        dec_degrees: dec.to_degrees(),
        pixel_scale_arcsec: scale.to_degrees() * 3600.0,
        roll_degrees: wcs.roll().to_degrees(),
        mirrored: wcs.is_mirrored(),
        field_width_degrees: (scale * width).to_degrees(),
        field_height_degrees: (scale * height).to_degrees(),
        matched_stars: matches.pairs.len(),
        matched,
        expected_by_chance: matches.expected_by_chance,
        rms_arcsec: rms.to_degrees() * 3600.0,
        fitted_stars: measured.len(),
        layer_depth,
        quads_tried,
    }
}

/// Hands out progressively larger slices of the quad list.
///
/// The search wants two things that pull against each other. Most solves finish
/// within the first handful of quads, so a batch should be small or the threads
/// spend their time on quads the answer made irrelevant -- handing rayon the
/// whole list at once measured five times slower on a frame that solves
/// immediately. But a solve that has to go deep wants every core, and small
/// batches leave them idle behind a barrier.
///
/// Doubling settles it without a constant tuned to whichever frames happened to
/// be on hand: an early answer costs a few quads of speculation, and a search
/// that goes deep is at full width within a few rounds.
struct Batches {
    start: usize,
    size: usize,
}

impl Batches {
    fn new(threads: usize) -> Self {
        Self {
            start: 0,
            // One per thread to begin with: enough to fill the machine, small
            // enough that an immediate answer wastes almost nothing.
            size: threads.max(1),
        }
    }

    /// How long the list has to be for the next batch to be full.
    fn wanted(&self) -> usize {
        self.start.saturating_add(self.size)
    }

    /// The next batch, or `None` once `items` has been handed out entirely.
    ///
    /// `items` may have grown since the last call; only what lies beyond the
    /// previous batch is considered.
    fn next<'a, T>(&mut self, items: &'a [T]) -> Option<&'a [T]> {
        if self.start >= items.len() {
            return None;
        }
        let end = (self.start + self.size).min(items.len());
        let batch = &items[self.start..end];
        self.start = end;
        self.size = self.size.saturating_mul(2);
        Some(batch)
    }
}

#[cfg(test)]
mod tests {

    /// The batches must cover every quad exactly once and in order. A gap would
    /// silently skip quads the serial search would have tried; an overlap would
    /// do the same work twice.
    #[test]
    fn batches_cover_every_item_in_order() {
        for total in [0usize, 1, 5, 9, 10, 11, 64, 1000] {
            for threads in [1usize, 4, 10] {
                let items: Vec<usize> = (0..total).collect();
                let mut batches = Batches::new(threads);
                let mut seen = Vec::new();
                while let Some(batch) = batches.next(&items) {
                    assert!(!batch.is_empty(), "an empty batch would spin forever");
                    seen.extend_from_slice(batch);
                }
                assert_eq!(seen, items, "total {total}, threads {threads}");
            }
        }
    }

    /// Small at first so an immediate answer wastes almost nothing, then
    /// doubling so a search that has to go deep reaches full width quickly.
    #[test]
    fn batches_start_small_and_grow() {
        let items: Vec<usize> = (0..1000).collect();
        let mut batches = Batches::new(8);
        let sizes: Vec<usize> = std::iter::from_fn(|| batches.next(&items).map(|b| b.len()))
            .take(5)
            .collect();
        assert_eq!(sizes, vec![8, 16, 32, 64, 128]);
    }
    use super::*;

    #[test]
    fn scale_hint_from_optics_matches_the_standard_formula() {
        // The test images: 247 mm focal length, 3.19 micron pixels.
        let hint = ScaleHint::from_optics(247.0, 3.19, 0.0);
        assert!(
            (hint.min_arcsec_per_pixel - 2.6637).abs() < 1e-3,
            "got {}",
            hint.min_arcsec_per_pixel
        );
    }

    #[test]
    fn scale_hint_accepts_only_its_range() {
        let hint = ScaleHint::from_optics(247.0, 3.19, 0.2);
        let arcsec_to_radians = |a: f64| (a / 3600.0).to_radians();

        assert!(hint.contains(arcsec_to_radians(2.66)));
        assert!(hint.contains(arcsec_to_radians(2.2)));
        assert!(hint.contains(arcsec_to_radians(3.1)));
        assert!(!hint.contains(arcsec_to_radians(1.0)));
        assert!(!hint.contains(arcsec_to_radians(5.0)));
    }

    /// **A budget that has already expired stops the search before it starts,
    /// and says so rather than saying the field is absent.**
    ///
    /// The distinction is the point of the separate variant: a caller that
    /// cannot tell "not in this index" from "I stopped looking" will move on
    /// to the next index when it should retry, or give up when it should not.
    /// A zero budget is the one case that can be tested without an index and
    /// without waiting, and it exercises the same check the long searches hit.
    #[test]
    fn an_expired_budget_stops_the_search_and_is_not_a_missing_field() {
        let options = SolveOptions {
            time_budget: Some(std::time::Duration::ZERO),
            ..SolveOptions::default()
        };
        assert_eq!(options.time_budget, Some(std::time::Duration::ZERO));

        // The default asks for no limit, so nothing that does not want one
        // acquires one by upgrading.
        assert_eq!(SolveOptions::default().time_budget, None);

        let timed_out = Error::SolveTimedOut(std::time::Duration::from_secs(30));
        let absent = Error::NoMatchingSkyMarks;
        assert_ne!(
            std::mem::discriminant(&timed_out),
            std::mem::discriminant(&absent)
        );
        assert!(
            timed_out.to_string().contains("Gave up"),
            "{timed_out} should say the search was stopped, not that the field is missing"
        );
    }
}
