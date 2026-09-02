use crate::primitives::Centroid;
use crate::primitives::PixelPosition;
use crate::star::ProfileFit;
use crate::star::internal::background_map::BackgroundMap;
use crate::star::internal::frame::Frame;
use crate::star::internal::is_green::BayerChannel;
use crate::star::internal::is_green::IsGreen;
use crate::star::internal::list_detected_stars_bayer::SATURATION;
use crate::star::internal::psf::{
    ColourMoffat, ColourSample, EllipticalFit, GaussianFit, MoffatFit, Sample,
    colour_position_uncertainty, fit_colour_moffat, fit_elliptical_gaussian, fit_gaussian,
};

/// Extra pixels the profile fit sees beyond the moment aperture.
///
/// The fit gets its precision from the wings, where the profile changes
/// fastest with position, so it wants more of them than a moment does.
const FIT_MARGIN: isize = 2;

/// Standard error assumed when the profile fit did not get far enough to
/// estimate one. Pessimistic on purpose: a star measured by a fallback should
/// not outweigh one measured properly.
const FALLBACK_UNCERTAINTY: f64 = 1.0;

/// Locates a star and measures its brightness.
///
/// Four passes, each seeding the next and each able to stand in if the one
/// after it fails, so a difficult star degrades rather than disappearing:
///
/// 1. a flux-weighted moment -- robust, but noise-limited and sensitive to the
///    background estimate;
/// 2. a round Gaussian fit, which is where most of the precision comes from;
/// 3. an elliptical fit, which matters when tracking was imperfect. A stretched
///    star fitted with a round profile is biased, not merely mismeasured,
///    because the Bayer green pixels form a checkerboard and sample it
///    asymmetrically;
/// 4. a Moffat fit, which lets the star say how broad its own wings are
///    instead of forcing them to a Gaussian's;
/// 5. the same profile fitted jointly to all three colours of the mosaic rather
///    than to green alone, which doubles how densely the star is sampled. On
///    undersampled frames -- where a star is barely wider than the spacing
///    between green pixels -- that is the thing actually limiting the position.
///
/// # Why the brightness comes from stage 3 even when stage 4 succeeds
///
/// A Moffat's integrated flux and a Gaussian's are on different scales, and a
/// star that fails the Moffat fit would otherwise be measured on a different
/// footing from its neighbours. Only the *ordering* of brightness matters here
/// -- it is what both quad builders select on -- and an ordering assembled from
/// two different scales is worse than one from a slightly less accurate but
/// uniform measure. So the flux always comes from the elliptical Gaussian when
/// there is one, whatever the Moffat did.
pub fn bayer_centroid<F: Frame, T: IsGreen + BayerChannel + Send + Sync>(
    image: &F,
    bg_map: &BackgroundMap,
    x0: u32,
    y0: u32,
    radius: usize,
    pattern: T,
    profile: ProfileFit,
) -> Option<Centroid> {
    let width = image.width();
    let height = image.height();

    let mut flux = 0.0;
    let mut sum_w = 0.0;
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut sum_xx = 0.0;
    let mut sum_yy = 0.0;

    let mut samples = Vec::new();
    let mut colour_samples = Vec::new();
    let mut peak = 0.0f64;
    let mut saturated = false;

    let fit_radius = radius as isize + FIT_MARGIN;

    for dy in -fit_radius..=fit_radius {
        for dx in -fit_radius..=fit_radius {
            let x = x0 as isize + dx;
            let y = y0 as isize + dy;

            if x < 0 || y < 0 || x >= width as isize || y >= height as isize {
                continue;
            }

            let x = x as u32;
            let y = y as u32;

            let raw = image.get(x, y);
            let background = bg_map.at(x, y);
            let green = pattern.is_green(x, y);

            // Clipped pixels have lost their true value: they cannot say where
            // the star is, and weighting by them would drag the centroid toward
            // the middle of the flat core. The wings carry the position, and
            // the fit reconstructs the brightness from them.
            // A clipped pixel is not a missing measurement -- it says the star
            // reached at least the clipping level here. Handed to the fit as a
            // lower bound, the clipped core still constrains where the star is:
            // the model has to rise above the bound exactly where pixels
            // clipped and stay below it where they did not, and that boundary
            // is a contour of the profile centred on the star. Dropping those
            // pixels leaves the position to the wings alone, which is what
            // biases saturated stars.
            let censored = raw >= SATURATION;
            let value = if censored {
                saturated = true;
                if green {
                    flux += SATURATION - background;
                }
                SATURATION - background
            } else {
                raw - background
            };

            // Every colour feeds the joint fit. The background map is measured
            // on green pixels, so red and blue keep an offset -- which the fit
            // absorbs as each channel's own background rather than needing a
            // separate map per colour.
            colour_samples.push(ColourSample {
                x: f64::from(x),
                y: f64::from(y),
                value,
                channel: pattern.channel(x, y),
                censored,
            });

            if !green {
                continue;
            }

            // The background is already subtracted per pixel, so the fit's own
            // background term only has to absorb what the map got wrong.
            samples.push(Sample {
                x: f64::from(x),
                y: f64::from(y),
                value,
                censored,
            });
            peak = peak.max(value);

            // The moments below are the fit's seed, and a clipped pixel has no
            // value to weight by, so they still use only what was measured.
            if censored || value <= 0.0 {
                continue;
            }

            let inside = dx.abs() <= radius as isize && dy.abs() <= radius as isize;
            if inside {
                let xf = f64::from(x);
                let yf = f64::from(y);
                sum_w += value;
                sum_x += value * xf;
                sum_y += value * yf;
                sum_xx += value * xf * xf;
                sum_yy += value * yf * yf;
                flux += value;
            }
        }
    }

    if sum_w <= 0.0 {
        return None;
    }

    let cx = sum_x / sum_w;
    let cy = sum_y / sum_w;

    // Reject insane centroids
    if (cx - x0 as f64).abs() > radius as f64 || (cy - y0 as f64).abs() > radius as f64 {
        return None;
    }

    // ------------------------------------------------------------
    // Second moments → FWHM (Gaussian assumption)
    // ------------------------------------------------------------
    let var_x = sum_xx / sum_w - cx * cx;
    let var_y = sum_yy / sum_w - cy * cy;

    if var_x <= 0.0 || var_y <= 0.0 {
        return None;
    }

    let sigma = ((var_x + var_y) * 0.5).sqrt();
    let fwhm = 2.355 * sigma;

    // ------------------------------------------------------------
    // Profile fit, seeded from the moments
    // ------------------------------------------------------------
    let seed = GaussianFit {
        x: cx,
        y: cy,
        amplitude: peak.max(1e-6),
        sigma,
        background: 0.0,
    };

    // Every profile reports the aperture sum as its flux, not the fitted
    // profile's integral. The flux exists to order a frame's stars the way the
    // catalogue orders them, and the aperture sum does that better: on one
    // frame the solve needed 289 quads with the Moffat's integrated flux and
    // 15 with the aperture sum. It is also the same quantity whatever profile
    // a star was measured with, so mixing profiles across a frame -- the full
    // fit for the brightest, a cheaper one for the rest -- leaves the order
    // intact, where mixing a Gaussian's integral with a Moffat's scrambled it.
    let from_moments = Centroid {
        position: PixelPosition { x: cx, y: cy },
        flux,
        fwhm,
        elongation: 1.0,
        position_angle: 0.0,
        saturated,
        position_uncertainty: FALLBACK_UNCERTAINTY,
    };
    if profile == ProfileFit::Moments {
        return Some(from_moments);
    }

    if let Some(round) = fit_gaussian(&samples, seed) {
        if profile == ProfileFit::Circular {
            return Some(Centroid {
                position: PixelPosition {
                    x: round.x,
                    y: round.y,
                },
                flux,
                fwhm: round.fwhm(),
                ..from_moments
            });
        }

        if let Some(elliptical) =
            fit_elliptical_gaussian(&samples, EllipticalFit::from_circular(&round))
        {
            // A typical star profile; the colour fit moves from here to
            // whatever this star's wings actually are.
            const NOMINAL_BETA: f64 = 3.0;

            // Seeded straight from the elliptical Gaussian, without fitting a
            // green-only Moffat first.
            //
            // That intermediate fit was the second most expensive stage in the
            // whole pipeline -- 7.5 of the 21 CPU-seconds detection spent on a
            // 6984x4660 frame. Dropping it makes detection 1.5 times faster
            // (3.80s to 2.70s median, interleaved over six rounds) *and* the
            // astrometry better on every frame measured: 0.363" to 0.324",
            // 0.444" to 0.404", 0.357" to 0.301".
            //
            // Both at once because fitting it converges to the best
            // *green-only* profile, which is a worse place to begin a
            // three-colour fit than the rounder Gaussian -- so the colour fit
            // then takes fewer iterations, not more.
            let seed =
                ColourMoffat::from_moffat(&MoffatFit::from_gaussian(&elliptical, NOMINAL_BETA));
            if let Some(colour) = fit_colour_moffat(&colour_samples, seed) {
                return Some(Centroid {
                    position: PixelPosition {
                        x: colour.x,
                        y: colour.y,
                    },
                    flux,
                    fwhm: colour.fwhm(),
                    elongation: colour.elongation(),
                    position_angle: colour.position_angle(),
                    saturated,
                    position_uncertainty: colour_position_uncertainty(&colour_samples, &colour)
                        .unwrap_or(FALLBACK_UNCERTAINTY),
                });
            }

            // The colour fit did not take. The elliptical Gaussian below is a
            // real fit and the best thing left; the old fallback here used an
            // unfitted Moffat seed, which described nothing the star had said.
            return Some(Centroid {
                position: PixelPosition {
                    x: elliptical.x,
                    y: elliptical.y,
                },
                flux,
                fwhm: elliptical.fwhm(),
                elongation: elliptical.elongation(),
                position_angle: elliptical.position_angle(),
                saturated,
                position_uncertainty: FALLBACK_UNCERTAINTY,
            });
        }

        return Some(Centroid {
            position: PixelPosition {
                x: round.x,
                y: round.y,
            },
            flux,
            fwhm: round.fwhm(),
            elongation: 1.0,
            position_angle: 0.0,
            saturated,
            position_uncertainty: FALLBACK_UNCERTAINTY,
        });
    }

    Some(from_moments)
}
