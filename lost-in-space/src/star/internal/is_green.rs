#[cfg(feature = "fits")]
use fits_io::header::BayerPattern;

/// The three colours a Bayer mosaic samples.
///
/// The two green sites in each 2x2 block carry the same filter and are treated
/// as one channel.
pub const CHANNELS: usize = 3;

/// The colour model always has three channels, but only a colour filter array
/// puts a pixel in the red or blue one -- and reading a frame's filter layout
/// needs the `fits` feature. Without it every pixel is [`GREEN`], so these two
/// are named by the model and used only by its tests.
#[cfg_attr(not(feature = "fits"), allow(dead_code))]
pub const RED: usize = 0;
pub const GREEN: usize = 1;
#[cfg_attr(not(feature = "fits"), allow(dead_code))]
pub const BLUE: usize = 2;

pub trait IsGreen {
    fn is_green(&self, x: u32, y: u32) -> bool;
}

#[cfg(feature = "fits")]
impl IsGreen for BayerPattern {
    #[inline]
    fn is_green(&self, x: u32, y: u32) -> bool {
        match self {
            BayerPattern::RGGB | BayerPattern::BGGR => !(x + y).is_multiple_of(2),
            BayerPattern::GRBG | BayerPattern::GBRG => (x + y).is_multiple_of(2),
        }
    }
}

/// A sensor with no colour filter array at all.
///
/// Monochrome cameras are the norm for serious astrophotography, and treating
/// one as a mosaic with a single channel covering every pixel lets the whole
/// detection path serve both without a second implementation. It also samples
/// twice as densely as a Bayer green channel, which is the sampling limit the
/// colour path spends real effort working around.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mono;

impl IsGreen for Mono {
    #[inline]
    fn is_green(&self, _x: u32, _y: u32) -> bool {
        true
    }
}

impl BayerChannel for Mono {
    #[inline]
    fn channel(&self, _x: u32, _y: u32) -> usize {
        GREEN
    }
}

/// Which colour filter sits over a given pixel.
pub trait BayerChannel {
    fn channel(&self, x: u32, y: u32) -> usize;
}

#[cfg(feature = "fits")]
impl BayerChannel for BayerPattern {
    #[inline]
    fn channel(&self, x: u32, y: u32) -> usize {
        // The pattern names the 2x2 block reading left to right, top to bottom,
        // so the two bits of (x, y) parity select a letter from it.
        let corner =
            (usize::try_from(y % 2).unwrap_or(0) << 1) | usize::try_from(x % 2).unwrap_or(0);
        let block = match self {
            BayerPattern::RGGB => [RED, GREEN, GREEN, BLUE],
            BayerPattern::BGGR => [BLUE, GREEN, GREEN, RED],
            BayerPattern::GRBG => [GREEN, RED, BLUE, GREEN],
            BayerPattern::GBRG => [GREEN, BLUE, RED, GREEN],
        };
        block[corner]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The channel map and the green test must describe the same mosaic.
    #[cfg(feature = "fits")]
    #[test]
    fn green_sites_agree_between_the_two_views() {
        for pattern in [
            BayerPattern::RGGB,
            BayerPattern::BGGR,
            BayerPattern::GRBG,
            BayerPattern::GBRG,
        ] {
            for y in 0..4 {
                for x in 0..4 {
                    assert_eq!(
                        pattern.is_green(x, y),
                        pattern.channel(x, y) == GREEN,
                        "{pattern:?} disagrees at ({x}, {y})"
                    );
                }
            }
        }
    }

    /// Every 2x2 block must hold one red, two greens and one blue.
    #[cfg(feature = "fits")]
    #[test]
    fn every_block_has_the_right_colours() {
        for pattern in [
            BayerPattern::RGGB,
            BayerPattern::BGGR,
            BayerPattern::GRBG,
            BayerPattern::GBRG,
        ] {
            let mut counts = [0usize; CHANNELS];
            for y in 0..2 {
                for x in 0..2 {
                    counts[pattern.channel(x, y)] += 1;
                }
            }
            assert_eq!(counts, [1, 2, 1], "{pattern:?} has {counts:?}");
        }
    }

    /// A monochrome sensor uses every pixel, all of one channel.
    #[test]
    fn mono_covers_every_pixel() {
        for y in 0..4 {
            for x in 0..4 {
                assert!(Mono.is_green(x, y));
                assert_eq!(Mono.channel(x, y), GREEN);
            }
        }
    }

    #[cfg(feature = "fits")]
    #[test]
    fn rggb_places_red_at_the_origin() {
        assert_eq!(BayerPattern::RGGB.channel(0, 0), RED);
        assert_eq!(BayerPattern::RGGB.channel(1, 1), BLUE);
        assert_eq!(BayerPattern::BGGR.channel(0, 0), BLUE);
        assert_eq!(BayerPattern::GRBG.channel(1, 0), RED);
        assert_eq!(BayerPattern::GBRG.channel(0, 1), RED);
    }
}
