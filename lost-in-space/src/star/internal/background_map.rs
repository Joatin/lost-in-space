use crate::star::internal::background_tile::BackgroundTile;
use crate::star::internal::frame::Frame;
use crate::star::internal::is_green::IsGreen;
use rayon::iter::{IntoParallelIterator, ParallelIterator};

/// The sky level and its noise, measured on a coarse grid of tiles and
/// interpolated between them.
///
/// Only the tiles are kept. Evaluating the interpolation into two
/// full-resolution images was the obvious implementation and a costly one: on a
/// 33-megapixel frame that is half a gigabyte of `f64` to allocate, fill, and
/// read back once. The interpolation is a handful of multiplies over a grid
/// small enough to stay in cache, so doing it at each access costs no more
/// arithmetic than filling the images did, and none of the memory traffic.
pub struct BackgroundMap {
    tiles: Vec<BackgroundTile>,
    tiles_x: u32,
    tiles_y: u32,
    /// One over the tile size, so locating a pixel's tile is a multiply rather
    /// than a divide -- this runs once per pixel of the frame.
    inverse_tile_size: f64,
}

impl BackgroundMap {
    pub fn build_from_bayer<F: Frame, T: IsGreen + Send + Sync>(
        image: &F,
        tile_size: u32,
        saturation: f64,
        pattern: Option<T>,
    ) -> Self {
        let height = image.height();
        let width = image.width();

        let tiles_x = width.div_ceil(tile_size);
        let tiles_y = height.div_ceil(tile_size);

        let tiles = (0..tiles_x)
            .into_par_iter()
            .flat_map_iter(|x| (0..tiles_y).map(move |y| (x, y)))
            .map(|(tx, ty)| {
                let mut samples = Vec::with_capacity((tile_size * tile_size) as usize);

                let x0 = tx * tile_size;
                let y0 = ty * tile_size;
                let x1 = (x0 + tile_size).min(width);
                let y1 = (y0 + tile_size).min(height);

                for y in y0..y1 {
                    // Walk only the pixels of the colour being measured. On a
                    // Bayer row the green sites alternate, so once the first is
                    // found the rest are every other pixel; a monochrome
                    // sensor answers green for both of the first two and is
                    // walked whole. Testing the layout at every pixel instead
                    // was a noticeable share of building the map.
                    let (first, stride) = match &pattern {
                        Some(pattern) => {
                            let first = (x0..x1).take(2).find(|x| pattern.is_green(*x, y));
                            let Some(first) = first else {
                                continue;
                            };
                            let stride = if first + 1 < x1 && pattern.is_green(first + 1, y) {
                                1
                            } else {
                                2
                            };
                            (first, stride)
                        }
                        None => (x0, 1),
                    };

                    for x in (first..x1).step_by(stride as usize) {
                        let v = image.get(x, y);
                        if v >= saturation {
                            continue;
                        }
                        samples.push(v);
                    }
                }

                if samples.len() < 10 {
                    return BackgroundTile::ZERO;
                }

                let (bg, m) = median_and_mad(&mut samples);
                let sigma = 1.4826 * m;

                BackgroundTile { bg, sigma }
            })
            .collect::<Vec<BackgroundTile>>();

        Self {
            tiles,
            tiles_x,
            tiles_y,
            inverse_tile_size: 1.0 / f64::from(tile_size),
        }
    }

    /// The background and its noise at a pixel, bilinearly interpolated.
    ///
    /// Returning both together matters: the detection loop wants both at every
    /// pixel, and asking for them separately would interpolate twice.
    #[inline]
    pub fn sample(&self, x: u32, y: u32) -> BackgroundTile {
        let fx = f64::from(x) * self.inverse_tile_size;
        let fy = f64::from(y) * self.inverse_tile_size;

        // Coordinates are never negative, so truncation is the floor.
        let tx = fx as isize;
        let ty = fy as isize;

        let dx = fx - tx as f64;
        let dy = fy - ty as f64;

        let clamp = |v: isize, max: u32| v.max(0).min(max as isize - 1) as u32;

        let x0 = clamp(tx, self.tiles_x);
        let y0 = clamp(ty, self.tiles_y);
        let x1 = clamp(tx + 1, self.tiles_x);
        let y1 = clamp(ty + 1, self.tiles_y);

        let tile = |x: u32, y: u32| self.tiles[(y * self.tiles_x + x) as usize];
        let (t00, t10) = (tile(x0, y0), tile(x1, y0));
        let (t01, t11) = (tile(x0, y1), tile(x1, y1));

        let lerp = |a: f64, b: f64, w: f64| a * (1.0 - w) + b * w;

        BackgroundTile {
            bg: lerp(lerp(t00.bg, t10.bg, dx), lerp(t01.bg, t11.bg, dx), dy),
            sigma: lerp(
                lerp(t00.sigma, t10.sigma, dx),
                lerp(t01.sigma, t11.sigma, dx),
                dy,
            ),
        }
    }

    #[inline]
    pub fn at(&self, x: u32, y: u32) -> f64 {
        self.sample(x, y).bg
    }

    /// A value below which no pixel can stand `sigmas` above the interpolated
    /// background, per tile.
    ///
    /// The threshold at a pixel is the interpolation of `bg + sigmas * sigma`
    /// over the four tiles around it, and an interpolation lies between the
    /// least and the greatest of what it interpolates. So a pixel below the
    /// least of its four corners fails the test wherever inside the tile it
    /// sits, and can be dismissed without interpolating anything -- which is
    /// nearly every pixel of a frame, since the sky is by definition not
    /// fifteen sigma above itself.
    pub fn detection_floor(&self, sigmas: f64) -> DetectionFloor {
        let threshold = |x: u32, y: u32| {
            let tile = self.tiles[(y * self.tiles_x + x) as usize];
            tile.bg + sigmas * tile.sigma.max(1e-6)
        };
        let clamp = |v: u32, max: u32| v.min(max.saturating_sub(1));

        let mut floors = Vec::with_capacity((self.tiles_x * self.tiles_y) as usize);
        for y in 0..self.tiles_y {
            for x in 0..self.tiles_x {
                let (x1, y1) = (clamp(x + 1, self.tiles_x), clamp(y + 1, self.tiles_y));
                floors.push(
                    threshold(x, y)
                        .min(threshold(x1, y))
                        .min(threshold(x, y1))
                        .min(threshold(x1, y1)),
                );
            }
        }

        DetectionFloor {
            floors,
            tiles_x: self.tiles_x,
            tiles_y: self.tiles_y,
            inverse_tile_size: self.inverse_tile_size,
        }
    }

    /// The noise alone. Kept beside [`BackgroundMap::at`] so the pair is
    /// complete; detection asks for both at once through [`BackgroundMap::sample`].
    #[allow(dead_code)]
    #[inline]
    pub fn sigma_at(&self, x: u32, y: u32) -> f64 {
        self.sample(x, y).sigma
    }
}

/// Per tile, the least a pixel must read to possibly count as a detection.
///
/// See [`BackgroundMap::detection_floor`].
pub struct DetectionFloor {
    floors: Vec<f64>,
    tiles_x: u32,
    tiles_y: u32,
    inverse_tile_size: f64,
}

impl DetectionFloor {
    /// Whether a pixel reading `value` could be a detection at all.
    #[inline]
    pub fn could_detect(&self, x: u32, y: u32, value: f64) -> bool {
        let tx = ((f64::from(x) * self.inverse_tile_size) as u32).min(self.tiles_x - 1);
        let ty = ((f64::from(y) * self.inverse_tile_size) as u32).min(self.tiles_y - 1);
        value >= self.floors[(ty * self.tiles_x + tx) as usize]
    }
}

/// The median of `samples` and the median of their absolute deviations from it.
///
/// Both by selection rather than by sorting: each is one partition pass over
/// the tile, which is what made this the cheaper half of the background map
/// rather than most of it. The order of `samples` is not preserved.
fn median_and_mad(samples: &mut [f64]) -> (f64, f64) {
    let median = select_median(samples);
    for sample in samples.iter_mut() {
        *sample = (*sample - median).abs();
    }
    (median, select_median(samples))
}

/// The median by partial ordering, averaging the middle pair of an even count.
fn select_median(samples: &mut [f64]) -> f64 {
    let n = samples.len();
    if n == 0 {
        return 0.0;
    }
    let (below, upper, _) = samples.select_nth_unstable_by(n / 2, f64::total_cmp);
    let upper = *upper;
    if n % 2 == 1 {
        return upper;
    }
    let lower = below.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    0.5 * (lower + upper)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_floor_never_dismisses_a_pixel_the_interpolation_would_keep() {
        // Tiles with wildly different sky and noise, so the interpolation
        // varies across each tile.
        let tiles: Vec<BackgroundTile> = (0..12)
            .map(|i| BackgroundTile {
                bg: 0.1 * (i % 4) as f64,
                sigma: 0.01 + 0.005 * (i / 4) as f64,
            })
            .collect();
        let map = BackgroundMap {
            tiles,
            tiles_x: 4,
            tiles_y: 3,
            inverse_tile_size: 1.0 / 16.0,
        };
        let floor = map.detection_floor(15.0);

        for y in 0..48 {
            for x in 0..64 {
                let sample = map.sample(x, y);
                let threshold = sample.bg + 15.0 * sample.sigma.max(1e-6);
                // A pixel exactly at the interpolated threshold must survive
                // the floor; one well below it need not.
                assert!(floor.could_detect(x, y, threshold), "({x}, {y})");
            }
        }
    }

    #[test]
    fn median_and_mad_match_the_definitions() {
        let mut odd = [5.0, 1.0, 9.0, 3.0, 7.0];
        assert_eq!(median_and_mad(&mut odd), (5.0, 2.0));

        let mut even = [4.0, 1.0, 3.0, 2.0];
        let (median, mad) = median_and_mad(&mut even);
        assert_eq!(median, 2.5);
        assert_eq!(mad, 1.0);

        assert_eq!(median_and_mad(&mut []), (0.0, 0.0));
    }
}
