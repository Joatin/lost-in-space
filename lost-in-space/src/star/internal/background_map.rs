use crate::star::internal::background_tile::BackgroundTile;
use crate::star::internal::is_green::IsGreen;
use image::{ImageBuffer, Luma};
use medians::Medianf64;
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
    pub fn build_from_bayer<T: IsGreen + Send + Sync>(
        image: &ImageBuffer<Luma<f64>, Vec<f64>>,
        tile_size: u32,
        saturation: f64,
        pattern: Option<T>,
    ) -> Self {
        let height = image.height();
        let width = image.width();

        let tiles_x = (width + tile_size - 1) / tile_size;
        let tiles_y = (height + tile_size - 1) / tile_size;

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
                    for x in x0..x1 {
                        if let Some(pattern) = &pattern {
                            if !pattern.is_green(x, y) {
                                continue;
                            }
                        }

                        let v = image.get_pixel(x, y)[0];
                        if v >= saturation {
                            continue;
                        }
                        samples.push(v);
                    }
                }

                if samples.len() < 10 {
                    return BackgroundTile::ZERO;
                }

                let bg = samples.as_slice().medf_unchecked();
                let m = samples.as_slice().madf(bg);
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

    /// The noise alone. Kept beside [`BackgroundMap::at`] so the pair is
    /// complete; detection asks for both at once through [`BackgroundMap::sample`].
    #[allow(dead_code)]
    #[inline]
    pub fn sigma_at(&self, x: u32, y: u32) -> f64 {
        self.sample(x, y).sigma
    }
}
