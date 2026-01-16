use crate::star::internal::background_tile::BackgroundTile;
#[cfg(feature = "fits")]
use crate::star::internal::is_green::IsGreen;
use image::{ImageBuffer, Luma};
use medians::Medianf64;
use rayon::iter::{IntoParallelIterator, ParallelIterator};

pub struct BackgroundMap {
    background_image: ImageBuffer<Luma<f64>, Vec<f64>>,
    sigma_image: ImageBuffer<Luma<f64>, Vec<f64>>,
}

impl BackgroundMap {
    #[cfg(feature = "fits")]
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

        let mut background_image: ImageBuffer<Luma<f64>, Vec<_>> = ImageBuffer::new(width, height);
        let mut sigma_image: ImageBuffer<Luma<f64>, Vec<_>> = ImageBuffer::new(width, height);

        background_image
            .par_enumerate_pixels_mut()
            .for_each(|(x, y, pixel)| {
                let tile = Self::background_at(x, y, tile_size, tiles_x, tiles_y, &tiles);
                pixel[0] = tile.bg;
            });

        sigma_image
            .par_enumerate_pixels_mut()
            .for_each(|(x, y, pixel)| {
                let tile = Self::background_at(x, y, tile_size, tiles_x, tiles_y, &tiles);
                pixel[0] = tile.sigma;
            });

        Self {
            background_image,
            sigma_image,
        }
    }

    fn background_at(
        x: u32,
        y: u32,
        tile_size: u32,
        tiles_x: u32,
        tiles_y: u32,
        tiles: &[BackgroundTile],
    ) -> BackgroundTile {
        let fx = x as f64 / tile_size as f64;
        let fy = y as f64 / tile_size as f64;

        let tx = fx.floor() as isize;
        let ty = fy.floor() as isize;

        let dx = fx - tx as f64;
        let dy = fy - ty as f64;

        let clamp = |v: isize, max| v.max(0).min(max - 1);

        let x0 = clamp(tx, tiles_x as isize) as u32;
        let y0 = clamp(ty, tiles_y as isize) as u32;
        let x1 = clamp(tx + 1, tiles_x as isize) as u32;
        let y1 = clamp(ty + 1, tiles_y as isize) as u32;

        let t00 = tiles[(y0 * tiles_x + x0) as usize];
        let t10 = tiles[(y0 * tiles_x + x1) as usize];
        let t01 = tiles[(y1 * tiles_x + x0) as usize];
        let t11 = tiles[(y1 * tiles_x + x1) as usize];

        let lerp = |a, b, w| a * (1.0 - w) + b * w;

        let bg0 = lerp(t00.bg, t10.bg, dx);
        let bg1 = lerp(t01.bg, t11.bg, dx);
        let sigma0 = lerp(t00.sigma, t10.sigma, dx);
        let sigma1 = lerp(t01.sigma, t11.sigma, dx);

        BackgroundTile {
            bg: lerp(bg0, bg1, dy),
            sigma: lerp(sigma0, sigma1, dy),
        }
    }

    #[inline]
    pub fn at(&self, x: u32, y: u32) -> f64 {
        self.background_image.get_pixel(x, y)[0]
    }

    #[inline]
    pub fn sigma_at(&self, x: u32, y: u32) -> f64 {
        self.sigma_image.get_pixel(x, y)[0]
    }
}
