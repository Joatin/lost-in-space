//! Reading a frame's pixels without first copying the frame.
//!
//! Detection used to begin by expanding every frame into an `f64` image: on a
//! 33-megapixel exposure that is a quarter of a gigabyte written and then read
//! back by each pass, and it measured 85 ms before a single star was looked
//! at. Every pass here reads each pixel a handful of times at most, so the
//! conversion is done at the point of use instead and the sensor's own buffer
//! is what the passes walk.

use image::{ImageBuffer, Luma};

/// A frame whose pixels read as normalised values, `0.0` for black and `1.0`
/// for the sensor's full scale.
pub trait Frame: Sync {
    /// Width in pixels.
    fn width(&self) -> u32;
    /// Height in pixels.
    fn height(&self) -> u32;
    /// The normalised value of a pixel inside the frame.
    fn get(&self, x: u32, y: u32) -> f64;
}

impl Frame for ImageBuffer<Luma<f64>, Vec<f64>> {
    #[inline]
    fn width(&self) -> u32 {
        ImageBuffer::width(self)
    }

    #[inline]
    fn height(&self) -> u32 {
        ImageBuffer::height(self)
    }

    #[inline]
    fn get(&self, x: u32, y: u32) -> f64 {
        self.as_raw()[(y * ImageBuffer::width(self) + x) as usize]
    }
}

impl Frame for ImageBuffer<Luma<f32>, Vec<f32>> {
    #[inline]
    fn width(&self) -> u32 {
        ImageBuffer::width(self)
    }

    #[inline]
    fn height(&self) -> u32 {
        ImageBuffer::height(self)
    }

    #[inline]
    fn get(&self, x: u32, y: u32) -> f64 {
        f64::from(self.as_raw()[(y * ImageBuffer::width(self) + x) as usize])
    }
}

/// A FITS image plane in whatever type its `BITPIX` called for, normalised as
/// it is read.
#[cfg(feature = "fits")]
pub struct FitsFrame<'a, T: image::Primitive> {
    raw: &'a [T],
    width: u32,
    height: u32,
    normalizer: fits_io::image::Normalizer,
}

#[cfg(feature = "fits")]
impl<'a, T: image::Primitive + Sync> FitsFrame<'a, T> {
    pub fn new(data: &'a fits_io::image::ImageData<T>) -> Self {
        Self {
            raw: data.raw(),
            width: data.width(),
            height: data.height(),
            normalizer: data.normalizer(),
        }
    }
}

#[cfg(feature = "fits")]
impl<T: image::Primitive + Sync> Frame for FitsFrame<'_, T> {
    #[inline]
    fn width(&self) -> u32 {
        self.width
    }

    #[inline]
    fn height(&self) -> u32 {
        self.height
    }

    #[inline]
    fn get(&self, x: u32, y: u32) -> f64 {
        let raw = self.raw[(y * self.width + x) as usize];
        self.normalizer.normalize(raw.to_f64().unwrap_or(0.0))
    }
}
