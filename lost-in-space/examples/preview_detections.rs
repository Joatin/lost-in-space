//! Draws detected stars over the raw frame, so detection can be eyeballed.
//!
//! ```text
//! cargo run --release --features fits --example preview_detections -- <frame.fit> <out.png> [x y size]
//! ```

use std::path::Path;

use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::ImageHDU;
use image::{Rgb, RgbImage};
use imageproc::drawing::draw_hollow_circle_mut;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let frame = args.next().expect("frame path");
    let out = args.next().expect("output png");
    let crop_x: u32 = args.next().map_or(0, |v| v.parse().unwrap());
    let crop_y: u32 = args.next().map_or(0, |v| v.parse().unwrap());
    let size: u32 = args.next().map_or(600, |v| v.parse().unwrap());

    let fits = FsFits::open(Path::new(&frame)).unwrap();
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;

    let raw = fits
        .primary_hdu()
        .read_image(0)
        .unwrap()
        .unwrap()
        .normalized();

    println!(
        "{} detections over {}x{}",
        detected.centroids.len(),
        raw.width(),
        raw.height()
    );

    // Stretch from the crop's own statistics: a raw sub frame is almost
    // entirely sky, so a fixed curve either crushes it to black or blows it out.
    let mut values: Vec<f64> = Vec::new();
    for y in 0..size {
        for x in 0..size {
            let (sx, sy) = (crop_x + x, crop_y + y);
            if sx < raw.width() && sy < raw.height() {
                values.push(raw.get_pixel(sx, sy)[0]);
            }
        }
    }
    values.sort_by(f64::total_cmp);
    let black = values[values.len() / 2];
    let white = values[values.len() * 999 / 1000];
    println!("crop levels: black {black:.5}, white {white:.5}");
    let span = (white - black).max(1e-9);

    let mut canvas = RgbImage::new(size, size);
    for y in 0..size {
        for x in 0..size {
            let (sx, sy) = (crop_x + x, crop_y + y);
            if sx >= raw.width() || sy >= raw.height() {
                continue;
            }
            let value = (raw.get_pixel(sx, sy)[0] - black) / span;
            let stretched = (value.max(0.0).sqrt() * 255.0).clamp(0.0, 255.0) as u8;
            canvas.put_pixel(x, y, Rgb([stretched, stretched, stretched]));
        }
    }

    let mut drawn = 0;
    for centroid in &detected.centroids {
        let x = centroid.position.x - f64::from(crop_x);
        let y = centroid.position.y - f64::from(crop_y);
        if x < 0.0 || y < 0.0 || x >= f64::from(size) || y >= f64::from(size) {
            continue;
        }
        let r = (size as i32 / 60).max(4);
        draw_hollow_circle_mut(&mut canvas, (x as i32, y as i32), r, Rgb([255, 40, 40]));
        drawn += 1;
    }

    println!("{drawn} detections inside the crop");
    canvas.save(&out).unwrap();
    Ok(())
}
