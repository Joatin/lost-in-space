//! Times a relative solve, separately from the detection that feeds it.
//!
//! Detection dominates the wall clock and has nothing to do with the matcher,
//! so timing the two together hides whatever the matcher actually costs. This
//! detects once and then solves repeatedly, reporting the median.
//!
//! ```text
//! cargo run --release --features fits --example time_relative -- <a.fit> <b.fit> [runs]
//! ```
//!
//! A matching pair and an unrelated pair are worth timing separately: the first
//! stops at the quad that works, the second only after every quad has failed,
//! which is the worst case the matcher has.

use std::time::Instant;

use fits_io::Fits;
use fits_io::fs::FsFits;
use lost_in_space::plate_solve_relative;
use lost_in_space::quad::generate_quads_from_detected_stars;
use lost_in_space::star::detect_stars_from_fits_image_hdu;

fn main() -> lost_in_space::Result<()> {
    let mut args = std::env::args().skip(1);
    let first = args.next().expect("a frame to match against");
    let second = args.next().expect("a frame to match");
    let runs: usize = args.next().map_or(25, |runs| runs.parse().unwrap());

    let mut plates = Vec::new();
    for path in [&first, &second] {
        let fits = FsFits::open(path.as_ref()).unwrap();
        let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
        println!("{path}: {} stars", detected.centroids.len());
        plates.push(generate_quads_from_detected_stars(detected)?);
    }

    let mut timings: Vec<f64> = Vec::with_capacity(runs);
    let mut answer = None;
    for _ in 0..runs {
        let start = Instant::now();
        let relative = plate_solve_relative(&plates, None);
        timings.push(start.elapsed().as_secs_f64() * 1000.0);
        answer = relative[1].clone();
    }
    timings.sort_by(f64::total_cmp);

    let Some(relative) = answer else {
        println!(
            "refused: median {:.3} ms, best {:.3} ms, worst {:.3} ms over {runs} runs",
            timings[runs / 2],
            timings[0],
            timings[runs - 1],
        );
        return Ok(());
    };

    println!(
        "matched: median {:.3} ms, best {:.3} ms, worst {:.3} ms over {runs} runs",
        timings[runs / 2],
        timings[0],
        timings[runs - 1],
    );
    println!(
        "  scale {:.10}  translate ({:.6}, {:.6})  sin_t {:.10}",
        relative.transform.scale,
        relative.transform.translate_x,
        relative.transform.translate_y,
        relative.transform.sin_t,
    );

    // What the transform is actually for. Fitting it on fewer stars is only
    // worth doing if it still lands the rest of the frame on top of the other
    // one, so measure that over *every* star rather than over the ones the fit
    // was given -- which would be marking its own work.
    let (matched, rms) = registration(&plates[0], &plates[1], &relative.transform);
    println!("  registers {matched} stars at {rms:.4} px rms, over the whole frame");
    Ok(())
}

/// How well a transform lands one frame's stars on the other's.
///
/// Every star of `from`, mapped and paired with the nearest in `to`; pairs
/// further apart than a couple of pixels are taken to be stars the other frame
/// did not detect rather than a registration error.
fn registration(
    from: &lost_in_space::quad::UnresolvedPlate,
    to: &lost_in_space::quad::UnresolvedPlate,
    transform: &lost_in_space::quad::Transform,
) -> (usize, f64) {
    use kiddo::{ImmutableKdTree, SquaredEuclidean};

    const PAIRED_WITHIN: f64 = 2.0;

    let points: Vec<[f64; 2]> = to
        .centroids
        .iter()
        .map(|centroid| [centroid.position.x, centroid.position.y])
        .collect();
    let tree = ImmutableKdTree::new_from_slice(&points);

    let mut matched = 0;
    let mut squared = 0.0;
    for centroid in &from.centroids {
        let mapped = transform.apply_centroid(centroid);
        let nearest = tree.nearest_one::<SquaredEuclidean>(&[mapped.x, mapped.y]);
        if nearest.distance <= PAIRED_WITHIN * PAIRED_WITHIN {
            matched += 1;
            squared += nearest.distance;
        }
    }

    let rms = if matched > 0 {
        (squared / matched as f64).sqrt()
    } else {
        f64::INFINITY
    };
    (matched, rms)
}
