//! Diagnoses a blind solve by first establishing the truth another way.
//!
//! The frame headers give the pointing and the optics but not the roll angle,
//! so this scans roll and parity, scoring each against the catalogue. Whatever
//! wins is the true orientation, and from there every stage of the solver can
//! be checked against a known answer: how well the catalogue matches the
//! detections, how many indexed quads fall in the field, and whether the image
//! reproduces their codes.

use std::path::Path;

use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::HDU;
use kiddo::{ImmutableKdTree, SquaredEuclidean};
use lost_in_space::index::{QuadCode, SkyIndex};
use lost_in_space::solve::{ImageQuadOptions, Wcs, build_image_quads};
use lost_in_space::star::detect_stars_from_fits_image_hdu;
use rayon::prelude::*;

fn main() -> lost_in_space::Result<()> {
    let index_dir = std::env::args()
        .nth(1)
        .expect("usage: diagnose_solve <index-dir> <frame>");
    let frame = std::env::args()
        .nth(2)
        .expect("usage: diagnose_solve <index-dir> <frame>");

    let index = SkyIndex::open(Path::new(&index_dir))?;
    let fits = FsFits::open(Path::new(&frame)).unwrap();
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;

    let header = fits.primary_hdu().header();
    let ra = header.ra().unwrap().to_radians();
    let dec = header.dec().unwrap().to_radians();
    let scale = (206.264_806 * header.pixel_size_x_with_binning_in_microns().unwrap()
        / header.focal_length().unwrap()
        / 3600.0)
        .to_radians();

    let width = f64::from(detected.image_width);
    let height = f64::from(detected.image_height);
    let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];

    let star_header = index.stars().header();
    println!(
        "index: {} stars, magnitudes {:.2} to {:.2}",
        index.stars().len(),
        star_header.mag_min,
        star_header.mag_max
    );
    println!("frame {frame}");
    println!(
        "  {} centroids, {:.4}\"/px nominal",
        detected.centroids.len(),
        scale.to_degrees() * 3600.0
    );

    {
        let mut fwhm: Vec<f64> = detected.centroids.iter().map(|c| c.fwhm).collect();
        let mut flux: Vec<f64> = detected.centroids.iter().map(|c| c.flux).collect();
        fwhm.sort_by(f64::total_cmp);
        flux.sort_by(f64::total_cmp);
        let pick = |v: &Vec<f64>, q: f64| v[((v.len() - 1) as f64 * q) as usize];
        println!(
            "  fwhm px  p10 {:.2}  p50 {:.2}  p90 {:.2}   flux  p10 {:.3}  p50 {:.3}  p90 {:.3}",
            pick(&fwhm, 0.1),
            pick(&fwhm, 0.5),
            pick(&fwhm, 0.9),
            pick(&flux, 0.1),
            pick(&flux, 0.5),
            pick(&flux, 0.9),
        );

        // Detections crowding each other are one star counted many times.
        let points: Vec<[f64; 2]> = detected
            .centroids
            .iter()
            .map(|c| [c.position.x, c.position.y])
            .collect();
        let t = ImmutableKdTree::new_from_slice(&points);
        let crowded = points
            .iter()
            .filter(|p| {
                t.nearest_n::<SquaredEuclidean>(p, std::num::NonZero::new(2).unwrap())
                    .get(1)
                    .is_some_and(|n| n.distance < 100.0)
            })
            .count();
        println!(
            "  {crowded} of {} detections have another within 10 px",
            points.len()
        );
    }

    let pixels: Vec<[f64; 2]> = detected
        .centroids
        .iter()
        .map(|c| [c.position.x, c.position.y])
        .collect();
    let tree = ImmutableKdTree::new_from_slice(&pixels);

    // Does the image match the catalogue *at all*? The mount's pointing is only
    // good to a few arcminutes, which at this plate scale is hundreds of
    // pixels -- far beyond any match radius -- so a search that trusts it can
    // fail even when the catalogue is right. This instead votes on the offset:
    // for each roll, every (detection, catalogue star) pair within reach casts
    // a vote for the shift that would align them. A real match makes hundreds
    // of pairs agree on one shift, and the peak stands far above the noise
    // regardless of how far off the pointing was.
    const BIN: f64 = 30.0;
    const REACH: f64 = 900.0;
    let bins = (2.0 * REACH / BIN) as usize + 1;

    // The roll step has to be fine enough that one step moves a star at the
    // edge of the field by less than a bin; otherwise the votes from opposite
    // corners land in different bins and the peak is smeared away. That is what
    // a whole degree of step does here, and it is why a coarse scan sees
    // nothing even when the field is a perfect match.
    let corner_radius = (width * width + height * height).sqrt() / 2.0;
    let roll_step = BIN / corner_radius / 2.0;
    let roll_steps = (std::f64::consts::TAU / roll_step).ceil() as usize;
    println!(
        "  voting over {roll_steps} roll steps of {:.3}deg",
        roll_step.to_degrees()
    );

    let bright: Vec<[f64; 2]> = {
        let mut sorted: Vec<&lost_in_space::primitives::Centroid> =
            detected.centroids.iter().collect();
        sorted.sort_by(|a, b| b.flux.total_cmp(&a.flux));
        sorted
            .iter()
            .take(300)
            .map(|c| [c.position.x, c.position.y])
            .collect()
    };

    let trials: Vec<(bool, usize)> = [false, true]
        .into_iter()
        .flat_map(|parity| (0..roll_steps).map(move |step| (parity, step)))
        .collect();

    let best = trials
        .par_iter()
        .filter_map(|(parity, step)| {
            let roll = *step as f64 * roll_step;
            let wcs = camera(centre, roll, scale, *parity, width / 2.0, height / 2.0)?;

            let projected: Vec<(f64, f64)> = index
                .stars()
                .stars_within(
                    wcs.pixel_to_sky(width / 2.0, height / 2.0),
                    wcs.field_radius(width, height) * 1.4,
                )
                .into_iter()
                .filter_map(|(_, star)| wcs.sky_to_pixel(star.xyz()))
                .collect();

            let mut votes = vec![0u32; bins * bins];
            let mut total = 0u64;
            for [dx, dy] in &bright {
                for (px, py) in &projected {
                    let offset_x = dx - px;
                    let offset_y = dy - py;
                    if offset_x.abs() > REACH || offset_y.abs() > REACH {
                        continue;
                    }
                    let bx = ((offset_x + REACH) / BIN) as usize;
                    let by = ((offset_y + REACH) / BIN) as usize;
                    votes[by * bins + bx] += 1;
                    total += 1;
                }
            }

            let (peak_at, peak) = votes.iter().enumerate().max_by_key(|(_, c)| **c)?;
            let mean = total as f64 / (bins * bins) as f64;
            let shift_x = (peak_at % bins) as f64 * BIN - REACH;
            let shift_y = (peak_at / bins) as f64 * BIN - REACH;

            Some((
                (*peak as f64 / mean.max(1e-9) * 1000.0) as u64,
                roll,
                *parity,
                *peak,
                mean,
                shift_x,
                shift_y,
            ))
        })
        .max_by_key(|entry| entry.0);

    let Some((_, roll, parity, peak, mean, shift_x, shift_y)) = best else {
        println!("  no votes at all");
        return Ok(());
    };
    println!(
        "  best vote: roll {:.2}deg parity {parity} -> peak {peak} votes at shift \
         ({shift_x:.0}, {shift_y:.0}) px, {:.1}x the {mean:.1} expected per bin",
        roll.to_degrees(),
        peak as f64 / mean.max(1e-9),
    );

    // The vote says the catalogue lines up when shifted by this much, so anchor
    // the tangent point at the pixel that shift puts the mount's position at,
    // then refine from there.
    let Some(seed) = camera(
        centre,
        roll,
        scale,
        parity,
        width / 2.0 + shift_x,
        height / 2.0 + shift_y,
    ) else {
        return Ok(());
    };

    let mut wcs = seed;
    for radius in [BIN, BIN, 20.0, 10.0, 5.0] {
        let pairs = matched_pairs(&index, &wcs, &tree, &pixels, width, height, radius);
        println!("    refine at {radius:.0} px: {} pairs", pairs.len());
        if pairs.len() < 6 {
            break;
        }
        let Some(refined) = Wcs::fit_at_pixel(&pairs, width / 2.0, height / 2.0) else {
            break;
        };
        wcs = refined;
    }

    let hits = count_matches(&index, &wcs, &tree, width, height, 5.0);
    let (solved_ra, solved_dec) =
        realpix::vec_to_lonlat(wcs.pixel_to_sky(width / 2.0, height / 2.0));
    println!(
        "  after refinement: {hits} matches within 5 px, centre {:.4} {:.4} (mount said {:.4} \
         {:.4}), {:.4}\"/px, roll {:.2}deg, mirrored {}",
        solved_ra.to_degrees(),
        solved_dec.to_degrees(),
        ra.to_degrees(),
        dec.to_degrees(),
        wcs.pixel_scale().to_degrees() * 3600.0,
        wcs.roll().to_degrees(),
        wcs.is_mirrored(),
    );

    {
        let field_centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
        let field_radius = wcs.field_radius(width, height);
        let in_field = index.stars().stars_within(field_centre, field_radius).len();
        println!(
            "  {in_field} catalogue stars within the field radius, {} detections in the frame",
            pixels.len()
        );
    }

    if hits < 20 {
        println!("  the catalogue does not match this image at all; stopping here");
        return Ok(());
    }

    // How many indexed quads actually fall inside this field?
    let radius = wcs.field_radius(width, height);
    let stars = index.stars().stars();
    println!("  field radius {:.3}deg", radius.to_degrees());

    for layer in index.layers() {
        let mut in_field = 0;
        let mut all_detected = 0;
        let mut reproduced = 0;
        let mut worst_code: f64 = 0.0;

        for rows in layer.stars() {
            let positions = rows.map(|row| stars[row as usize].xyz());
            let projected: Vec<Option<(f64, f64)>> =
                positions.iter().map(|p| wcs.sky_to_pixel(*p)).collect();

            if !projected
                .iter()
                .all(|p| p.is_some_and(|(x, y)| x >= 0.0 && y >= 0.0 && x < width && y < height))
            {
                continue;
            }
            in_field += 1;

            // Are all four of this quad's stars actually detected?
            let mut image_points = [[0.0f64; 2]; 4];
            let mut matched = true;
            for (slot, projection) in projected.iter().enumerate() {
                let (x, y) = projection.unwrap();
                let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
                if nearest.distance > 64.0 {
                    matched = false;
                    break;
                }
                image_points[slot] = pixels[nearest.item as usize];
            }
            if !matched {
                continue;
            }
            all_detected += 1;

            // Does the image reproduce the stored code?
            let stored = layer.codes()[layer.stars().iter().position(|s| s == rows).unwrap()];
            if let Some(code) = QuadCode::from_points(&image_points) {
                let error = code
                    .probes(0.02)
                    .iter()
                    .map(|probe| {
                        probe
                            .values
                            .iter()
                            .zip(&stored)
                            .map(|(a, b)| f64::from((a - b).abs()))
                            .fold(0.0, f64::max)
                    })
                    .fold(f64::MAX, f64::min);
                if error < 0.02 {
                    reproduced += 1;
                    worst_code = worst_code.max(error);
                }
            }
        }

        println!(
            "  layer d{}: {in_field} quads in field, {all_detected} with all 4 stars detected, \
             {reproduced} reproduced by the image (worst code error {worst_code:.5})",
            layer.depth()
        );
    }

    // Trace one findable quad through the image pipeline: rank, thinning,
    // cell assignment, baseline window. Sweeping parameters said "no" without
    // saying why; this says why.
    {
        let mut all_flux: Vec<(f64, [f64; 2])> = detected
            .centroids
            .iter()
            .map(|c| (c.flux, [c.position.x, c.position.y]))
            .collect();
        all_flux.sort_by(|a, b| b.0.total_cmp(&a.0));
        let ordered: Vec<[f64; 2]> = all_flux.iter().map(|(_, p)| *p).collect();

        let mut traced = 0;
        for layer in index.layers() {
            for rows in layer.stars() {
                if traced >= 3 {
                    break;
                }
                let positions = rows.map(|row| stars[row as usize].xyz());
                let projected: Vec<Option<(f64, f64)>> =
                    positions.iter().map(|p| wcs.sky_to_pixel(*p)).collect();
                if !projected.iter().all(|p| {
                    p.is_some_and(|(x, y)| x >= 0.0 && y >= 0.0 && x < width && y < height)
                }) {
                    continue;
                }
                let mut points = [[0.0f64; 2]; 4];
                let mut ok = true;
                for (slot, p) in projected.iter().enumerate() {
                    let (x, y) = p.unwrap();
                    let n = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
                    if n.distance > 25.0 {
                        ok = false;
                        break;
                    }
                    points[slot] = pixels[n.item as usize];
                }
                if !ok {
                    continue;
                }
                traced += 1;

                let ranks: Vec<usize> = points
                    .iter()
                    .map(|p| ordered.iter().position(|q| q == p).unwrap_or(usize::MAX))
                    .collect();

                // Widest pair and its length.
                let (mut best, mut best_d) = ((0, 1), 0.0f64);
                for i in 0..4 {
                    for j in i + 1..4 {
                        let d = (points[i][0] - points[j][0]).hypot(points[i][1] - points[j][1]);
                        if d > best_d {
                            best_d = d;
                            best = (i, j);
                        }
                    }
                }

                println!(
                    "\n  trace: flux ranks {:?} of {}, widest pair {:?} at {:.0} px",
                    ranks,
                    ordered.len(),
                    best,
                    best_d
                );

                // At each scale, does the thinning keep all four?
                let diagonal = width.hypot(height);
                let mut cell_size = ImageQuadOptions::default().largest_cell * diagonal;
                for scale in 0..ImageQuadOptions::default().scales {
                    let sub = cell_size / 2.0;
                    let per_subcell = ImageQuadOptions::default().stars_per_subcell;
                    let kept: Vec<bool> = points
                        .iter()
                        .map(|p| {
                            // Rank of this star within its own sub-cell.
                            let (cx, cy) = ((p[0] / sub) as i64, (p[1] / sub) as i64);
                            let rank = ordered
                                .iter()
                                .take_while(|q| *q != p)
                                .filter(|q| (q[0] / sub) as i64 == cx && (q[1] / sub) as i64 == cy)
                                .count();
                            rank < per_subcell
                        })
                        .collect();
                    let in_window = best_d >= cell_size / 2.0 && best_d <= cell_size;
                    println!(
                        "    scale {scale} (cell {cell_size:.0} px): baseline in window {in_window}, \
kept by thinning {kept:?}"
                    );
                    cell_size /= 2.0;
                }
            }
        }
    }

    // Sweep the enumeration bounds to find what it actually takes for the image
    // to propose the quads the index holds. Guessing at these one at a time
    // wasted a lot of effort; measuring the whole surface answers it.
    println!("\n  enumeration sweep (findable quads the image actually proposes):");
    println!(
        "    {:>10} {:>10} {:>10} {:>12} {:>10} {:>10}",
        "per-subcell", "inner", "partners", "quads", "selected", "enumerated"
    );

    for stars_per_subcell in [12usize, 24, 48] {
        for inner_candidates in [8usize, 16, 32] {
            for partners_per_star in [16usize, 64] {
                let options = ImageQuadOptions {
                    stars_per_subcell,
                    inner_candidates,
                    partners_per_star,
                    anchors_per_cell: 64,
                    max_quads_per_cell: 200_000,
                    max_quads: 8_000_000,
                    ..Default::default()
                };

                let quads = build_image_quads(
                    &detected.centroids,
                    detected.image_width,
                    detected.image_height,
                    &options,
                );
                let (selected_count, enumerated) =
                    score(&index, &wcs, &tree, &pixels, width, height, stars, &quads);

                println!(
                    "    {stars_per_subcell:>10} {inner_candidates:>10} {partners_per_star:>10} \
{:>12} {selected_count:>10} {enumerated:>10}",
                    quads.len()
                );
            }
        }
    }

    Ok(())
}

/// How many findable quads the image both selected and actually enumerated.
#[allow(clippy::too_many_arguments)]
fn score(
    index: &SkyIndex,
    wcs: &Wcs,
    tree: &ImmutableKdTree<f64, 2>,
    pixels: &[[f64; 2]],
    width: f64,
    height: f64,
    stars: &[lost_in_space::index::Star],
    quads: &[lost_in_space::solve::ImageQuad],
) -> (usize, usize) {
    let generated: std::collections::HashSet<[u64; 4]> = quads
        .iter()
        .map(|quad| {
            let mut key = quad.pixels.map(key_of);
            key.sort_unstable();
            key
        })
        .collect();

    let mut selected_count = 0;
    let mut enumerated = 0;

    for layer in index.layers() {
        for rows in layer.stars() {
            let positions = rows.map(|row| stars[row as usize].xyz());
            let projected: Vec<Option<(f64, f64)>> =
                positions.iter().map(|p| wcs.sky_to_pixel(*p)).collect();
            if !projected
                .iter()
                .all(|p| p.is_some_and(|(x, y)| x >= 0.0 && y >= 0.0 && x < width && y < height))
            {
                continue;
            }

            let mut image_points = [[0.0f64; 2]; 4];
            let mut detected_all = true;
            for (slot, projection) in projected.iter().enumerate() {
                let (x, y) = projection.unwrap();
                let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
                if nearest.distance > 25.0 {
                    detected_all = false;
                    break;
                }
                image_points[slot] = pixels[nearest.item as usize];
            }
            if !detected_all {
                continue;
            }
            selected_count += 1;

            let mut key = image_points.map(key_of);
            key.sort_unstable();
            if generated.contains(&key) {
                enumerated += 1;
            }
        }
    }

    (selected_count, enumerated)
}

fn key_of([x, y]: [f64; 2]) -> u64 {
    ((x * 4.0) as u64) << 20 | (y * 4.0) as u64
}

fn camera(
    centre: [f64; 3],
    roll: f64,
    scale: f64,
    mirrored: bool,
    ref_x: f64,
    ref_y: f64,
) -> Option<Wcs> {
    let (sin, cos) = roll.sin_cos();
    let flip = if mirrored { -1.0 } else { 1.0 };
    let a = [scale * cos, -scale * sin];
    let b = [flip * scale * sin, flip * scale * cos];
    Wcs::new(
        centre,
        [a[0], a[1], -(a[0] * ref_x + a[1] * ref_y)],
        [b[0], b[1], -(b[0] * ref_x + b[1] * ref_y)],
    )
}

/// Matched (pixel, direction) pairs under a given WCS.
fn matched_pairs(
    index: &SkyIndex,
    wcs: &Wcs,
    tree: &ImmutableKdTree<f64, 2>,
    pixels: &[[f64; 2]],
    width: f64,
    height: f64,
    radius_pixels: f64,
) -> Vec<(f64, f64, [f64; 3])> {
    let centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
    let radius = wcs.field_radius(width, height);
    let mut pairs = Vec::new();
    for (_, star) in index.stars().stars_within(centre, radius) {
        let Some((x, y)) = wcs.sky_to_pixel(star.xyz()) else {
            continue;
        };
        if x < 0.0 || y < 0.0 || x >= width || y >= height {
            continue;
        }
        let nearest = tree.nearest_one::<SquaredEuclidean>(&[x, y]);
        if nearest.distance <= radius_pixels * radius_pixels {
            let matched = pixels[nearest.item as usize];
            pairs.push((matched[0], matched[1], star.xyz()));
        }
    }
    pairs
}

fn count_matches(
    index: &SkyIndex,
    wcs: &Wcs,
    tree: &ImmutableKdTree<f64, 2>,
    width: f64,
    height: f64,
    radius_pixels: f64,
) -> usize {
    let centre = wcs.pixel_to_sky(width / 2.0, height / 2.0);
    let radius = wcs.field_radius(width, height);
    index
        .stars()
        .stars_within(centre, radius)
        .into_iter()
        .filter(|(_, star)| {
            wcs.sky_to_pixel(star.xyz()).is_some_and(|(x, y)| {
                x >= 0.0
                    && y >= 0.0
                    && x < width
                    && y < height
                    && tree.nearest_one::<SquaredEuclidean>(&[x, y]).distance
                        <= radius_pixels * radius_pixels
            })
        })
        .count()
}
