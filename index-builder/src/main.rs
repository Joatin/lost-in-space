//! Builds a lost-in-space sky index from a star catalogue.
//!
//! The catalogue is normally a directory of gzipped CSV chunks as produced by
//! `tools/fetch_gaia.py`; the Gaia FITS asset is accepted as well, though it
//! carries no proper motions.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Parser;
use flate2::read::GzDecoder;
use indicatif::{MultiProgress, ProgressBar, ProgressStyle};
use indicatif_log_bridge::LogWrapper;
use lost_in_space::index::{
    IndexOptions, LayerOptions, RawStar, SkyIndex, StarTableOptions, build_index, plan_depths,
};
use rayon::prelude::*;
use simplelog::{ColorChoice, Config, LevelFilter, TermLogger, TerminalMode};

/// Julian year Gaia DR3 positions refer to.
const GAIA_DR3_EPOCH: f64 = 2016.0;

#[derive(Parser, Debug)]
#[command(about, long_about = None)]
struct Args {
    /// Directory of gzipped CSV chunks from `tools/fetch_gaia.py`.
    #[arg(long, group = "source")]
    catalogue: Option<PathBuf>,

    /// Gaia FITS binary table, as an alternative to `--catalogue`.
    #[arg(long, group = "source")]
    fits: Option<PathBuf>,

    /// Directory to write the index into.
    #[arg(long, short)]
    out: PathBuf,

    /// HEALPix order of the star table's cell offsets, and the deepest layer.
    #[arg(long, default_value_t = 8)]
    order: u8,

    /// Julian year to propagate star positions to.
    #[arg(long, default_value_t = 2026.0)]
    epoch: f64,

    /// Discard stars fainter than this before building.
    #[arg(long)]
    max_magnitude: Option<f32>,

    /// Build only these depths, instead of planning them from density.
    #[arg(long, value_delimiter = ',')]
    depths: Option<Vec<u8>>,

    /// Brightest stars kept per sub-cell when thinning.
    #[arg(long, default_value_t = 12)]
    stars_per_subcell: usize,

    /// Quads to emit per sub-cell.
    #[arg(long, default_value_t = 16)]
    quads_per_subcell: usize,

    /// Skip the checksum verification after building.
    #[arg(long)]
    no_verify: bool,

    /// Restrict the catalogue to a cone, for building small test indexes.
    #[arg(long, num_args = 3, value_names = ["RA_DEG", "DEC_DEG", "RADIUS_DEG"])]
    near: Option<Vec<f64>>,
}

fn main() -> lost_in_space::Result<()> {
    let args = Args::parse();

    let progress = MultiProgress::new();
    let logger = TermLogger::new(
        LevelFilter::Info,
        Config::default(),
        TerminalMode::Mixed,
        ColorChoice::Auto,
    );
    LogWrapper::new(progress.clone(), logger).try_init().ok();

    let started = Instant::now();

    let mut stars = match (&args.catalogue, &args.fits) {
        (Some(directory), _) => read_csv_directory(directory, &progress)?,
        (_, Some(path)) => read_fits(path)?,
        _ => {
            eprintln!("one of --catalogue or --fits is required");
            std::process::exit(2);
        }
    };

    if let Some(cone) = &args.near {
        let (ra, dec, radius) = (
            cone[0].to_radians(),
            cone[1].to_radians(),
            cone[2].to_radians(),
        );
        let centre = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
        let before = stars.len();
        stars.retain(|star| {
            let (ra, dec) = (star.ra_deg.to_radians(), star.dec_deg.to_radians());
            let v = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
            let dot: f64 = centre.iter().zip(&v).map(|(a, b)| a * b).sum();
            dot >= radius.cos()
        });
        println!(
            "Restricted to {:.3} deg of ({:.4}, {:.4}): {} of {before} stars kept",
            cone[2],
            cone[0],
            cone[1],
            stars.len()
        );
    }

    if let Some(limit) = args.max_magnitude {
        let before = stars.len();
        stars.retain(|star| star.mag <= limit);
        println!("Cut at G<{limit}: {} of {before} stars kept", stars.len());
    }

    if stars.is_empty() {
        eprintln!("catalogue is empty");
        std::process::exit(1);
    }

    report_plan(&stars, &args);

    let options = IndexOptions {
        star_table: StarTableOptions {
            order: args.order,
            epoch: args.epoch,
            catalogue_epoch: GAIA_DR3_EPOCH,
        },
        layer: LayerOptions {
            stars_per_subcell: args.stars_per_subcell,
            quads_per_subcell: args.quads_per_subcell,
            ..Default::default()
        },
        depths: Some(depths_for(&args, stars.len())),
        ..Default::default()
    };

    let report = build_index(stars, &args.out, &options)?;

    println!("\nIndex written to {}", args.out.display());
    println!("  {} stars", report.n_stars);
    println!(
        "\n  {:<7} {:>12} {:>10} {:>22}",
        "depth", "quads", "empty", "field of view"
    );
    for layer in &report.layers {
        let (min_fov, max_fov) = layer.field_of_view;
        println!(
            "  {:<7} {:>12} {:>10} {:>10.2}° - {:>7.2}°",
            layer.depth,
            layer.stats.quads,
            layer.stats.empty_cells,
            min_fov.to_degrees(),
            max_fov.to_degrees(),
        );
    }

    if let (Some(finest), Some(coarsest)) = (report.layers.last(), report.layers.first()) {
        println!(
            "\nSolvable fields: {:.2}° to {:.1}°",
            field_low(finest),
            field_high(coarsest)
        );
    }
    println!("Built in {:.1?}", started.elapsed());

    // Read the index back and check every byte against the checksums written
    // into it. An index is large, derived, and used for years; a build that
    // half-wrote a file would otherwise show up much later as a solve that
    // quietly fails or, worse, succeeds wrongly.
    if !args.no_verify {
        let checking = Instant::now();
        let index = SkyIndex::open(&args.out)?;
        index.stars().verify()?;
        for layer in index.layers() {
            layer.verify()?;
        }
        println!(
            "Verified {} stars and {} layers in {:.1?}",
            index.stars().len(),
            index.layers().len(),
            checking.elapsed()
        );
    }

    Ok(())
}

/// The depths to build, honouring an explicit list and the cone override.
fn depths_for(args: &Args, n_stars: usize) -> Vec<u8> {
    args.depths.clone().unwrap_or_else(|| {
        if args.near.is_some() {
            (1..=args.order).collect()
        } else {
            plan_depths(n_stars, args.order, 30.0)
        }
    })
}

fn field_low(layer: &lost_in_space::index::LayerReport) -> f64 {
    layer.field_of_view.0.to_degrees()
}

fn field_high(layer: &lost_in_space::index::LayerReport) -> f64 {
    layer.field_of_view.1.to_degrees()
}

/// Prints the layer plan before the expensive part starts, so a catalogue that
/// cannot support the fields the user cares about is obvious immediately.
fn report_plan(stars: &[RawStar], args: &Args) {
    let depths = args.depths.clone().unwrap_or_else(|| {
        if args.near.is_some() {
            // A cone holds too few stars for the density rule to mean anything.
            (1..=args.order).collect()
        } else {
            plan_depths(stars.len(), args.order, 30.0)
        }
    });

    println!("\n{} stars", stars.len());
    if depths.is_empty() {
        println!("No layer has enough stars per cell -- the catalogue is too sparse.");
        return;
    }
    println!(
        "Planned layers: depths {:?} ({} layers)",
        depths,
        depths.len()
    );
}

/// Reads every `*.csv.gz` chunk in `directory`.
fn read_csv_directory(
    directory: &Path,
    progress: &MultiProgress,
) -> lost_in_space::Result<Vec<RawStar>> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(directory)?
        .filter_map(Result::ok)
        .map(|entry| entry.path())
        .filter(|path| path.to_string_lossy().ends_with(".csv.gz"))
        .collect();
    files.sort();

    if files.is_empty() {
        eprintln!("no .csv.gz chunks in {}", directory.display());
        std::process::exit(1);
    }

    let bar = progress.add(ProgressBar::new(files.len() as u64));
    bar.set_style(
        ProgressStyle::with_template("{msg} [{bar:40}] {pos}/{len} chunks")
            .unwrap()
            .progress_chars("=> "),
    );
    bar.set_message("Reading catalogue");

    let chunks: Vec<Vec<RawStar>> = files
        .par_iter()
        .map(|path| {
            let stars = read_csv_chunk(path).unwrap_or_else(|error| {
                panic!("{}: {error}", path.display());
            });
            bar.inc(1);
            stars
        })
        .collect();

    bar.finish_and_clear();
    Ok(chunks.concat())
}

/// Parses one gzipped CSV chunk.
///
/// Hand-parsed rather than run through a CSV crate: the columns are fixed and
/// known, there are no quoted fields, and this is 78 million rows -- the parse
/// is a measurable part of the build.
fn read_csv_chunk(path: &Path) -> lost_in_space::Result<Vec<RawStar>> {
    let reader = BufReader::new(GzDecoder::new(File::open(path)?));
    let mut stars = Vec::new();

    for (number, line) in reader.lines().enumerate() {
        let line = line?;
        if number == 0 || line.is_empty() {
            continue; // header, or the trailing newline
        }

        let mut fields = line.split(',');
        let mut next = || fields.next().unwrap_or("");

        let id = next().trim().parse::<u64>().unwrap_or(0);
        let (Ok(ra), Ok(dec)) = (next().trim().parse::<f64>(), next().trim().parse::<f64>()) else {
            continue; // a row without a position is of no use
        };
        let Ok(mag) = next().trim().parse::<f32>() else {
            continue;
        };

        // Proper motions are absent for a good fraction of Gaia sources;
        // treating a missing value as zero motion is the right default.
        let pm_ra_cos_dec = next().trim().parse::<f32>().unwrap_or(0.0);
        let pm_dec = next().trim().parse::<f32>().unwrap_or(0.0);

        stars.push(RawStar {
            id,
            ra_deg: ra,
            dec_deg: dec,
            mag,
            pm_ra_cos_dec,
            pm_dec,
        });
    }

    Ok(stars)
}

/// Reads the Gaia FITS asset. Positions only -- it carries no proper motions.
fn read_fits(path: &Path) -> lost_in_space::Result<Vec<RawStar>> {
    use lost_in_space::catalog::StarCatalog;

    let catalog = StarCatalog::open_gaia_fits(path)?;
    Ok(catalog
        .stars_iter()
        .map(|star| RawStar {
            id: star.id as u64,
            ra_deg: star.ra_dec.ra.degrees(),
            dec_deg: star.ra_dec.dec.degrees(),
            mag: star.magnitude,
            pm_ra_cos_dec: 0.0,
            pm_dec: 0.0,
        })
        .collect())
}
