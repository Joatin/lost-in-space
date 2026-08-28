//! Command line front end: solve an image, and manage the indexes to solve it against.

use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Parser, Subcommand};
use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::HDU;
use lost_in_space::index::SkyIndex;
use lost_in_space::solve::{ScaleHint, Solution, SolveOptions, solve};
use lost_in_space::star::detect_stars_from_fits_image_hdu;

#[derive(Parser)]
#[command(name = "lost-in-space", about, version)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Work out where an image points.
    Solve {
        /// FITS image to solve.
        image: PathBuf,

        /// Index directory, or a directory of them. Defaults to the index store.
        #[arg(long)]
        index: Option<PathBuf>,

        /// Plate scale in arcseconds per pixel, if the header does not say.
        #[arg(long)]
        scale: Option<f64>,

        /// How far the plate scale may be out, as a fraction.
        #[arg(long, default_value_t = 0.2)]
        scale_tolerance: f64,
    },

    /// Show the indexes available and what they cover.
    Index {
        #[command(subcommand)]
        command: IndexCommand,
    },
}

#[derive(Subcommand)]
enum IndexCommand {
    /// List installed indexes and the field sizes they serve.
    List {
        #[arg(long)]
        store: Option<PathBuf>,
    },
    /// Print where indexes are looked for.
    Path {
        #[arg(long)]
        store: Option<PathBuf>,
    },
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    match Cli::parse().command {
        Command::Solve {
            image,
            index,
            scale,
            scale_tolerance,
        } => solve_image(&image, index.as_deref(), scale, scale_tolerance),
        Command::Index { command } => match command {
            IndexCommand::List { store } => list_indexes(store.as_deref()),
            IndexCommand::Path { store } => {
                println!("{}", index_store(store.as_deref()).display());
                Ok(())
            }
        },
    }
}

/// Where indexes live when no path is given.
///
/// Indexes are large, derived, and rebuildable, so they belong in a cache
/// rather than beside the code or in the system directories.
fn index_store(override_path: Option<&Path>) -> PathBuf {
    if let Some(path) = override_path {
        return path.to_path_buf();
    }
    if let Ok(path) = std::env::var("LOST_IN_SPACE_INDEXES") {
        return PathBuf::from(path);
    }
    let base = std::env::var("XDG_CACHE_HOME")
        .map(PathBuf::from)
        .unwrap_or_else(|_| {
            PathBuf::from(std::env::var("HOME").unwrap_or_else(|_| ".".into())).join(".cache")
        });
    base.join("lost-in-space")
}

/// Every index under `store`, plus `store` itself if it is one.
fn installed_indexes(store: &Path) -> Vec<(PathBuf, SkyIndex)> {
    let mut candidates = Vec::new();
    if store.join("stars.lis").exists() {
        candidates.push(store.to_path_buf());
    }
    if let Ok(entries) = std::fs::read_dir(store) {
        for entry in entries.flatten() {
            let path = entry.path();
            if path.join("stars.lis").exists() {
                candidates.push(path);
            }
        }
    }
    candidates.sort();

    candidates
        .into_iter()
        .filter_map(|path| SkyIndex::open(&path).ok().map(|index| (path, index)))
        .collect()
}

/// The field sizes an index can serve, in degrees.
fn coverage(index: &SkyIndex) -> (f64, f64) {
    let mut low = f64::MAX;
    let mut high: f64 = 0.0;
    for layer in index.layers() {
        let (min_fov, max_fov) = lost_in_space::index::field_of_view_bounds(layer.depth());
        low = low.min(min_fov.to_degrees());
        high = high.max(max_fov.to_degrees());
    }
    (low, high)
}

fn list_indexes(store: Option<&Path>) -> Result<(), Box<dyn std::error::Error>> {
    let store = index_store(store);
    let indexes = installed_indexes(&store);

    if indexes.is_empty() {
        println!("No indexes in {}.", store.display());
        println!();
        println!("Build one with:");
        println!(
            "  index-builder --catalogue <gaia-csv-dir> --out {}/index-g12 \\",
            store.display()
        );
        println!("                --max-magnitude 12");
        return Ok(());
    }

    println!(
        "{:<28} {:>10} {:>10} {:>22}",
        "index", "stars", "quads", "fields it serves"
    );
    for (path, index) in &indexes {
        let quads: usize = index.layers().iter().map(|layer| layer.len()).sum();
        let (low, high) = coverage(index);
        println!(
            "{:<28} {:>10} {:>10} {:>10.2}° - {:>7.1}°",
            path.file_name()
                .unwrap_or(path.as_os_str())
                .to_string_lossy(),
            index.stars().len(),
            quads,
            low,
            high
        );
    }
    Ok(())
}

fn solve_image(
    image: &Path,
    index_path: Option<&Path>,
    scale: Option<f64>,
    scale_tolerance: f64,
) -> Result<(), Box<dyn std::error::Error>> {
    let store = index_store(index_path);
    let indexes = installed_indexes(&store);
    if indexes.is_empty() {
        return Err(format!(
            "no indexes found in {}; run `lost-in-space index list` for how to build one",
            store.display()
        )
        .into());
    }

    let fits = FsFits::open(image).map_err(|error| format!("{}: {error}", image.display()))?;
    let detected = detect_stars_from_fits_image_hdu(fits.primary_hdu())?;
    let header = fits.primary_hdu().header();

    // The header usually records the optics, which narrows the search enormously.
    let hint = match scale {
        Some(arcsec) => Some(ScaleHint {
            min_arcsec_per_pixel: arcsec * (1.0 - scale_tolerance),
            max_arcsec_per_pixel: arcsec * (1.0 + scale_tolerance),
        }),
        None => match (
            header.focal_length(),
            header.pixel_size_x_with_binning_in_microns(),
        ) {
            (Some(focal), Some(pixel)) => {
                Some(ScaleHint::from_optics(focal, pixel, scale_tolerance))
            }
            _ => None,
        },
    };

    println!(
        "{}: {}x{} px, {} stars detected",
        image.display(),
        detected.image_width,
        detected.image_height,
        detected.centroids.len()
    );

    // With a scale hint the field size is known, so indexes that cannot serve it
    // are skipped rather than searched fruitlessly.
    let field = hint.map(|hint| {
        let widest = f64::from(detected.image_width.max(detected.image_height));
        widest * hint.max_arcsec_per_pixel / 3600.0
    });

    let options = SolveOptions {
        scale_hint: hint,
        ..Default::default()
    };

    let started = Instant::now();
    let mut attempted = 0;

    for (path, index) in &indexes {
        if let Some(field) = field {
            let (low, high) = coverage(index);
            if field < low || field > high {
                continue;
            }
        }
        attempted += 1;

        let name = path
            .file_name()
            .unwrap_or(path.as_os_str())
            .to_string_lossy();
        match solve(index, &detected, &options) {
            Ok(solution) => {
                println!("solved against {name} in {:.1?}", started.elapsed());
                report(&solution, header.ra(), header.dec());
                return Ok(());
            }
            Err(_) => println!("  no match in {name}"),
        }
    }

    Err(if attempted == 0 {
        format!(
            "none of the {} installed indexes covers a {:.2}-degree field",
            indexes.len(),
            field.unwrap_or(0.0)
        )
        .into()
    } else {
        format!("could not solve against any of the {attempted} indexes tried").into()
    })
}

fn report(solution: &Solution, mount_ra: Option<f64>, mount_dec: Option<f64>) {
    println!(
        "  centre        {:.5}  {:.5}",
        solution.ra_degrees, solution.dec_degrees
    );
    if let (Some(ra), Some(dec)) = (mount_ra, mount_dec) {
        let to_vec = |ra: f64, dec: f64| {
            let (ra, dec) = (ra.to_radians(), dec.to_radians());
            [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()]
        };
        let offset = realpix::angular_distance(solution.centre, to_vec(ra, dec)).to_degrees();
        println!("  mount said    {ra:.5}  {dec:.5}  ({offset:.3}° away)");
    }
    println!(
        "  field         {:.3} x {:.3}°",
        solution.field_width_degrees, solution.field_height_degrees
    );
    println!("  plate scale   {:.4}\"/px", solution.pixel_scale_arcsec);
    println!("  roll          {:.3}°", solution.roll_degrees);
    println!("  mirrored      {}", solution.mirrored);
    println!(
        "  matched       {} stars ({:.1} expected by chance)",
        solution.matched_stars, solution.expected_by_chance
    );
    println!(
        "  residual      {:.3}\" rms over {} fitted stars",
        solution.rms_arcsec, solution.fitted_stars
    );
    if solution.distortion.is_some() {
        println!(
            "  distortion    up to {:.2} px at the frame edge",
            solution.distortion_peak_pixels
        );
    }
}
