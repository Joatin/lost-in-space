//! Command line front end: solve an image, and manage the indexes to solve it against.

use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Parser, Subcommand};
use fits_io::Fits;
use fits_io::fs::FsFits;
use fits_io::hdu::HDU;
use lost_in_space::index::{DEFAULT_BASE_URL, PUBLISHED, PublishedIndex, SkyIndex};
use lost_in_space::solve::{ScaleHint, Solution, SolveOptions, solve};
use lost_in_space::star::{DetectionOptions, detect_stars_from_fits_image_hdu_with};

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

        /// Write the solution as FITS WCS keywords to this path.
        ///
        /// Defaults to the image's name with a `.wcs` extension when the flag
        /// is given without a value. The frame itself is left untouched.
        #[arg(long, value_name = "PATH", num_args = 0..=1, default_missing_value = "")]
        wcs: Option<PathBuf>,

        /// Write a copy of the frame with the solution in its own header.
        ///
        /// Give the source path to rewrite the frame itself; it is replaced
        /// only once the new one is complete.
        #[arg(long, value_name = "PATH")]
        embed: Option<PathBuf>,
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
    /// Download a published index.
    Fetch {
        /// Which index, or `auto` to take the one for a given field.
        name: String,

        #[arg(long)]
        store: Option<PathBuf>,

        /// Where to fetch from, if not the published location.
        #[arg(long, env = "LOST_IN_SPACE_INDEX_URL")]
        base_url: Option<String>,

        /// Replace an index that is already installed.
        #[arg(long)]
        force: bool,
    },
    /// Show the published indexes, installed or not.
    Available,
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
            wcs,
            embed,
        } => solve_image(
            &image,
            index.as_deref(),
            scale,
            scale_tolerance,
            wcs.as_deref(),
            embed.as_deref(),
        ),
        Command::Index { command } => match command {
            IndexCommand::List { store } => list_indexes(store.as_deref()),
            IndexCommand::Path { store } => {
                println!("{}", index_store(store.as_deref()).display());
                Ok(())
            }
            IndexCommand::Available => {
                println!(
                    "{:<12} {:>10} {:>10} {:>22}",
                    "index", "magnitude", "installed", "fields it serves"
                );
                for index in PUBLISHED {
                    println!(
                        "{:<12} {:>10.1} {:>9.0}M {:>10.2}° - {:>7.1}°   {}",
                        index.name,
                        index.magnitude,
                        index.installed_bytes as f64 / (1024.0 * 1024.0),
                        index.narrowest_field,
                        index.widest_field,
                        if index.published {
                            "fetchable"
                        } else {
                            "build locally"
                        },
                    );
                }
                println!();
                println!("Use the shallowest one that covers your field: an index built deeper");
                println!("than your camera reaches is made of stars it cannot detect.");
                Ok(())
            }
            IndexCommand::Fetch {
                name,
                store,
                base_url,
                force,
            } => fetch_index(&name, store.as_deref(), base_url.as_deref(), force),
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

    // An index that will not open is worth a word. Silently skipping it means
    // a store full of indexes from an older format reports "no indexes found",
    // which sends the reader looking for the wrong problem entirely.
    candidates
        .into_iter()
        .filter_map(|path| match SkyIndex::open(&path) {
            Ok(index) => Some((path, index)),
            Err(error) => {
                let name = path.file_name().unwrap_or(path.as_os_str());
                eprintln!("skipping {}: {error}", name.to_string_lossy());
                None
            }
        })
        .collect()
}

/// The field sizes an index can serve, in degrees.
fn coverage(index: &SkyIndex) -> (f64, f64) {
    let (low, high) = index.field_of_view();
    (low.to_degrees(), high.to_degrees())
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

/// Downloads and unpacks a published index.
fn fetch_index(
    name: &str,
    store: Option<&Path>,
    base_url: Option<&str>,
    force: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let wanted: &PublishedIndex = PUBLISHED
        .iter()
        .find(|index| index.name == name || index.name.trim_start_matches("index-") == name)
        .ok_or_else(|| {
            format!("no published index called {name}; `lost-in-space index available` lists them")
        })?;

    if !wanted.published {
        return Err(format!(
            "{} is not published -- it compresses to {:.1} GB, over what a release asset can \
             hold. Build it locally; see docs/indexes.md",
            wanted.name,
            wanted.download_bytes as f64 / (1024.0 * 1024.0 * 1024.0)
        )
        .into());
    }

    let store = index_store(store);
    let destination = store.join(wanted.name);
    if destination.join("stars.lis").exists() && !force {
        println!(
            "{} is already installed at {}",
            wanted.name,
            destination.display()
        );
        return Ok(());
    }

    let base = base_url.unwrap_or(DEFAULT_BASE_URL).trim_end_matches('/');
    let url = format!("{base}/{}", wanted.archive());

    println!(
        "Fetching {} ({:.0} MB installed) from {url}",
        wanted.name,
        wanted.installed_bytes as f64 / (1024.0 * 1024.0)
    );

    std::fs::create_dir_all(&store)?;

    let response = ureq::get(&url).call().map_err(|error| match error {
        ureq::Error::Status(404, _) => format!(
            "{url} is not published yet; build the index locally instead, see docs/indexes.md"
        ),
        // ureq already names the URL in its own message.
        other => other.to_string(),
    })?;

    // Unpack into a temporary directory and move it into place only once it is
    // complete, so an interrupted download cannot leave a half-index that looks
    // installed.
    let staging = store.join(format!(".{}-partial", wanted.name));
    let _ = std::fs::remove_dir_all(&staging);
    std::fs::create_dir_all(&staging)?;

    let decoder = zstd::Decoder::new(response.into_reader())?;
    tar::Archive::new(decoder).unpack(&staging)?;

    // The archive holds one directory, named for the index.
    let unpacked = staging.join(wanted.name);
    let source = if unpacked.exists() {
        unpacked
    } else {
        staging.clone()
    };

    if destination.exists() {
        std::fs::remove_dir_all(&destination)?;
    }
    std::fs::rename(&source, &destination)?;
    let _ = std::fs::remove_dir_all(&staging);

    // Read it back and check it against its own checksums before declaring it
    // installed; a truncated download would otherwise surface much later.
    let index = SkyIndex::open(&destination)?;
    index.stars().verify()?;
    for layer in index.layers() {
        layer.verify()?;
    }

    println!(
        "Installed {} at {}: {} stars, {} layers, verified",
        wanted.name,
        destination.display(),
        index.stars().len(),
        index.layers().len()
    );
    Ok(())
}

fn solve_image(
    image: &Path,
    index_path: Option<&Path>,
    scale: Option<f64>,
    scale_tolerance: f64,
    wcs_out: Option<&Path>,
    embed_into: Option<&Path>,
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
    // Measured for solving: the bright end fitted in full, the faint tail
    // only located, which is what the solver actually consumes.
    let detected =
        detect_stars_from_fits_image_hdu_with(fits.primary_hdu(), DetectionOptions::for_solving())?;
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
                let wcs_header = fits_wcs(&solution, &detected, header)?;
                if let Some(path) = embed_into {
                    wcs_header.insert_into_fits(image, path)?;
                    println!("  embedded      {}", path.display());
                }
                if let Some(path) = wcs_out {
                    // An empty path means the flag was given bare: name the
                    // sidecar after the frame.
                    let path = if path.as_os_str().is_empty() {
                        image.with_extension("wcs")
                    } else {
                        path.to_path_buf()
                    };
                    wcs_header.write_sidecar(&path)?;
                    println!("  wcs           {}", path.display());
                }
                return Ok(());
            }
            // "No match" is the ordinary outcome and says all there is to say.
            // Anything else is a reason the solve never really got going, and
            // usually names its own fix -- an index too deep for the field, a
            // frame with too few stars -- so it would be a shame to swallow it.
            Err(lost_in_space::Error::NoMatchingSkyMarks) => {
                println!("  no match in {name}")
            }
            Err(error) => println!("  {name}: {error}"),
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

/// The solution as FITS keywords, with what the frame's own header adds.
fn fits_wcs(
    solution: &Solution,
    detected: &lost_in_space::star::DetectedStars,
    header: &fits_io::header::Header,
) -> Result<lost_in_space::solve::FitsWcs, Box<dyn std::error::Error>> {
    let mut wcs = solution
        .to_fits(detected.image_width, detected.image_height)
        .ok_or("the solution has no expressible WCS")?;
    if let Some(when) = header.date_observed() {
        // FITS writes its times as ISO 8601 with no zone marker.
        wcs = wcs
            .with_date_obs(when.format("%Y-%m-%dT%H:%M:%S%.3f").to_string())
            // The modified Julian date runs from 1858; the Unix epoch is day
            // 40587 of it.
            .with_mjd_obs(when.timestamp() as f64 / 86_400.0 + 40_587.0);
    }
    Ok(wcs)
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
