//! Reading the CSV catalogue chunks `tools/fetch_gaia.py` writes.
//!
//! The chunks are plain comma-separated Gaia rows, one file per patch of sky,
//! normally gzipped. This reader takes anything that reads lines, so the caller
//! chooses the decompression and this crate needs no compression dependency:
//!
//! ```no_run
//! use std::fs::File;
//! use std::io::BufReader;
//!
//! use lost_in_space::catalog::read_gaia_csv;
//!
//! # fn main() -> lost_in_space::Result<()> {
//! let file = BufReader::new(File::open("chunk.csv")?);
//! for star in read_gaia_csv(file)? {
//!     if let (Some(bp), Some(rp)) = (star.bp_mag, star.rp_mag) {
//!         println!("{} is {:.3} in BP - RP", star.id, bp - rp);
//!     }
//! }
//! # Ok(())
//! # }
//! ```

use std::io::BufRead;

use crate::index::RawStar;

/// Where each column this build wants sits in a chunk's header.
///
/// Matched by name rather than by position. Chunks are fetched once and kept
/// for a long time, so a directory can hold a mixture written before and after
/// a column was added; reading them positionally would silently shift every
/// field along by one.
#[derive(Debug, Clone, Copy)]
struct Columns {
    id: usize,
    ra: usize,
    dec: usize,
    mag: usize,
    pm_ra: Option<usize>,
    pm_dec: Option<usize>,
    bp: Option<usize>,
    rp: Option<usize>,
}

impl Columns {
    /// Reads a chunk's header row. `None` if a column the reader cannot do
    /// without is missing.
    fn from_header(header: &str) -> Option<Self> {
        let at = |name: &str| {
            header
                .trim()
                .split(',')
                .position(|field| field.trim() == name)
        };
        Some(Self {
            id: at("source_id")?,
            ra: at("ra")?,
            dec: at("dec")?,
            mag: at("phot_g_mean_mag")?,
            pm_ra: at("pmra"),
            pm_dec: at("pmdec"),
            bp: at("phot_bp_mean_mag"),
            rp: at("phot_rp_mean_mag"),
        })
    }
}

/// Reads one CSV catalogue chunk.
///
/// Rows without a usable position or magnitude are dropped: a star that cannot
/// be placed is of no use to anything downstream. A chunk whose header names no
/// position column yields nothing rather than an error, since a directory may
/// hold files that are not catalogue chunks at all.
///
/// Hand-parsed rather than run through a CSV crate. The columns have no quoting
/// or embedded separators, and a full catalogue is 78 million rows, where the
/// parse is a measurable part of a build.
pub fn read_gaia_csv(reader: impl BufRead) -> crate::Result<Vec<RawStar>> {
    let mut stars = Vec::new();
    let mut columns: Option<Columns> = None;

    for (number, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue; // the trailing newline
        }
        if number == 0 {
            columns = Columns::from_header(&line);
            if columns.is_none() {
                return Ok(stars);
            }
            continue;
        }
        let Some(columns) = columns else {
            return Ok(stars);
        };

        let fields: Vec<&str> = line.split(',').collect();
        let field = |index: usize| fields.get(index).map(|value| value.trim()).unwrap_or("");
        let optional = |index: Option<usize>| index.map(field).unwrap_or("");

        let (Ok(ra), Ok(dec)) = (
            field(columns.ra).parse::<f64>(),
            field(columns.dec).parse::<f64>(),
        ) else {
            continue; // a row without a position is of no use
        };
        let Ok(mag) = field(columns.mag).parse::<f32>() else {
            continue;
        };

        stars.push(RawStar {
            id: field(columns.id).parse::<u64>().unwrap_or(0),
            ra_deg: ra,
            dec_deg: dec,
            mag,
            // Proper motions are absent for a good fraction of Gaia sources;
            // treating a missing value as zero motion is the right default.
            pm_ra_cos_dec: optional(columns.pm_ra).parse::<f32>().unwrap_or(0.0),
            pm_dec: optional(columns.pm_dec).parse::<f32>().unwrap_or(0.0),
            // Colour has no such default. A missing BP or RP stays missing --
            // zero would read as an extraordinarily bright star.
            bp_mag: optional(columns.bp).parse::<f32>().ok(),
            rp_mag: optional(columns.rp).parse::<f32>().ok(),
        });
    }

    Ok(stars)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str) -> Vec<RawStar> {
        read_gaia_csv(text.as_bytes()).expect("chunk parses")
    }

    #[test]
    fn reads_a_chunk_with_photometry() {
        let stars = read(concat!(
            "source_id,ra,dec,phot_g_mean_mag,pmra,pmdec,phot_bp_mean_mag,phot_rp_mean_mag\n",
            "1576683529448755328,193.508178,55.959784,1.731607,,,2.4691198,2.1307526\n",
        ));

        assert_eq!(stars.len(), 1);
        let star = stars[0];
        assert_eq!(star.id, 1576683529448755328);
        assert!((star.mag - 1.731607).abs() < 1e-6);
        assert!((star.bp_mag.expect("bp") - 2.4691198).abs() < 1e-6);
        assert!((star.rp_mag.expect("rp") - 2.1307526).abs() < 1e-6);
        // Absent proper motions are no motion; that default is safe.
        assert_eq!(star.pm_ra_cos_dec, 0.0);
    }

    /// Chunks fetched before BP and RP were asked for are kept and reused, so
    /// they have to keep working -- with no colour rather than a wrong one.
    #[test]
    fn reads_a_chunk_from_before_photometry_was_fetched() {
        let stars = read(concat!(
            "source_id,ra,dec,phot_g_mean_mag,pmra,pmdec\n",
            "38655544960,45.004978,0.019879,14.128453,29.686338,19.1152\n",
        ));

        assert_eq!(stars.len(), 1);
        assert!((stars[0].mag - 14.128453).abs() < 1e-6);
        assert!((stars[0].pm_ra_cos_dec - 29.686338).abs() < 1e-4);
        assert_eq!(stars[0].bp_mag, None);
        assert_eq!(stars[0].rp_mag, None);
    }

    /// A source with no usable spectrum has no colour, and must not be given
    /// one: zero would read as an extraordinarily bright star.
    #[test]
    fn a_missing_colour_stays_missing() {
        let stars = read(concat!(
            "source_id,ra,dec,phot_g_mean_mag,pmra,pmdec,phot_bp_mean_mag,phot_rp_mean_mag\n",
            "5933832434346311552,245.799511,-52.807501,18.603334,-3.267399,-3.2003424,,\n",
        ));

        assert_eq!(stars[0].bp_mag, None);
        assert_eq!(stars[0].rp_mag, None);
    }

    /// The reader goes by name, so a rearranged header must still line up.
    #[test]
    fn columns_are_found_by_name_not_position() {
        let stars = read(concat!(
            "phot_rp_mean_mag,dec,source_id,phot_bp_mean_mag,ra,phot_g_mean_mag\n",
            "2.13,55.959784,42,2.47,193.508178,1.73\n",
        ));

        assert_eq!(stars[0].id, 42);
        assert!((stars[0].ra_deg - 193.508178).abs() < 1e-6);
        assert!((stars[0].dec_deg - 55.959784).abs() < 1e-6);
        assert!((stars[0].bp_mag.expect("bp") - 2.47).abs() < 1e-6);
        assert!((stars[0].rp_mag.expect("rp") - 2.13).abs() < 1e-6);
    }

    #[test]
    fn a_header_without_a_position_yields_nothing() {
        assert!(read("source_id,phot_g_mean_mag\n1,12.0\n").is_empty());
    }

    #[test]
    fn a_row_without_a_position_is_skipped() {
        let stars = read(concat!(
            "source_id,ra,dec,phot_g_mean_mag\n",
            "1,,,12.0\n",
            "2,10.0,20.0,13.0\n",
        ));

        assert_eq!(stars.len(), 1);
        assert_eq!(stars[0].id, 2);
    }

    #[test]
    fn an_empty_chunk_yields_nothing() {
        assert!(read("").is_empty());
        assert!(read("source_id,ra,dec,phot_g_mean_mag\n").is_empty());
    }
}
