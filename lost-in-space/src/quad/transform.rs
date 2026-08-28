use crate::primitives::Centroid;
use crate::quad::internal::CentroidMatch;
use latlong::{Declination, RaDec, RightAscension, TangentPosition};

/// Tranform, maps pixel space to tangent space
#[derive(Debug, Clone)]
pub struct Transform {
    pub scale: f64,
    pub translate_x: f64,
    pub translate_y: f64,
    pub cos_t: f64,
    pub sin_t: f64,
}

impl Transform {
    /// Takes a centroid in pixel space and converts it to tangent space
    pub fn apply_centroid(&self, centroid: &Centroid) -> TangentPosition<f64> {
        let x = self.scale * (self.cos_t * centroid.position.x - self.sin_t * centroid.position.y)
            + self.translate_x;
        let y = self.scale * (self.sin_t * centroid.position.x + self.cos_t * centroid.position.y)
            + self.translate_y;
        TangentPosition { x, y }
    }

    pub fn center_ra_dec_from_image(
        &self,
        width: u32,
        height: u32,
        ra_dec: RaDec<f64>,
    ) -> RaDec<f64> {
        self.centroid_to_radec(
            &Centroid {
                position: TangentPosition {
                    x: width as f64 * 0.5,
                    y: height as f64 * 0.5,
                },
                flux: 0.0,
                fwhm: 0.0,
                elongation: 1.0,
                position_angle: 0.0,
                saturated: false,
                position_uncertainty: 1.0,
            },
            ra_dec,
        )
    }

    fn tangent_to_ra_dec(point: &TangentPosition<f64>, ra_dec0: RaDec<f64>) -> RaDec<f64> {
        let ra = ra_dec0.ra.radians() + point.x / ra_dec0.dec.cos();
        let dec = ra_dec0.dec.radians() + point.y;
        RaDec {
            ra: RightAscension::from_radians(ra),
            dec: Declination::from_radians(dec),
        }
    }

    pub fn centroid_to_radec(&self, centroid: &Centroid, ra_dec: RaDec<f64>) -> RaDec<f64> {
        let ra0 = ra_dec.ra.radians();
        let dec0 = ra_dec.dec.radians();

        let centroid = self.apply_centroid(centroid);
        let xi = centroid.x.to_radians() / 3600.0;
        let eta = centroid.y.to_radians() / 3600.0;

        let cosc = 1.0 / (1.0 + xi * xi + eta * eta).sqrt();

        let ra = ra0 + xi.atan2(cosc - eta * dec0.sin());
        let dec = (eta * cosc + dec0.sin()).asin();

        RaDec {
            ra: RightAscension::from_radians(ra),
            dec: Declination::from_radians(dec),
        }
    }

    pub fn estimate_procrustes(
        first_quad: &(Centroid, Centroid, Centroid, Centroid),
        second_quad: &(Centroid, Centroid, Centroid, Centroid),
    ) -> Option<Self> {
        let mut mx = first_quad.0.position.x
            + first_quad.1.position.x
            + first_quad.2.position.x
            + first_quad.3.position.x;
        let mut my = first_quad.0.position.y
            + first_quad.1.position.y
            + first_quad.2.position.y
            + first_quad.3.position.y;
        let mut rx = second_quad.0.position.x
            + second_quad.1.position.x
            + second_quad.2.position.x
            + second_quad.3.position.x;
        let mut ry = second_quad.0.position.y
            + second_quad.1.position.y
            + second_quad.2.position.y
            + second_quad.3.position.y;

        mx *= 0.25;
        my *= 0.25;
        rx *= 0.25;
        ry *= 0.25;

        // --- accumulate sums ---
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut syx = 0.0;
        let mut syy = 0.0;
        let mut denom = 0.0;

        let ix_1 = first_quad.0.position.x - mx;
        let iy_1 = first_quad.0.position.y - my;
        let ix_2 = first_quad.1.position.x - mx;
        let iy_2 = first_quad.1.position.y - my;
        let ix_3 = first_quad.2.position.x - mx;
        let iy_3 = first_quad.2.position.y - my;
        let ix_4 = first_quad.3.position.x - mx;
        let iy_4 = first_quad.3.position.y - my;

        let rxp_1 = second_quad.0.position.x - rx;
        let ryp_1 = second_quad.0.position.y - ry;
        let rxp_2 = second_quad.1.position.x - rx;
        let ryp_2 = second_quad.1.position.y - ry;
        let rxp_3 = second_quad.2.position.x - rx;
        let ryp_3 = second_quad.2.position.y - ry;
        let rxp_4 = second_quad.3.position.x - rx;
        let ryp_4 = second_quad.3.position.y - ry;

        sxx += ix_1 * rxp_1;
        sxy += ix_1 * ryp_1;
        syx += iy_1 * rxp_1;
        syy += iy_1 * ryp_1;

        sxx += ix_2 * rxp_2;
        sxy += ix_2 * ryp_2;
        syx += iy_2 * rxp_2;
        syy += iy_2 * ryp_2;

        sxx += ix_3 * rxp_3;
        sxy += ix_3 * ryp_3;
        syx += iy_3 * rxp_3;
        syy += iy_3 * ryp_3;

        sxx += ix_4 * rxp_4;
        sxy += ix_4 * ryp_4;
        syx += iy_4 * rxp_4;
        syy += iy_4 * ryp_4;

        denom += ix_1 * ix_1 + iy_1 * iy_1;
        denom += ix_2 * ix_2 + iy_2 * iy_2;
        denom += ix_3 * ix_3 + iy_3 * iy_3;
        denom += ix_4 * ix_4 + iy_4 * iy_4;

        if denom < 1e-6 {
            return None;
        }

        // --- rotation ---
        let theta = (sxy - syx).atan2(sxx + syy);
        let cos_t = theta.cos();
        let sin_t = theta.sin();

        // --- scale ---
        let scale = ((sxx + syy).hypot(sxy - syx)) / denom;

        // --- translation ---
        let translate_x = rx - scale * (cos_t * mx - sin_t * my);
        let translate_y = ry - scale * (sin_t * mx + cos_t * my);

        Some(Transform {
            scale,
            translate_x,
            translate_y,
            cos_t,
            sin_t,
        })
    }

    pub(crate) fn fit_similarity_centroids(sample: &[&CentroidMatch]) -> Option<Self> {
        if sample.len() < 2 {
            return None;
        }

        let n = sample.len() as f64;

        // -------------------------------------------------
        // 1. Centroids
        // -------------------------------------------------
        let (mx, my, nx, ny) = sample.iter().fold(
            (0.0, 0.0, 0.0, 0.0),
            |acc,
             CentroidMatch {
                 centroid_a,
                 centroid_b,
             }| {
                (
                    acc.0 + centroid_a.position.x,
                    acc.1 + centroid_a.position.y,
                    acc.2 + centroid_b.position.x,
                    acc.3 + centroid_b.position.y,
                )
            },
        );

        let mx = mx / n;
        let my = my / n;
        let nx = nx / n;
        let ny = ny / n;

        // -------------------------------------------------
        // 2. Compute cross-covariance
        // -------------------------------------------------
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut syx = 0.0;
        let mut syy = 0.0;
        let mut denom = 0.0;

        for CentroidMatch {
            centroid_a,
            centroid_b,
        } in sample
        {
            let ax = centroid_a.position.x - mx;
            let ay = centroid_a.position.y - my;
            let bx = centroid_b.position.x - nx;
            let by = centroid_b.position.y - ny;

            sxx += ax * bx;
            sxy += ax * by;
            syx += ay * bx;
            syy += ay * by;

            denom += ax * ax + ay * ay;
        }

        if denom < 1e-12 {
            return None; // degenerate
        }

        // -------------------------------------------------
        // 3. Rotation
        // -------------------------------------------------
        let theta = (sxy - syx).atan2(sxx + syy);
        let cos_t = theta.cos();
        let sin_t = theta.sin();

        // -------------------------------------------------
        // 4. Scale
        // -------------------------------------------------
        let scale = ((sxx + syy).hypot(sxy - syx)) / denom;

        if !scale.is_finite() || scale <= 0.0 {
            return None;
        }

        // -------------------------------------------------
        // 5. Translation
        // -------------------------------------------------
        let tx = nx - scale * (cos_t * mx - sin_t * my);
        let ty = ny - scale * (sin_t * mx + cos_t * my);

        Some(Transform {
            scale,
            cos_t,
            sin_t,
            translate_x: tx,
            translate_y: ty,
        })
    }
}
